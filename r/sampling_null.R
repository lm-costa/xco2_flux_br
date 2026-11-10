#' Cobertura espaco-temporal do satelite e efeito da amostragem sobre a referencia
#'
#' Quantifica quanto da area x tempo tem pelo menos uma estimativa (celula x mes pareada) e se o subconjunto amostrado
#' representa o conjunto todo, usando a propria referencia do MIP como "verdade": compara o fluxo medio da referencia nas
#' celulas x meses amostradas com o das celulas x meses de toda a grade.
#'
#' @param cells celulas x mes pareadas (ex.: `compare_flux(...)$cells`, com o fluxo direto do MIP), com lon, lat, year, month, est, ref, biome
#'              e, se houver, n_days
#' @param full_ref referencia em todas as celulas x meses da grade (lon, lat, year, month e a coluna `ref_col`)
#' @param biomes sf dos biomas
#' @param ref_col coluna da referencia em `full_ref` (padrao "net_flux", fluxo direto do LNLGIS)
#' @param years anos considerados
#' @param wet_months meses da estacao chuvosa da Amazonia (padrao dezembro a maio)
#' @return lista: by_biome_month (fracao amostrada por bioma e mes), by_biome_year, by_cell (fracao de meses amostrados por
#'         celula), season_amazon (chuvosa x seca), effect (media da referencia: amostrado x todos, por bioma x ano) e
#'         effect_summary (r e vies entre anos, por bioma)
sampling_coverage <- function(cells, full_ref, biomes, ref_col = "net_flux", years = 2015:2023, wet_months = c(12, 1:5)) {
  fr <- as.data.frame(full_ref[full_ref$year %in% years & is.finite(full_ref[[ref_col]]), c("lon", "lat", "year", "month", ref_col)])
  names(fr)[5] <- "ref_all"
  xy <- unique(fr[, c("lon", "lat")]); xy$biome <- .cells_biome(xy, biomes)
  fr <- merge(fr, xy, by = c("lon", "lat")); fr <- fr[fr$biome != "Fora dos biomas", ]
  key <- function(d) paste(d$lon, d$lat, d$year, d$month)
  cells <- as.data.frame(cells[cells$year %in% years, ])
  fr$sampled <- key(fr) %in% key(cells)
  if ("n_days" %in% names(cells)) fr <- merge(fr, cells[, c("lon", "lat", "year", "month", "n_days")], by = c("lon", "lat", "year", "month"), all.x = TRUE)
  message(sprintf("grade: %d celulas x meses, %.1f%% amostrados", nrow(fr), 100 * mean(fr$sampled)))

  grp <- function(d) rbind(cbind(d, group = "Brasil"), cbind(d, group = d$biome))
  G <- grp(fr)
  frac <- function(...) stats::aggregate(sampled ~ ..., data = G, FUN = function(x) mean(x))
  by_bm <- stats::aggregate(sampled ~ group + month, G, mean); names(by_bm)[3] <- "frac_sampled"
  by_by <- stats::aggregate(sampled ~ group + year, G, mean); names(by_by)[3] <- "frac_sampled"
  by_cell <- stats::aggregate(sampled ~ lon + lat + biome, fr, mean); names(by_cell)[4] <- "frac_months_sampled"
  am <- fr[fr$biome == "Amazônia", ]; am$season <- ifelse(am$month %in% wet_months, "wet", "dry")
  season <- stats::aggregate(sampled ~ season, am, mean); names(season)[2] <- "frac_sampled"
  if ("n_days" %in% names(am)) season$median_n_days <- as.numeric(tapply(am$n_days[am$sampled], am$season[am$sampled], stats::median, na.rm = TRUE)[season$season])

  # a referencia nas celulas amostradas representa a referencia em todas as celulas?
  eff <- do.call(rbind, lapply(split(G, list(G$group, G$year), drop = TRUE), function(d) {
    data.frame(group = d$group[1], year = d$year[1], n_all = nrow(d), n_sampled = sum(d$sampled),
               mean_all = mean(d$ref_all), mean_sampled = if (any(d$sampled)) mean(d$ref_all[d$sampled]) else NA_real_)
  }))
  rownames(eff) <- NULL
  eff_sum <- do.call(rbind, lapply(split(eff, eff$group), function(d) {
    d <- d[is.finite(d$mean_sampled), ]; ok <- nrow(d) >= 3 && stats::sd(d$mean_all) > 0 && stats::sd(d$mean_sampled) > 0
    data.frame(group = d$group[1], n_years = nrow(d), r_years = if (ok) stats::cor(d$mean_all, d$mean_sampled) else NA_real_,
               bias = mean(d$mean_sampled - d$mean_all), mean_all = mean(d$mean_all), mean_sampled = mean(d$mean_sampled))
  })); rownames(eff_sum) <- NULL
  list(by_biome_month = tibble::as_tibble(by_bm), by_biome_year = tibble::as_tibble(by_by), by_cell = tibble::as_tibble(by_cell),
       season_amazon = season, effect = tibble::as_tibble(eff), effect_summary = tibble::as_tibble(eff_sum),
       frac_total = mean(fr$sampled))
}

# bioma de cada celula (centro da celula dentro do poligono); "Fora dos biomas" se nao cair em nenhum
.cells_biome <- function(xy, biomes, biome_col = "name_biome") {
  s2_old <- sf::sf_use_s2(FALSE); on.exit(sf::sf_use_s2(s2_old), add = TRUE)
  b <- sf::st_make_valid(sf::st_transform(biomes, 4326))
  hit <- sf::st_intersects(sf::st_as_sf(xy[, c("lon", "lat")], coords = c("lon", "lat"), crs = 4326), b)
  idx <- vapply(hit, function(i) if (length(i)) i[1] else NA_integer_, integer(1))
  out <- as.character(sf::st_drop_geometry(b)[[biome_col]])[idx]; out[is.na(out)] <- "Fora dos biomas"; out
}

#' Modelos nulos por permutacao do fluxo estimado nas celulas x meses pareadas
#'
#' Embaralha a estimativa (linear no delta, entao embaralhar o fluxo da celula x mes equivale a embaralhar o delta agregado)
#' e recalcula a correlacao com a referencia, para testar se o desempenho supera o acaso. Tres esquemas:
#'  - "time": dentro de cada celula, permuta os meses (mantem o padrao espacial medio e destroi o alinhamento no tempo);
#'  - "space": dentro de cada ano x mes, permuta as celulas (mantem a distribuicao em cada mes e destroi o padrao espacial);
#'  - "both": permuta todas as celulas x meses (nenhuma estrutura espaco-temporal).
#' Estatisticas: r em celula x mes (Brasil) e r do balanco anual (Tg C, 9 anos) por grupo (Brasil e biomas). A diferenca entre
#' o observado e o nulo "time" mede a habilidade temporal; entre o observado e o nulo "space", a habilidade espacial.
#'
#' @param cells celulas x mes pareadas (`compare_flux(...)$cells`): lon, lat, year, month, est, ref, biome, area_m2, ndays
#' @param n_perm numero de permutacoes por esquema
#' @param seed semente
#' @param schemes esquemas a rodar
#' @return lista: summary (observado, media/desvio/IC95% do nulo e p unilateral, por esquema x estatistica x grupo) e null (valores do nulo)
null_models <- function(cells, n_perm = 1000, seed = 1, schemes = c("time", "space", "both")) {
  d <- as.data.frame(cells); n <- nrow(d)
  w <- d$area_m2 * d$ndays / 1e12
  gnames <- c("Brasil", sort(unique(d$biome)))
  # indice (grupo x ano) de cada celula x mes: Brasil + o proprio bioma
  ids <-rbind(data.frame(row = seq_len(n), key = paste("Brasil", d$year), group = "Brasil", year = d$year),
               data.frame(row = seq_len(n), key = paste(d$biome, d$year), group = d$biome, year = d$year))
  keys <- sort(unique(ids$key)); ids$ki <- match(ids$key, keys)
  meta <- unique(ids[, c("key", "group", "year")]); meta <- meta[match(keys, meta$key), ]
  # soma por (grupo x ano) do vetor v[row] * w[row]
  bal <- function(v) { s <- numeric(length(keys)); tt <- tapply(v[ids$row] * w[ids$row], ids$ki, sum); s[as.integer(names(tt))] <- tt; s }
  ref_bal <- bal(d$ref); wsum <- bal(rep(1, n))
  # r do balanco anual (soma, Tg C) e do fluxo medio anual (soma / area x tempo pareados, sem o efeito do numero de celulas amostradas)
  stat <- function(est) {
    est_b <- bal(est)
    rr <- function(a, b) vapply(gnames, function(g) { i <- meta$group == g; if (sum(i) >= 3 && stats::sd(a[i]) > 0 && stats::sd(b[i]) > 0) stats::cor(a[i], b[i]) else NA_real_ }, 0)
    c(cellmonth = stats::cor(est, d$ref), rr(est_b, ref_bal), rr(est_b / wsum, ref_bal / wsum))
  }
  obs <- stat(d$est)
  cell_id <- paste(d$lon, d$lat); cell_rows <- split(seq_len(n), cell_id)
  ym_rows <- split(seq_len(n), paste(d$year, d$month))
  perm_idx <- function(scheme) {
    out <- seq_len(n)
    if (scheme == "time") for (i in cell_rows) out[i] <- i[sample.int(length(i))]
    else if (scheme == "space") for (i in ym_rows) out[i] <- i[sample.int(length(i))]
    else out <- sample.int(n)
    out
  }
  set.seed(seed)
  nul <- lapply(schemes, function(s) { message("permutacoes: ", s); t(vapply(seq_len(n_perm), function(k) stat(d$est[perm_idx(s)]), numeric(length(obs)))) })
  names(nul) <- schemes
  sm <- do.call(rbind, lapply(schemes, function(s) {
    m <- nul[[s]]
    data.frame(scheme = s, statistic = c("r_cellmonth", rep("r_annual", length(gnames)), rep("r_annual_mean", length(gnames))), group = c("Brasil", gnames, gnames),
               observed = unname(obs), null_mean = colMeans(m, na.rm = TRUE), null_sd = apply(m, 2, stats::sd, na.rm = TRUE),
               null_q95 = apply(m, 2, stats::quantile, 0.95, na.rm = TRUE),
               p = vapply(seq_along(obs), function(j) (1 + sum(m[, j] >= obs[j], na.rm = TRUE)) / (1 + sum(is.finite(m[, j]))), 0))
  }))
  rownames(sm) <- NULL; sm$z <- (sm$observed - sm$null_mean) / sm$null_sd
  # esquema que nao altera a estatistica (ex.: "space" mantem a soma mensal do Brasil): sem nulo, sem teste
  deg <- !is.finite(sm$null_sd) | sm$null_sd < 1e-10; sm$p[deg] <- NA_real_; sm$z[deg] <- NA_real_; sm$observed[deg] <- NA_real_
  message(sprintf("%d celulas x meses, %d permutacoes por esquema", n, n_perm))
  list(summary = tibble::as_tibble(sm), null = nul, observed = obs, n = n, n_perm = n_perm)
}

#' Figuras da analise da amostragem e dos modelos nulos
#' @param cov saida de sampling_coverage()
#' @param nul saida de null_models()
#' @param biomes sf dos biomas (mapa de cobertura)
#' @param south_america sf de fundo (opcional)
#' @param out_dir pasta de saida
plot_sampling <- function(cov, nul, biomes, south_america = NULL, out_dir = "figs_sampling") {
  library(ggplot2); dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  en <- c("Brasil" = "Brazil", "Amazônia" = "Amazon", "Caatinga" = "Caatinga", "Cerrado" = "Cerrado", "Mata Atlântica" = "Atlantic Forest", "Pampa" = "Pampa", "Pantanal" = "Pantanal")
  lab_g <- function(x) factor(unname(en[x]), levels = unname(en))
  th <- theme_bw(base_size = 10, base_family = "Times New Roman") + theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey92"), strip.text = element_text(face = "bold"))
  save <- function(p, f, w, h) { ragg::agg_png(file.path(out_dir, f), width = w, height = h, units = "in", res = 300); print(p); grDevices::dev.off() }

  # 1. fracao amostrada por bioma e mes
  d1 <- cov$by_biome_month; d1$g <- lab_g(d1$group)
  p1 <- ggplot(d1, aes(factor(month, labels = month.abb), g, fill = 100 * frac_sampled)) + geom_tile(colour = "white") +
    geom_text(aes(label = sprintf("%.0f", 100 * frac_sampled)), size = 2.6, family = "Times New Roman", colour = "white") +
    scale_fill_viridis_c(option = "mako", direction = -1, limits = c(0, NA), name = "Cells × months\nsampled (%)") + labs(x = NULL, y = NULL) + th + theme(panel.grid = element_blank())
  save(p1, "coverage_biome_month.png", 8, 4)

  # 2. mapa: fracao de meses amostrados por celula
  b <- sf::st_make_valid(biomes)
  p2 <- ggplot() + (if (!is.null(south_america)) geom_sf(data = south_america, fill = "grey92", colour = "grey70", linewidth = 0.2)) +
    geom_tile(data = cov$by_cell, aes(lon, lat, fill = 100 * frac_months_sampled), width = 1, height = 1) + geom_sf(data = b, fill = NA, colour = "black", linewidth = 0.25) +
    scale_fill_viridis_c(option = "mako", direction = -1, limits = c(0, 100), name = "Months with\nan estimate (%)") +
    coord_sf(xlim = c(-74.5, -34), ylim = c(-34, 5.5), expand = FALSE) + labs(x = NULL, y = NULL) + th
  save(p2, "coverage_map.png", 6.5, 6)

  # 3. a referencia nas celulas amostradas representa a de toda a grade? (media anual do fluxo de referencia, por bioma)
  e <- cov$effect; e$g <- lab_g(e$group); s <- cov$effect_summary; s$g <- lab_g(s$group)
  s$txt <- sprintf("r = %.2f\nbias = %.3f", s$r_years, s$bias)
  p3 <- ggplot(e, aes(mean_all, mean_sampled)) + geom_abline(linetype = "22", colour = "grey35") + geom_point(size = 1.6, colour = "#0B6E6E") +
    geom_text(data = s, aes(x = -Inf, y = Inf, label = txt), inherit.aes = FALSE, hjust = -0.05, vjust = 1.2, size = 2.5, family = "Times New Roman") +
    facet_wrap(~g, scales = "free", ncol = 4) +
    labs(x = expression("Reference mean over all cells × months (g C m"^-2*" d"^-1*")"), y = expression("Reference mean over sampled cells × months (g C m"^-2*" d"^-1*")")) + th
  save(p3, "sampling_effect.png", 11, 6)

  # 4. observado x nulo (balanco anual por grupo e celula x mes), por esquema
  sm <- nul$summary; sm$g <- lab_g(sm$group)
  sm$scheme <- factor(sm$scheme, levels = c("time", "space", "both"), labels = c("Time shuffled (within cell)", "Space shuffled (within month)", "Fully shuffled"))
  a <- sm[sm$statistic == "r_annual_mean", ]
  p4 <- ggplot(a, aes(g)) + geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.3) +
    geom_linerange(aes(ymin = null_mean - 1.96 * null_sd, ymax = null_q95), colour = "grey55", linewidth = 3, alpha = 0.6) +
    geom_point(aes(y = observed), colour = "#D55E00", size = 2.2) + facet_wrap(~scheme, ncol = 1) +
    labs(x = NULL, y = "Correlation of annual mean flux (r)", caption = "Orange: observed. Grey band: null distribution (mean − 1.96 SD to 95th percentile). No null for Brazil when space is shuffled (monthly total unchanged).") + th +
    theme(axis.text.x = element_text(angle = 25, hjust = 1))
  save(p4, "null_annual_r.png", 7.5, 8)

  cm <- sm[sm$statistic == "r_cellmonth", ]
  dn <- do.call(rbind, lapply(names(nul$null), function(s) data.frame(scheme = s, r = nul$null[[s]][, 1])))
  dn$scheme <- factor(dn$scheme, levels = c("time", "space", "both"), labels = levels(sm$scheme))
  p5 <- ggplot(dn, aes(r)) + geom_histogram(bins = 40, fill = "grey70", colour = "white") + geom_vline(data = cm, aes(xintercept = observed), colour = "#D55E00", linewidth = 0.8) +
    geom_text(data = cm, aes(x = observed, y = Inf, label = sprintf("observed r = %.2f", observed)), hjust = 1.1, vjust = 1.5, size = 2.8, family = "Times New Roman", colour = "#D55E00") +
    facet_wrap(~scheme, ncol = 1, scales = "free_y") + labs(x = "Correlation (cell × month, Brazil)", y = "Permutations") + th
  save(p5, "null_cellmonth_r.png", 6.5, 7)
  invisible(list(p1 = p1, p2 = p2, p3 = p3, p4 = p4, p5 = p5))
}
