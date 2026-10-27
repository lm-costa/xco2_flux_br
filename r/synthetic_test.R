#' Teste controlado com dados sinteticos do metodo delta (XCO2 simulado pelos modelos do MIP)
#'
#' Reproduz a estimativa real, mas com o XCO2 simulado por cada modelo do MIP no lugar do observado, amostrado nas sondagens
#' reais do OCO-2. O XCO2 que faz o papel da observacao do satelite e o simulado do experimento `exp_sim` (LNLG: assimila so o
#' OCO-2 sobre terra, sem in situ, para nao carregar o vies das observacoes in situ) e o fundo e o simulado do experimento `exp_bkg`
#' (IS), como na estimativa real. O delta passa pela mesma conversao (fco2_from_delta) e pela mesma agregacao (agg_xco2_flux), e o
#' resultado e comparado ao fluxo DIRETO do mesmo modelo no experimento `exp_flux` (LNLGIS, a mesma referencia da comparacao real).
#' Nao ha erro de observacao: o que sobra de diferenca vem da conversao (f_a, tau, coluna homogenea), da amostragem do satelite e
#' de a referencia conter mais do que o delta captura.
#' Limites: nao e um OSSE completo (sem erro de observacao, sem recuperacao inversa) e nao mostra que o fluxo e identificavel a partir do
#' XCO2; mostra quanto do fluxo de um modelo o delta reproduz dentro do mundo desse modelo (um limite superior para os dados reais).
#'
#' @param xco2_dir pasta com os rds de XCO2 por grupo e experimento (`<Grupo>__<Experimento>.rds`, saida do mip_extractor)
#' @param flux_dir pasta com os rds de fluxo por grupo e experimento (`<Grupo>__<Experimento>.rds`)
#' @param exp_sim experimento cujo XCO2 simulado faz o papel da observacao do satelite
#' @param exp_bkg experimento do fundo (o mesmo da estimativa real)
#' @param exp_flux experimento do fluxo de referencia (por padrao o fluxo direto, nao o incremento)
#' @param ref "direct" (net_flux do exp_flux) ou "increment" (net_flux do exp_flux menos o do exp_bkg, do mesmo grupo)
#' @param biomes sf dos biomas
#' @param years anos da comparacao
#' @param tau_days,flux_fraction parametros da conversao (os mesmos do main.R)
#' @param min_days minimo de dias com sondagem por celula x mes
#' @param groups vetor com os grupos a usar (NULL = todos os que tem XCO2 nos dois experimentos e fluxo no de referencia)
#' @param max_abs_delta descarta sondagens com |delta| acima deste valor (ppm); remove valores simulados espurios (o LNLG do CTE-FMI
#'                      tem diferencas de ate 6000 ppm em cerca de 1700 sondagens); nos demais modelos remove poucas ou nenhuma
#' @return lista: metrics (grupo do MIP x Brasil/bioma: bias, rmse, r, slope em celula x mes), balance_year (Tg C),
#'         balance_total (Tg C, com a razao estimado/verdadeiro), annual_r (r do balanco anual, por modelo e grupo),
#'         summary (mediana e faixa entre os modelos), n_soundings
synthetic_test <- function(xco2_dir = "data/xco2_pre_processed", flux_dir = "data/Fluxes_MIP_completo",
                       exp_sim = "LNLG", exp_bkg = "IS", exp_flux = "LNLGIS",
                       biomes, years = 2015:2023, tau_days = 2.5, flux_fraction = 0.2, min_days = 1, groups = NULL,
                       max_abs_delta = 15, ref = c("direct", "increment")) {
  ref_mode <- match.arg(ref)
  lf <- function(dir, exp) { f <- list.files(dir, paste0("__", exp, "\\.rds$"), full.names = TRUE); f[!grepl("EnsMean|EnsStd", f)] }
  grp <- function(f) sub("__.*$", "", basename(f))
  fa <- lf(xco2_dir, exp_sim); fb <- lf(xco2_dir, exp_bkg); ff <- lf(flux_dir, exp_flux); fbk <- lf(flux_dir, exp_bkg)
  gs <- Reduce(intersect, c(list(grp(fa), grp(fb), grp(ff)), if (ref_mode == "increment") list(grp(fbk))))
  if (!is.null(groups)) gs <- intersect(gs, groups)
  if (!length(gs)) stop("nenhum grupo com XCO2 nos dois experimentos e fluxo no de referencia")
  message(sprintf("Teste sintetico: %d grupos (%s); delta = %s - %s, referencia = %s do %s", length(gs), paste(gs, collapse = ", "), exp_sim, exp_bkg, if (ref_mode == "direct") "fluxo direto" else paste0("incremento ", exp_flux, " - ", exp_bkg), exp_flux))

  one <- lapply(gs, function(g) {
    a <- readRDS(fa[grp(fa) == g]); b <- readRDS(fb[grp(fb) == g])
    m <- merge(a[, c("lon", "lat", "time", "datetime", "xco2_sim", "psurf", "tcwv")], b[, c("lon", "lat", "time", "xco2_sim")],
               by = c("lon", "lat", "time"), suffixes = c("_a", "_b"))
    m$delta <- m$xco2_sim_a - m$xco2_sim_b
    bad <- !is.finite(m$delta) | abs(m$delta) > max_abs_delta   # valores simulados espurios (ex.: CTE-FMI, ate 6000 ppm)
    n_bad <- sum(bad); m <- m[!bad, ]
    m <- fco2_from_delta(m, delta = "delta", method = "massa", tau_days = tau_days, flux_fraction = flux_fraction)
    ref <- .mip_flux_group(ff[grp(ff) == g])
    if (ref_mode == "increment") {
      r0 <- .mip_flux_group(fbk[grp(fbk) == g]); names(r0)[5] <- "v0"
      ref <- merge(ref, r0, by = c("lon", "lat", "year", "month")); ref$net_flux <- ref$net_flux - ref$v0; ref$v0 <- NULL
    }
    ag <- agg_xco2_flux(m, ref, vars = "fco2", method = "dois_estagios", min_days = min_days, join = "inner")
    r <- suppressMessages(compare_flux(ag, flux_all = ref, biomes = biomes, years = years, min_days = min_days, plot = FALSE))
    tag <- function(x) { x$model <- g; x }
    list(metrics = tag(r$metrics), balance_year = tag(r$balance_year), balance_total = tag(r$balance_total),
         n = data.frame(model = g, n_soundings = nrow(m), n_removed = n_bad, mean_delta = mean(m$delta, na.rm = TRUE), sd_delta = stats::sd(m$delta, na.rm = TRUE)))
  })
  bind <- function(k) do.call(rbind, lapply(one, `[[`, k))
  metrics <- bind("metrics"); by <- bind("balance_year"); bt <- bind("balance_total"); n <- bind("n")
  bt$ratio <- bt$est_TgC / bt$ref_TgC

  annual_r <- do.call(rbind, lapply(split(by, list(by$model, by$group), drop = TRUE), function(d) {
    ok <- nrow(d) >= 3 && stats::sd(d$est_TgC) > 0 && stats::sd(d$ref_TgC) > 0
    data.frame(model = d$model[1], group = d$group[1], n_years = nrow(d), r_annual = if (ok) stats::cor(d$est_TgC, d$ref_TgC) else NA_real_,
               rmse_annual = sqrt(mean((d$est_TgC - d$ref_TgC)^2)), bias_annual = mean(d$est_TgC - d$ref_TgC))
  }))
  rownames(annual_r) <- NULL

  q <- function(x) c(med = stats::median(x, na.rm = TRUE), lo = min(x, na.rm = TRUE), hi = max(x, na.rm = TRUE))
  sm <- do.call(rbind, lapply(split(metrics, metrics$group), function(d) {
    a <- annual_r[annual_r$group == d$group[1], ]; t <- bt[bt$group == d$group[1], ]
    data.frame(group = d$group[1], n_models = nrow(d),
               r_cellmonth = q(d$r)[1], r_cellmonth_min = q(d$r)[2], r_cellmonth_max = q(d$r)[3],
               slope = q(d$slope)[1], slope_min = q(d$slope)[2], slope_max = q(d$slope)[3],
               r_annual = q(a$r_annual)[1], r_annual_min = q(a$r_annual)[2], r_annual_max = q(a$r_annual)[3],
               ratio_total = q(t$ratio)[1], ratio_min = q(t$ratio)[2], ratio_max = q(t$ratio)[3],
               bias_ratio_pct = 100 * (q(t$ratio)[1] - 1),
               fa_over_tau_implied = (flux_fraction / tau_days) / q(d$slope)[1])   # f_a/tau (d-1) que daria inclinacao 1 neste grupo
  }))
  rownames(sm) <- NULL
  list(metrics = tibble::as_tibble(metrics), balance_year = tibble::as_tibble(by), balance_total = tibble::as_tibble(bt),
       annual_r = tibble::as_tibble(annual_r), summary = tibble::as_tibble(sm), n_soundings = tibble::as_tibble(n),
       params = list(tau_days = tau_days, flux_fraction = flux_fraction, exp_sim = exp_sim, exp_bkg = exp_bkg, exp_flux = exp_flux, ref = ref_mode, years = years))
}

# fluxo direto (net_flux, ou land + ocean) de um grupo e experimento, no formato do agg_xco2_flux()/compare_flux()
.mip_flux_group <- function(file, flux = "net_flux") {
  d <- readRDS(file)
  if (!flux %in% names(d)) d[[flux]] <- d$land_flux + d$ocean_flux
  d <- d[is.finite(d[[flux]]), c("lon", "lat", "year", "month", flux)]
  d$lon <- round(d$lon, 4); d$lat <- round(d$lat, 4); names(d)[5] <- "net_flux"; d
}

#' Figuras do teste controlado: balanco anual (modelo x recuperado) por bioma e resumo das metricas entre os modelos
#' @param syn saida de synthetic_test()
#' @param out_dir pasta de saida
plot_synthetic <- function(syn, out_dir = "figs_synthetic") {
  library(ggplot2); dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  en <- c("Brasil" = "Brazil", "Amazônia" = "Amazon", "Caatinga" = "Caatinga", "Cerrado" = "Cerrado", "Mata Atlântica" = "Atlantic Forest", "Pampa" = "Pampa", "Pantanal" = "Pantanal")
  lab_g <- function(x) factor(unname(en[x]), levels = unname(en))
  th <- theme_bw(base_size = 10, base_family = "Times New Roman") + theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey92"),
        strip.text = element_text(face = "bold"), legend.position = "none")
  save <- function(p, f, w, h) { ragg::agg_png(file.path(out_dir, f), width = w, height = h, units = "in", res = 300); print(p); grDevices::dev.off() }
  p <- syn$params

  # 1. balanco anual: fluxo direto do modelo (x) contra o recuperado pelo delta com o XCO2 simulado (y)
  by <- syn$balance_year; by$g <- lab_g(by$group)
  lab <- syn$summary; lab$g <- lab_g(lab$group)
  lab$txt <- sprintf("median r = %.2f\nmedian slope = %.2f", lab$r_annual, lab$slope)
  p1 <- ggplot(by, aes(ref_TgC, est_TgC, colour = model)) + geom_abline(linetype = "22", colour = "grey35") + geom_hline(yintercept = 0, colour = "grey80", linewidth = 0.25) +
    geom_vline(xintercept = 0, colour = "grey80", linewidth = 0.25) + geom_point(size = 1.1, alpha = 0.8) +
    geom_text(data = lab, aes(x = -Inf, y = Inf, label = txt), inherit.aes = FALSE, hjust = -0.05, vjust = 1.2, size = 2.5, family = "Times New Roman") +
    facet_wrap(~g, scales = "free", ncol = 4) +
    labs(x = bquote("Model annual balance, "*.(p$exp_flux)*" net flux (Tg C yr"^-1*")"),
         y = bquote("Annual balance recovered from simulated XCO"[2]*" ("*.(p$exp_sim)*" − "*.(p$exp_bkg)*", Tg C yr"^-1*")")) + th
  save(p1, "synthetic_annual_scatter.png", 11, 6.5)

  # 2. r (celula x mes e anual) e inclinacao, por grupo (um ponto por modelo). A razao do balanco total (estimado / modelo)
  #    fica na tabela, mas e instavel quando o total do modelo e proximo de zero; a inclinacao mede o mesmo vies de escala
  mt <- syn$metrics; mt$g <- lab_g(mt$group)
  ar <- syn$annual_r; ar$g <- lab_g(ar$group)
  k3 <- "Slope (estimate on model, cell × month)"
  d <- rbind(data.frame(g = mt$g, v = mt$r, k = "r (cell × month)"), data.frame(g = ar$g, v = ar$r_annual, k = "r (annual balance)"),
             data.frame(g = mt$g, v = mt$slope, k = k3))
  d$k <- factor(d$k, levels = c("r (cell × month)", "r (annual balance)", k3))
  p2 <- ggplot(d, aes(g, v)) + geom_hline(data = data.frame(k = factor(k3, levels = levels(d$k)), y = 1), aes(yintercept = y), colour = "grey50", linetype = "22") +
    geom_boxplot(outlier.shape = NA, fill = "grey90", colour = "grey30", linewidth = 0.35, width = 0.6) + geom_jitter(width = 0.15, size = 0.9, alpha = 0.7, colour = "#0B6E6E") +
    facet_wrap(~k, scales = "free_y", ncol = 1) + labs(x = NULL, y = NULL) + th + theme(axis.text.x = element_text(angle = 25, hjust = 1))
  save(p2, "synthetic_summary.png", 7.5, 8)
  invisible(list(p1 = p1, p2 = p2))
}

#' Compara cenarios do teste controlado (qual experimento faz o papel do satelite e qual e a referencia)
#' @param scn lista nomeada de saidas de synthetic_test() (um elemento por cenario)
#' @param out_dir pasta de saida das figuras (NULL = nao salva)
#' @return lista: table (mediana e faixa entre os modelos de r em celula x mes, r anual e inclinacao, por cenario e grupo) e plot
compare_synthetic <- function(scn, out_dir = "figs_synthetic") {
  library(ggplot2)
  en <- c("Brasil" = "Brazil", "Amazônia" = "Amazon", "Caatinga" = "Caatinga", "Cerrado" = "Cerrado", "Mata Atlântica" = "Atlantic Forest", "Pampa" = "Pampa", "Pantanal" = "Pantanal")
  tab <- do.call(rbind, lapply(names(scn), function(k) { s <- as.data.frame(scn[[k]]$summary); s$scenario <- k; s }))
  tab <- tab[, c("scenario", "group", "n_models", "r_cellmonth", "r_cellmonth_min", "r_cellmonth_max", "r_annual", "r_annual_min", "r_annual_max", "slope", "slope_min", "slope_max")]
  long <- do.call(rbind, lapply(names(scn), function(k) {
    m <- scn[[k]]$metrics; a <- scn[[k]]$annual_r
    rbind(data.frame(scenario = k, group = m$group, model = m$model, metric = "r (cell × month)", v = m$r),
          data.frame(scenario = k, group = a$group, model = a$model, metric = "r (annual balance)", v = a$r_annual),
          data.frame(scenario = k, group = m$group, model = m$model, metric = "Slope (estimate on model)", v = m$slope))
  }))
  long$g <- factor(unname(en[long$group]), levels = unname(en)); long$scenario <- factor(long$scenario, levels = names(scn))
  long$metric <- factor(long$metric, levels = c("r (cell × month)", "r (annual balance)", "Slope (estimate on model)"))
  p <- ggplot(long, aes(g, v, fill = scenario)) + geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
    geom_boxplot(outlier.size = 0.6, linewidth = 0.3, width = 0.75, position = position_dodge(0.8)) +
    facet_wrap(~metric, scales = "free_y", ncol = 1) + scale_fill_brewer(palette = "Set2") + labs(x = NULL, y = NULL, fill = NULL) +
    theme_bw(base_size = 10, base_family = "Times New Roman") + theme(legend.position = "bottom", panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey92"),
          strip.text = element_text(face = "bold"), axis.text.x = element_text(angle = 25, hjust = 1)) + guides(fill = guide_legend(ncol = 1))
  if (!is.null(out_dir)) { dir.create(out_dir, showWarnings = FALSE, recursive = TRUE); ragg::agg_png(file.path(out_dir, "synthetic_scenarios.png"), width = 8.5, height = 9.5, units = "in", res = 300); print(p); grDevices::dev.off() }
  list(table = tibble::as_tibble(tab), plot = p)
}
