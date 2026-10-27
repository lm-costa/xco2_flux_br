#' Teste controlado (OSSE) do metodo delta com o XCO2 simulado pelos modelos do MIP
#'
#' Aplica a mesma conversao delta -> fluxo (fco2_from_delta) e a mesma agregacao (agg_xco2_flux) ao XCO2 simulado por cada
#' modelo do MIP, amostrado nas sondagens reais do OCO-2, e compara o resultado ao fluxo conhecido do proprio modelo.
#' Para cada grupo, o "delta" e o XCO2 simulado do experimento A (LNLGIS) menos o do experimento B (IS), nas mesmas sondagens,
#' e a referencia e o incremento de fluxo do mesmo grupo (LNLGIS - IS). Nao ha erro de observacao nem de transporte: o que
#' sobra de diferenca vem da propria conversao (f_a, tau, coluna homogenea) e da amostragem do satelite (celulas x meses com
#' sondagem), isto e, do vies intrinseco do metodo.
#'
#' @param xco2_dir pasta com os rds de XCO2 por grupo e experimento (`<Grupo>__<Experimento>.rds`, saida do mip_extractor)
#' @param flux_dir pasta com os rds de fluxo por grupo e experimento (`<Grupo>__<Experimento>.rds`)
#' @param exp_a,exp_b experimentos (A - B)
#' @param biomes sf dos biomas
#' @param years anos da comparacao
#' @param tau_days,flux_fraction parametros da conversao (os mesmos do main.R)
#' @param min_days minimo de dias com sondagem por celula x mes
#' @param groups vetor com os grupos a usar (NULL = todos os que tem os dois experimentos nos dois conjuntos)
#' @return lista: metrics (grupo do MIP x Brasil/bioma: bias, rmse, r, slope em celula x mes), balance_year (Tg C),
#'         balance_total (Tg C, com a razao estimado/verdadeiro), annual_r (r do balanco anual, por modelo e grupo),
#'         summary (mediana e faixa entre os modelos), n_soundings
osse_delta <- function(xco2_dir = "data/xco2_pre_processed", flux_dir = "data/Fluxes_MIP_completo", exp_a = "LNLGIS", exp_b = "IS",
                       biomes, years = 2015:2023, tau_days = 2.5, flux_fraction = 0.2, min_days = 1, groups = NULL) {
  inc <- mip_increment(flux_dir, exp_a, exp_b, by_group = TRUE)
  lf <- function(exp) list.files(xco2_dir, paste0("__", exp, "\\.rds$"), full.names = TRUE)
  grp <- function(f) sub("__.*$", "", basename(f))
  fa <- lf(exp_a); fb <- lf(exp_b)
  gs <- Reduce(intersect, list(grp(fa), grp(fb), unique(inc$group)))
  if (!is.null(groups)) gs <- intersect(gs, groups)
  if (!length(gs)) stop("nenhum grupo com XCO2 e fluxo nos dois experimentos")
  message(sprintf("OSSE: %d grupos (%s)", length(gs), paste(gs, collapse = ", ")))

  one <- lapply(gs, function(g) {
    a <- readRDS(fa[grp(fa) == g]); b <- readRDS(fb[grp(fb) == g])
    m <- merge(a[, c("lon", "lat", "time", "datetime", "xco2_sim", "psurf", "tcwv")], b[, c("lon", "lat", "time", "xco2_sim")],
               by = c("lon", "lat", "time"), suffixes = c("_a", "_b"))
    m$delta <- m$xco2_sim_a - m$xco2_sim_b
    m <- fco2_from_delta(m, delta = "delta", method = "massa", tau_days = tau_days, flux_fraction = flux_fraction)
    ref <- inc[inc$group == g, c("lon", "lat", "year", "month", "inc")]; names(ref)[5] <- "net_flux"
    ag <- agg_xco2_flux(m, ref, vars = "fco2", method = "dois_estagios", min_days = min_days, join = "inner")
    r <- suppressMessages(compare_flux(ag, flux_all = ref, biomes = biomes, years = years, min_days = min_days, plot = FALSE))
    tag <- function(x) { x$model <- g; x }
    list(metrics = tag(r$metrics), balance_year = tag(r$balance_year), balance_total = tag(r$balance_total),
         n = data.frame(model = g, n_soundings = nrow(m), mean_delta = mean(m$delta, na.rm = TRUE), sd_delta = stats::sd(m$delta, na.rm = TRUE)))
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
       params = list(tau_days = tau_days, flux_fraction = flux_fraction, exp_a = exp_a, exp_b = exp_b, years = years))
}

#' Figuras do teste controlado: balanco anual (verdadeiro x OSSE) por bioma e resumo das metricas entre os modelos
#' @param osse saida de osse_delta()
#' @param out_dir pasta de saida
plot_osse <- function(osse, out_dir = "figs_osse") {
  library(ggplot2); dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  en <- c("Brasil" = "Brazil", "Amazônia" = "Amazon", "Caatinga" = "Caatinga", "Cerrado" = "Cerrado", "Mata Atlântica" = "Atlantic Forest", "Pampa" = "Pampa", "Pantanal" = "Pantanal")
  lab_g <- function(x) factor(unname(en[x]), levels = unname(en))
  th <- theme_bw(base_size = 10, base_family = "Times New Roman") + theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey92"),
        strip.text = element_text(face = "bold"), legend.position = "none")
  save <- function(p, f, w, h) { ragg::agg_png(file.path(out_dir, f), width = w, height = h, units = "in", res = 300); print(p); grDevices::dev.off() }

  # 1. balanco anual: fluxo verdadeiro do modelo (x) contra o recuperado pelo delta com o XCO2 simulado (y)
  by <- osse$balance_year; by$g <- lab_g(by$group)
  lab <- osse$summary; lab$g <- lab_g(lab$group)
  lab$txt <- sprintf("median r = %.2f\nratio = %.2f", lab$r_annual, lab$ratio_total)
  p1 <- ggplot(by, aes(ref_TgC, est_TgC, colour = model)) + geom_abline(linetype = "22", colour = "grey35") + geom_hline(yintercept = 0, colour = "grey80", linewidth = 0.25) +
    geom_vline(xintercept = 0, colour = "grey80", linewidth = 0.25) + geom_point(size = 1.1, alpha = 0.8) +
    geom_text(data = lab, aes(x = -Inf, y = Inf, label = txt), inherit.aes = FALSE, hjust = -0.05, vjust = 1.2, size = 2.5, family = "Times New Roman") +
    facet_wrap(~g, scales = "free", ncol = 4) +
    labs(x = expression("Model annual balance, LNLGIS − IS (Tg C yr"^-1*")"), y = expression("Annual balance recovered from simulated XCO"[2]*" (Tg C yr"^-1*")")) + th
  save(p1, "osse_annual_scatter.png", 11, 6.5)

  # 2. r (celula x mes e anual) e razao do balanco total, por grupo (um ponto por modelo)
  mt <- osse$metrics; mt$g <- lab_g(mt$group)
  ar <- osse$annual_r; ar$g <- lab_g(ar$group)
  # a razao do balanco total (estimado / modelo) e instavel quando o total do modelo e proximo de zero; a inclinacao
  # (estimado sobre modelo, celula x mes) mede o mesmo vies de escala e e estavel
  k3 <- "Slope (estimate on model, cell × month)"
  d <- rbind(data.frame(g = mt$g, v = mt$r, k = "r (cell × month)"), data.frame(g = ar$g, v = ar$r_annual, k = "r (annual balance)"),
             data.frame(g = mt$g, v = mt$slope, k = k3))
  d$k <- factor(d$k, levels = c("r (cell × month)", "r (annual balance)", k3))
  p2 <- ggplot(d, aes(g, v)) + geom_hline(data = data.frame(k = factor(k3, levels = levels(d$k)), y = 1), aes(yintercept = y), colour = "grey50", linetype = "22") +
    geom_boxplot(outlier.shape = NA, fill = "grey90", colour = "grey30", linewidth = 0.35, width = 0.6) + geom_jitter(width = 0.15, size = 0.9, alpha = 0.7, colour = "#0B6E6E") +
    facet_wrap(~k, scales = "free_y", ncol = 1) + labs(x = NULL, y = NULL) + th + theme(axis.text.x = element_text(angle = 25, hjust = 1))
  save(p2, "osse_summary.png", 7.5, 8)
  invisible(list(p1 = p1, p2 = p2))
}
