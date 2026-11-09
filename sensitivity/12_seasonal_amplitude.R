# Teste da serie mensal x1.5 (sugestao de D. Baker: aumentar a amplitude do ciclo sazonal do fluxo estimado).
# Duas formas: (a) amplitude: o desvio da serie mensal em relacao a media da propria serie e multiplicado por k, mantendo a media
# (a correlacao e o balanco anual nao mudam); (b) serie inteira x k (equivale a multiplicar o fluxo por k, muda a media).
# Roda no caso base (flag 1) e no peso 0,5 do flag 0, com a referencia LNLGIS de 12 grupos (rodar na branch fa-pbl-por-bioma).
source("D:/R/xco2_flux_br/sensitivity/variant_lib.R"); suppressMessages({library(ggplot2); library(tidyr)})
stopifnot(any(grepl("LNLGIS", list.files("data/Fluxes_MIP"))))
ens <- add_assimilate_flag(readRDS("data/xco2_pre_processed/ensemble/ensemble__IS.rds"))
ens <- ens |> mutate(delta = xco2 - xco2_ens_mean, sigma = sqrt(xco2_ens_se^2 + uncertanty^2 + model_error^2), w = ifelse(assimilate_flag == 0, 0.5, 1))
runs <- list("Flag 1 (base case)" = run_variant(ens |> filter(assimilate_flag == 1)),
             "Flag 0 with weight 0.5" = run_variant(ens, weight = "w"))
grp_en <- c("Brasil" = "Brazil", "Amazônia" = "Amazon", "Cerrado" = "Cerrado", "Caatinga" = "Caatinga", "Mata Atlântica" = "Atlantic Forest", "Pampa" = "Pampa", "Pantanal" = "Pantanal")
scale_series <- function(fm, k, mode) fm |> group_by(group) |> mutate(est_k = if (mode == "amplitude") mean(est_flux) + k * (est_flux - mean(est_flux)) else k * est_flux) |> ungroup()
met <- function(d) d |> group_by(group) |> summarise(
  r_mon = cor(est_k, ref_flux), rmse_mon = sqrt(mean((est_k - ref_flux)^2)), diff_mon = mean(est_k - ref_flux),
  sd_ratio = sd(est_k) / sd(ref_flux), .groups = "drop")
met_seas <- function(d) d |> group_by(group, month) |> summarise(est = mean(est_k), ref = mean(ref_flux), .groups = "drop") |> group_by(group) |>
  summarise(r_seas = cor(est, ref), rmse_seas = sqrt(mean((est - ref)^2)), amp_ratio = (max(est) - min(est)) / (max(ref) - min(ref)), .groups = "drop")
S <- bind_rows(lapply(names(runs), function(v) { fm <- runs[[v]]$flux_monthly
  bind_rows(lapply(list(c(1, "amplitude"), c(1.5, "amplitude"), c(2, "amplitude"), c(1.5, "whole series")), function(p) {
    d <- scale_series(fm, as.numeric(p[1]), p[2]); left_join(met(d), met_seas(d), by = "group") |> mutate(variant = v, k = as.numeric(p[1]), mode = ifelse(as.numeric(p[1]) == 1, "none", p[2])) })) }))
S$group_en <- unname(grp_en[S$group]); write.csv(S, "output/sens_seasonal_amplitude.csv", row.names = FALSE)
print(as.data.frame(S |> filter(group %in% c("Brasil", "Caatinga", "Cerrado", "Amazônia")) |> select(variant, group, k, mode, r_mon, rmse_mon, diff_mon, sd_ratio, r_seas, rmse_seas, amp_ratio) |> arrange(group, variant, mode, k)), digits = 2)

# ---- figura: serie mensal e ciclo sazonal medio (Brasil, Caatinga, Cerrado), caso base ----
dir.create("figs_sensitivity", showWarnings = FALSE)
for (v in names(runs)) {
  fm <- runs[[v]]$flux_monthly |> filter(group %in% c("Brasil", "Caatinga", "Cerrado")) |> mutate(date = as.Date(sprintf("%d-%02d-15", year, month)))
  long <- bind_rows(scale_series(fm, 1, "amplitude") |> transmute(group, date, month, value = est_k, serie = "Our estimate (x1)"),
                    scale_series(fm, 1.5, "amplitude") |> transmute(group, date, month, value = est_k, serie = "Our estimate (seasonal amplitude x1.5)"),
                    fm |> transmute(group, date, month, value = ref_flux, serie = "MIP net flux")) |>
    mutate(group = factor(grp_en[group], levels = c("Brazil", "Caatinga", "Cerrado")), serie = factor(serie, levels = c("MIP net flux", "Our estimate (x1)", "Our estimate (seasonal amplitude x1.5)")))
  cols <- c("MIP net flux" = "#eb6834", "Our estimate (x1)" = "#2a78d6", "Our estimate (seasonal amplitude x1.5)" = "#0B3D91")
  th <- theme_bw(base_size = 10) + theme(legend.position = "bottom", legend.title = element_blank(), strip.background = element_rect(fill = "grey92"))
  p1 <- ggplot(long, aes(date, value, colour = serie, linetype = serie)) + geom_hline(yintercept = 0, colour = "grey70") + geom_line(linewidth = 0.5) + facet_wrap(~group, ncol = 1) +
    scale_colour_manual(values = cols) + scale_linetype_manual(values = c(1, 1, 2)) + labs(x = NULL, y = expression("Net flux (g C m"^-2*" d"^-1*")"), title = "Monthly series") + th
  p2 <- long |> group_by(group, month, serie) |> summarise(value = mean(value), .groups = "drop") |> ggplot(aes(month, value, colour = serie, linetype = serie)) +
    geom_hline(yintercept = 0, colour = "grey70") + geom_line(linewidth = 0.7) + geom_point(size = 1.2) + facet_wrap(~group, ncol = 1) + scale_x_continuous(breaks = 1:12) +
    scale_colour_manual(values = cols) + scale_linetype_manual(values = c(1, 1, 2)) + labs(x = "Month", y = NULL, title = "Mean seasonal cycle (2015–2023)") + th
  out <- patchwork::wrap_plots(p1, p2, ncol = 2, widths = c(1.6, 1), guides = 'collect') & theme(legend.position = 'bottom')
  f <- paste0("figs_sensitivity/sens_seasonal_amplitude_", ifelse(grepl("^Flag 1", v), "flag1", "weight05"), ".png"); ggsave(f, out, width = 11, height = 8, dpi = 250, bg = "white"); cat("salvo", f, "\n")
}
cat("FIM\n")
