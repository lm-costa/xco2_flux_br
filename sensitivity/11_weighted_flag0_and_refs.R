# Sondagens flag 0 com peso 0,5 (flags 1 e 2 com peso 1), sugestao de D. Baker, e variantes de referencia:
# LNLGOGIS (usa tambem o oceano) e so tres grupos (CAMS, TM5-4DVAR, NISMON-CO2), com fundo de 12 grupos ou dos mesmos tres.
source("D:/R/xco2_flux_br/sensitivity/variant_lib.R")
best3 <- c("CAMS", "TM5-4DVAR", "NISMON-CO2")
all_groups <- unique(sub("__.*$", "", list.files("data/Fluxes_MIP_completo", pattern = "__LNLGIS[.]rds$")))
all_groups <- setdiff(all_groups, c("EnsMean", "EnsStd"))
others <- setdiff(all_groups, best3)

# ---- referencias alternativas (gravadas fora das pastas do caso base) ----
read_ref <- function(dir_mean, dir_std, exp) {
  list(flux = readr::read_rds(file.path(dir_mean, paste0("EnsMean__", exp, ".rds"))),
       std = readr::read_rds(file.path(dir_std, paste0("EnsStd__", exp, ".rds"))) |> dplyr::transmute(lon = round(lon, 4), lat = round(lat, 4), year, month, net_flux_sd = net_flux)) }
flux_ensemble(experiment = "LNLGOGIS", exclude = low_order_groups, out_mean = "data/sens_ogis/Fluxes_MIP", out_std = "data/sens_ogis/Fluxes_MIP_std")
flux_ensemble(experiment = "LNLGIS", exclude = others, out_mean = "data/sens_best3/Fluxes_MIP", out_std = "data/sens_best3/Fluxes_MIP_std")
ref12   <- list(flux = df_flux, std = df_std)
ref_ogis <- read_ref("data/sens_ogis/Fluxes_MIP", "data/sens_ogis/Fluxes_MIP_std", "LNLGOGIS")
ref_b3  <- read_ref("data/sens_best3/Fluxes_MIP", "data/sens_best3/Fluxes_MIP_std", "LNLGIS")

# ---- fundo (IS) de 12 grupos (caso base) e dos tres grupos ----
prep <- function(path) { e <- add_assimilate_flag(readRDS(path)); e |> mutate(delta = xco2 - xco2_ens_mean, sigma = sqrt(xco2_ens_se^2 + uncertanty^2 + model_error^2)) }
ens12 <- prep("data/xco2_pre_processed/ensemble/ensemble__IS.rds")
mip_ensemble(in_dir = "data/xco2_pre_processed", experiments = "IS", out_dir = "data/sens_best3/ensemble", exclude = others)
ens3 <- prep("data/sens_best3/ensemble/ensemble__IS.rds")
cat("sondagens: 12 grupos", nrow(ens12), "| 3 grupos", nrow(ens3), "\n")
wf <- function(e, w0) { e$w <- ifelse(e$assimilate_flag == 0, w0, 1); e }

# ---- metricas: anual, mensal e ciclo sazonal (climatologia mensal) ----
summ2 <- function(res, label) {
  s <- summ(res, label); fm <- res$flux_monthly
  seas <- fm |> group_by(group, month) |> summarise(est = mean(est_flux), ref = mean(ref_flux), .groups = "drop") |> group_by(group) |>
    summarise(r_seas = cor(est, ref), amp_ratio = (max(est) - min(est)) / (max(ref) - min(ref)), .groups = "drop")
  cov <- res$balance_total |> select(any_of(c("group", "coverage")))
  s |> left_join(seas, by = "group") |> left_join(cov, by = "group")
}
V <- list(
  list("A flag 1 (base)",                       ens12 |> filter(assimilate_flag == 1), ref12, NULL),
  list("B flag 0 weight 0.5",                   wf(ens12, 0.5), ref12, "w"),
  list("C flag 0 weight 0.25",                  wf(ens12, 0.25), ref12, "w"),
  list("D all soundings (equal weights)",       wf(ens12, 1), ref12, "w"),
  list("E flag 0 weight 0.5, LNLGOGIS",         wf(ens12, 0.5), ref_ogis, "w"),
  list("F flag 1, LNLGOGIS",                    ens12 |> filter(assimilate_flag == 1), ref_ogis, NULL),
  list("G flag 0 weight 0.5, 3-group ref",      wf(ens12, 0.5), ref_b3, "w"),
  list("H flag 0 weight 0.5, 3-group ref + IS", wf(ens3, 0.5), ref_b3, "w"),
  list("I flag 1, 3-group ref",                 ens12 |> filter(assimilate_flag == 1), ref_b3, NULL),
  list("J flag 1, 3-group ref + IS",            ens3 |> filter(assimilate_flag == 1), ref_b3, NULL)
)
out <- list()
for (v in V) { t0 <- Sys.time(); r <- tryCatch(run_variant(v[[2]], ref_flux = v[[3]]$flux, flux_df_std = v[[3]]$std, weight = v[[4]]), error = function(e) { cat("FALHOU", v[[1]], conditionMessage(e), "\n"); NULL })
  if (!is.null(r)) { out[[v[[1]]]] <- summ2(r, v[[1]]); saveRDS(bind_rows(out), "C:/Users/luism/AppData/Local/Temp/sens11.rds"); cat(v[[1]], "ok", format(round(difftime(Sys.time(), t0, units = "mins"), 1)), "min\n") } }
S <- bind_rows(out); write.csv(S, "output/sens_weight_flag0_and_refs.csv", row.names = FALSE)
key <- S |> filter(group %in% c("Brasil", "Caatinga", "Cerrado", "Amazônia")) |> select(variant, group, r_ann, diff_ann, r_mon, r_seas, amp_ratio, coverage, n_cellmonths)
print(as.data.frame(key |> arrange(group, variant)))
cat("FIM\n")
