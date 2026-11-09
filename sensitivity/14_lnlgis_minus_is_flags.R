# Hipotese: o que o metodo delta mede e o fluxo (LNLGIS - IS), nao o LNLGIS.
# Para tres conjuntos de modelos (todos, 12 do caso base, 3 melhores: CAMS, TM5-4DVAR, NISMON-CO2; o mesmo conjunto no fundo IS e na referencia):
#   A) estimativa x (LNLGIS - IS)            [referencia = media entre grupos de (LNLGIS_g - IS_g) por celula x mes]
#   B) (estimativa + IS) x LNLGIS            [soma do fluxo IS medio dos mesmos grupos a estimativa]
#   C) estimativa x LNLGIS                   [como no manuscrito, so para comparacao]
# Sondagens: flags 0 (peso 0,5), 1 e 2 (peso 1). Saidas: output/sens_lnlgis_minus_is_w05.csv e figs_lnlgis_minus_is_w05/<cenario>/<A|B|C>/ (balanco anual, serie mensal, perfil latitudinal).
source("D:/R/xco2_flux_br/sensitivity/variant_lib.R"); suppressMessages({library(ggplot2); library(tidyr)})
south_file <- list.files("data-raw/South_America/", pattern = "shp", full.names = TRUE); south_america <- sf::read_sf(south_file[1])
best3 <- c("CAMS", "TM5-4DVAR", "NISMON-CO2")
all_groups <- setdiff(unique(sub("__.*$", "", list.files("data/Fluxes_MIP_completo", pattern = "__LNLGIS[.]rds$"))), c("EnsMean", "EnsStd"))
sets <- list(all = all_groups, g12 = setdiff(all_groups, low_order_groups), g3 = best3)
cat("grupos:", sapply(sets, length), "\n")

# ---- fluxos por grupo: LNLGIS, IS e a diferenca ----
rd <- function(g, e) { d <- readRDS(file.path("data/Fluxes_MIP_completo", paste0(g, "__", e, ".rds"))); d$net <- d$land_flux + d$ocean_flux
  d |> transmute(lon = round(lon, 4), lat = round(lat, 4), year, month, net) }
pergroup <- lapply(setNames(all_groups, all_groups), function(g) { l <- rd(g, "LNLGIS"); i <- rd(g, "IS")
  inner_join(l, i, by = c("lon", "lat", "year", "month"), suffix = c("_L", "_I")) |> mutate(diff = net_L - net_I) })
cat("celulas x mes por grupo:", paste(sapply(pergroup, nrow), collapse = " "), "\n")
mk_ref <- function(groups, what) { x <- bind_rows(pergroup[groups], .id = "g")
  x |> group_by(lon, lat, year, month) |> summarise(net_flux = mean(.data[[what]], na.rm = TRUE), net_flux_sd = sd(.data[[what]], na.rm = TRUE), .groups = "drop") }

# ---- fundo IS (sondagens) por conjunto ----
prep <- function(path) { e <- add_assimilate_flag(readRDS(path)); e |> mutate(delta = xco2 - xco2_ens_mean, sigma = sqrt(xco2_ens_se^2 + uncertanty^2 + model_error^2)) |> mutate(w = ifelse(assimilate_flag == 0, 0.5, 1)) }
mip_ensemble(in_dir = "data/xco2_pre_processed", experiments = "IS", out_dir = "data/sens_all/ensemble", exclude = character(0))
if (!file.exists("data/sens_best3/ensemble/ensemble__IS.rds")) mip_ensemble(in_dir = "data/xco2_pre_processed", experiments = "IS", out_dir = "data/sens_best3/ensemble", exclude = setdiff(all_groups, best3))
ens <- list(all = prep("data/sens_all/ensemble/ensemble__IS.rds"), g12 = prep("data/xco2_pre_processed/ensemble/ensemble__IS.rds"), g3 = prep("data/sens_best3/ensemble/ensemble__IS.rds"))
cat("sondagens flag 1:", sapply(ens, nrow), "\n")

lab_set <- c(all = "all groups", g12 = "12 groups", g3 = "3 groups (CAMS, TM5-4DVAR, NISMON-CO2)")
out_met <- list(); dir.create("figs_lnlgis_minus_is_w05", showWarnings = FALSE)
for (sn in names(sets)) {
  gr <- sets[[sn]]; L <- mk_ref(gr, "net_L"); D <- mk_ref(gr, "diff"); I <- mk_ref(gr, "net_I") |> transmute(lon, lat, year, month, add_net = net_flux)
  std_of <- function(r) r |> transmute(lon, lat, year, month, net_flux_sd)
  cases <- list(
    A = list(ref = D |> select(lon, lat, year, month, net_flux), std = std_of(D), add = NULL, rl = "LNLGIS - IS", el = "Our estimate"),
    B = list(ref = L |> select(lon, lat, year, month, net_flux), std = std_of(L), add = I,    rl = "LNLGIS",       el = "Our estimate + IS"),
    C = list(ref = L |> select(lon, lat, year, month, net_flux), std = std_of(L), add = NULL, rl = "LNLGIS",       el = "Our estimate"))
  for (cn in names(cases)) { cs <- cases[[cn]]; t0 <- Sys.time()
    options(flux.ref_label = cs$rl, flux.est_label = cs$el)
    r <- tryCatch(run_variant(ens[[sn]], ref_flux = cs$ref, flux_df_std = cs$std, add_flux = cs$add, weight = "w", plot = (cn != "C")), error = function(e) { cat("FALHOU", sn, cn, conditionMessage(e), "\n"); NULL })
    if (is.null(r)) next
    s <- summ(r, paste(sn, cn)); s$set <- sn; s$case <- cn
    seas <- r$flux_monthly |> group_by(group, month) |> summarise(est = mean(est_flux), ref = mean(ref_flux), .groups = "drop") |> group_by(group) |>
      summarise(r_seas = cor(est, ref), amp_ratio = (max(est) - min(est)) / (max(ref) - min(ref)), .groups = "drop")
    out_met[[paste(sn, cn)]] <- left_join(s, seas, by = "group")
    write.csv(bind_rows(out_met), "output/sens_lnlgis_minus_is_w05.csv", row.names = FALSE)
    dir <- file.path("figs_lnlgis_minus_is_w05", sn, cn); dir.create(dir, recursive = TRUE, showWarnings = FALSE)
    if (cn != "C") {
      save_flux_plots(r, dir = dir)
      mp <- map_flux_annual(r$dc, biomes = biomas, south_america = south_america, map_theme = map_theme, est_sigma = "sigma_f_cell", ref_sigma = "net_flux_sd", years = 2015:2023, min_months = 3, min_years = 3, plot = FALSE)
      lat <- plot_lat_profile(mp$annual, bin = 2, min_cells = 5, min_months = 3, flip = TRUE)
      ggsave(file.path(dir, "flux_latitudinal_profile.png"), lat$plot, width = 12, height = 6, dpi = 300, bg = "white")
      saveRDS(list(balance_year = r$balance_year, balance_total = r$balance_total, flux_monthly = r$flux_monthly, metrics = r$metrics, lat = lat$data), file.path(dir, "res.rds"))
    }
    cat(sn, cn, "ok", format(round(difftime(Sys.time(), t0, units = "mins"), 1)), "min\n") }
}
S <- bind_rows(out_met); write.csv(S, "output/sens_lnlgis_minus_is_w05.csv", row.names = FALSE)
print(as.data.frame(S |> filter(group %in% c("Brasil", "Caatinga", "Cerrado", "Amazônia")) |> select(set, case, group, r_ann, diff_ann, r_mon, r_seas, amp_ratio, n_cellmonths) |> arrange(group, set, case)), digits = 2)
cat("FIM\n")
