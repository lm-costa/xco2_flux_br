# Figs. 4 (balanco anual) e 6 (perfil latitudinal) com assimilate_flag == 1 e MIP sem CTE-FMI, CT, WOMBAT-GC, WOMBAT-TM5
source("D:/R/xco2_flux_br/sensitivity/variant_lib.R")
south_america <- tryCatch(get("south_america"), error = function(e) NULL)
drop4 <- c("CTE-FMI", "CT", "WOMBAT-GC", "WOMBAT-TM5")
models <- setdiff(sub("__LNLGIS[.]rds$", "", list.files("data/Fluxes_MIP_completo", pattern = "__LNLGIS[.]rds$")), c("EnsMean", "EnsStd")); keep <- setdiff(models, drop4)
fl <- function(m) { z <- readr::read_rds(file.path("data/Fluxes_MIP_completo", paste0(m, "__LNLGIS.rds"))); if (!"net_flux" %in% names(z)) z$net_flux <- z$land_flux + z$ocean_flux
  z |> filter(year %in% 2015:2023) |> transmute(lon = round(lon, 4), lat = round(lat, 4), year, month, time, datetime, net_flux, model = m) }
FL <- bind_rows(lapply(keep, fl))
s <- FL |> group_by(lon, lat, year, month) |> summarise(time = first(time), datetime = first(datetime), net_flux_m = mean(net_flux), net_flux_sd = sd(net_flux), .groups = "drop")
ref <- s |> transmute(lon, lat, time, datetime, year, month, net_flux = net_flux_m, land_flux = net_flux_m, ocean_flux = 0, fossil_flux = 0, submission = "Ens", experiment = "LNLGIS")
std <- s |> transmute(lon, lat, year, month, net_flux_sd)

ens <- readRDS("C:/Users/luism/AppData/Local/Temp/ens_flag.rds") |> filter(assimilate_flag == 1) |>
  mutate(delta = xco2 - xco2_ens_mean, sigma = sqrt(xco2_ens_se^2 + uncertanty^2 + model_error^2))
ens$biome <- biome_of(ens); ens$flux_fraction <- 2 * ifelse(ens$biome %in% "Amazônia", 0.05, 0.18)
d <- fco2_from_delta(ens, delta = "delta", sigma_delta = "sigma", method = "massa", tau_days = 2, flux_fraction = ens$flux_fraction)
dc <- agg_xco2_flux(d, ref, vars = "fco2", method = "dois_estagios", sigma = "sigma_f", min_days = 1, join = "left")
dc <- dplyr::left_join(dplyr::mutate(dc |> filter(fco2_mean > -15), lon = round(lon, 4), lat = round(lat, 4)), std, by = c("lon", "lat", "year", "month"))
res <- compare_flux(dc, flux_all = ref, biomes = biomas, min_days = 1, years = 2015:2023, ref_factor = 1, ref_sigma = "net_flux_sd", sigma_bars = "indep")
dir.create("figs_flag1", showWarnings = FALSE)
n <- length(unique(res$flux_monthly$group)); rows <- ceiling(n / 2)
ggplot2::ggsave("figs_flag1/fig4_flux_balance_year_flag1_ref12.png", res$plots$balance_year, width = 11, height = 1.6 + 2.4 * rows, dpi = 300, bg = "white")
ggplot2::ggsave("figs_flag1/fig5_flux_monthly_flag1_ref12.png", res$plots$monthly, width = 11, height = 1.6 + 2.4 * rows, dpi = 300, bg = "white")
out <- map_flux_annual(dc, biomes = biomas, south_america = south_america, map_theme = map_theme, est_sigma = "sigma_f_cell", ref_sigma = "net_flux_sd", years = 2015:2023, min_months = 3, min_years = 3)
lat <- plot_lat_profile(out$annual, bin = 2, min_cells = 5, min_months = 3, flip = TRUE)
ggplot2::ggsave("figs_flag1/fig6_flux_latitudinal_profile_flag1_ref12.png", lat$plot, width = 12, height = 6, dpi = 300, bg = "white")
print(as.data.frame(res$balance_year |> group_by(group) |> summarise(r = cor(est_TgC, ref_TgC), diff = mean(est_TgC - ref_TgC))))
cat("FIM\n")
