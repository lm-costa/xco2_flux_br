# Resposta ao D. Baker: (i) apenas assimilate_flag == 1 (como nas inversoes do MIP) e
# (ii) referencia do MIP sem os quatro modelos de baixa ordem (CTE-FMI, CT, WOMBAT-GC, WOMBAT-TM5),
# e (iii) o mesmo corte aplicado tambem ao background do IS.
source("D:/R/xco2_flux_br/sensitivity/variant_lib.R")
drop4 <- c("CTE-FMI", "CT", "WOMBAT-GC", "WOMBAT-TM5")
models <- sub("__LNLGIS[.]rds$", "", list.files("data/Fluxes_MIP_completo", pattern = "__LNLGIS[.]rds$"))
models <- setdiff(models, c("EnsMean", "EnsStd")); keep <- setdiff(models, drop4)
cat("modelos:", length(models), " mantidos:", length(keep), "\n")

# ---- referencia: media e desvio entre modelos (net_flux = land + ocean)
fl <- function(m) { z <- readr::read_rds(file.path("data/Fluxes_MIP_completo", paste0(m, "__LNLGIS.rds")))
  if (!"net_flux" %in% names(z)) z$net_flux <- z$land_flux + z$ocean_flux
  z |> filter(year %in% 2015:2023) |> transmute(lon = round(lon, 4), lat = round(lat, 4), year, month, time, datetime, net_flux, model = m) }
FL <- bind_rows(lapply(models, fl))
mk_ref <- function(ms) { s <- FL |> filter(model %in% ms) |> group_by(lon, lat, year, month) |>
  summarise(time = first(time), datetime = first(datetime), net_flux_m = mean(net_flux), net_flux_sd = sd(net_flux), .groups = "drop")
  list(flux = s |> transmute(lon, lat, time, datetime, year, month, net_flux = net_flux_m, land_flux = net_flux_m, ocean_flux = 0, fossil_flux = 0, submission = "Ens", experiment = "LNLGIS"),
       std = s |> transmute(lon, lat, year, month, net_flux_sd)) }
ref16 <- mk_ref(models); ref12 <- mk_ref(keep)
ck <- df_flux |> mutate(lon = round(lon, 4), lat = round(lat, 4)) |> inner_join(ref16$flux, by = c("lon", "lat", "year", "month"), suffix = c("", ".n"))
cat("checagem media 16 modelos vs EnsMean: r =", cor(ck$net_flux, ck$net_flux.n), " dif media =", mean(ck$net_flux - ck$net_flux.n), " n =", nrow(ck), "\n")
ref_args <- function(r) list(ref_flux = r$flux, flux_df_std = r$std)

# ---- sondagens (com flag) e background alternativo
ens <- readRDS("C:/Users/luism/AppData/Local/Temp/ens_flag.rds")
key <- function(x) paste(x$time, round(x$lon, 4), round(x$lat, 4)); ens$k <- key(ens)
bgm <- bind_rows(lapply(keep, function(m) { x <- readRDS(file.path("data/xco2_pre_processed", paste0(m, "__IS.rds"))); x$k <- key(x); x[x$k %in% ens$k, c("k", "xco2_sim")] }))
bg12 <- bgm |> group_by(k) |> summarise(bg_mean = mean(xco2_sim), bg_se = sd(xco2_sim) / sqrt(n()), nb = n(), .groups = "drop")
ens12 <- ens |> inner_join(bg12, by = "k")
cat("sondagens:", nrow(ens), " com background 12 modelos:", nrow(ens12), "\n")
mk_delta <- function(d, bg = FALSE) if (bg) d |> mutate(delta = xco2 - bg_mean, sigma = sqrt(bg_se^2 + uncertanty^2 + model_error^2)) else d |> mutate(delta = xco2 - xco2_ens_mean, sigma = sqrt(xco2_ens_se^2 + uncertanty^2 + model_error^2))

sc <- list(
  list("todas | ref16",              mk_delta(ens),                                        ref16),
  list("flag 1 | ref16",             mk_delta(ens |> filter(assimilate_flag == 1)),         ref16),
  list("todas | ref12",              mk_delta(ens),                                        ref12),
  list("flag 1 | ref12",             mk_delta(ens |> filter(assimilate_flag == 1)),         ref12),
  list("flag 1-2 | ref12",           mk_delta(ens |> filter(assimilate_flag %in% 1:2)),     ref12),
  list("todas | ref12 + bg12",       mk_delta(ens12, TRUE),                                ref12),
  list("flag 1 | ref12 + bg12",      mk_delta(ens12 |> filter(assimilate_flag == 1), TRUE), ref12))
S <- list(); R <- list()
for (s in sc) { r <- run_variant(s[[2]], ref_flux = s[[3]]$flux, flux_df_std = s[[3]]$std); R[[s[[1]]]] <- r; S[[s[[1]]]] <- summ(r, s[[1]]); cat(s[[1]], "ok\n")
  saveRDS(list(S = bind_rows(S), R = R), "C:/Users/luism/AppData/Local/Temp/sens_flag1_ref12.rds") }
S <- bind_rows(S); print(as.data.frame(S |> arrange(group, variant)))
write.csv(S, "output/sens_flag1_ref12.csv", row.names = FALSE); cat("FIM\n")
