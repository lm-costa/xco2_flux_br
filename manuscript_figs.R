# Figuras compostas do artigo e tabelas de resultados que dependem do caso base (flag 1, 12 grupos do MIP).
# Rodar depois do main.R (usa output/metrics_spatial.rds, data/comparison_new.rds, data/fire, data/prodes, data-raw/nasa_power).
suppressMessages({library(dplyr); library(tidyr); library(ggplot2); library(png); library(grid)}); options(width = 200)
for (f in list.files("r", full.names = TRUE)) if (!grepl("prodes_aggregate|aq1km_download|setup_pack", f)) try(source(f), silent = TRUE)
biomas <- geobr::read_biomes(year = 2019) |> filter(name_biome != "Sistema Costeiro")
south_america <- sf::read_sf(list.files("data-raw/South_America/", pattern = "shp", full.names = TRUE)[1])
out <- "figs_manuscript"; dir.create(out, showWarnings = FALSE)

rl <- "MIP LNLGIS - IS"; options(flux.ref_label = rl)   # rotulo da referencia (igual ao main.R)
# ---- Figs. 7 e 8: mapas anuais (estimado x MIP) e vies/RMSE, compostos a partir de figs/ ----
fig7 <- function(file) {
  a <- readPNG("figs/map_flux_estimated.png"); b <- readPNG("figs/map_flux_reference.png")
  ragg::agg_png(file, width = 17.6, height = 9.8, units = "in", res = 200); grid.newpage(); hh <- 0.08
  for (k in 1:2) {
    x0 <- c(0.01, 0.51)[k]; col <- c("#2a78d6", "#eb6834")[k]; lab <- c("Our estimate", getOption("flux.ref_label", "MIP net flux"))[k]
    grid.rect(x = x0 + 0.24, y = 1 - hh / 2 - 0.005, width = 0.46, height = hh * 0.8, gp = gpar(fill = col, col = NA), just = "center")
    grid.text(lab, x = x0 + 0.24, y = 1 - hh / 2 - 0.005, gp = gpar(col = "white", fontsize = 28, fontface = "bold", fontfamily = "Arial"))
    grid.raster(list(a, b)[[k]], x = x0 + 0.24, y = (1 - hh) / 2, width = unit(0.48 * 17.6, "in"), height = unit((1 - hh) * 9.8, "in"), interpolate = TRUE)
  }
  invisible(dev.off())
}
fig8 <- function(file) {
  a <- readPNG("figs/map_bias_mean.png"); b <- readPNG("figs/map_rmse.png")
  ragg::agg_png(file, width = 17.6, height = 9.4, units = "in", res = 200); grid.newpage()
  grid.raster(a, x = 0.25, width = unit(0.5 * 17.6, "in"), height = unit(9.4, "in"), interpolate = TRUE)
  grid.raster(b, x = 0.75, width = unit(0.5 * 17.6, "in"), height = unit(9.4, "in"), interpolate = TRUE)
  invisible(dev.off())
}
fig7(file.path(out, "fig7_annual_maps.png")); fig8(file.path(out, "fig8_bias_rmse.png"))

# ---- Fig. 11: fogo e desmatamento x fluxos ----
sp <- readRDS("output/metrics_spatial.rds"); fire <- readRDS("data/fire/aq1km_cell_month.rds"); prodes <- readRDS("data/prodes/prodes_cell_year.rds")
fire_a <- aq1km_aggregate("data-raw/aq1km", years = 2015:2023, biomes = biomas, out_dir = "data/fire")
no_serie <- c("Caatinga", "Mata Atlântica", "Pampa", "Pantanal")
cov <- prodes$total |> filter(n_poly > 0, !(biome %in% no_serie & year == 2015)) |> select(biome, year)
set.seed(1)
cf <- compare_disturbance(sp$annual, fire_a$annual, value = "burned_km2", label = "Burned area", area_land = fire_a$land, boot = 200)
cd <- compare_disturbance(sp$annual, prodes$cell, value = "def_km2", label = "Deforestation", coverage = cov, area_land = fire_a$land, boot = 200)
saveRDS(list(fire = cf, def = cd), "output/compare_disturbance_both.rds")
pl <- bind_rows(cf$pooled |> mutate(driver = "Burned area"), cd$pooled |> mutate(driver = "Deforestation")) |>
  mutate(var = factor(recode(var, est = "Our estimate", ref = rl, bias = paste0("Difference (estimate - ", rl, ")")), levels = c("Our estimate", rl, paste0("Difference (estimate - ", rl, ")"))),
         group = factor(recode(group, "Brasil" = "Brazil", "Amazônia" = "Amazon", "Mata Atlântica" = "Atlantic Forest"), levels = rev(c("Brazil", "Amazon", "Cerrado", "Caatinga", "Atlantic Forest", "Pampa", "Pantanal"))),
         sig = ifelse(rho_lo > 0 | rho_hi < 0, "*", ""), lab = paste0(formatC(rho, format = "f", digits = 2), sig))
p11 <- ggplot(pl, aes(var, group, fill = rho)) + geom_tile(colour = "white", linewidth = 0.6) + geom_text(aes(label = lab), size = 3.6) + facet_wrap(~driver, nrow = 1) +
  scale_fill_gradient2(low = "#2a78d6", mid = "grey95", high = "#eb6834", midpoint = 0, limits = c(-0.6, 0.6), oob = scales::squish, name = expression("Spearman " * rho)) +
  scale_x_discrete(labels = function(x) sub(" \\(", "\n(", sub("Our ", "Our\n", x))) + labs(x = NULL, y = NULL) + theme_minimal(base_size = 11) +
  theme(panel.grid = element_blank(), strip.text = element_text(face = "bold", hjust = 0), axis.text.x = element_text(size = 8.5), legend.position = "right")
ggsave(file.path(out, "fig11_disturbance_association.png"), p11, width = 9, height = 4.2, dpi = 300, bg = "white")

# ---- clima (anomalia: mediana de 2015-2023): resultados e Fig. 12 (temperatura) ----
df_comp <- readRDS("data/comparison_new.rds") |> filter(fco2_mean > -15)
ma <- list(south_america = south_america, map_theme = map_theme)
cl <- compare_climate(df_comp, biomes = biomas, time_scale = "annual", data_dir = "data-raw/nasa_power", download = FALSE, anom_years = 2015:2023, map_args = ma)
saveRDS(cl[c("summary", "pooled", "cell_cor", "data")], "output/compare_climate_annual.rds"); save_climate_plots(cl, "figs_climate/")
ct <- compare_climate(df_comp, biomes = biomas, time_scale = "annual", vars = "temp", data_dir = "data-raw/nasa_power", download = FALSE, anom_years = 2015:2023, map_args = ma)
saveRDS(ct[c("summary", "pooled", "cell_cor", "data")], "output/compare_climate_temp_annual.rds")
rec <- c("Amazônia" = "Amazon", "Mata Atlântica" = "Atlantic Forest", "Brasil" = "Brazil")
pt <- ct$plots$temp; fv <- names(pt$facet$params$facets)[1]
fix <- function(d) { if (is.data.frame(d) && fv %in% names(d)) { lv <- levels(factor(d[[fv]])); lv2 <- ifelse(lv %in% names(rec), rec[lv], lv); d[[fv]] <- factor(ifelse(as.character(d[[fv]]) %in% names(rec), rec[as.character(d[[fv]])], as.character(d[[fv]])), levels = unique(lv2)) }; d }
pt$data <- fix(pt$data); for (i in seq_along(pt$layers)) if (is.data.frame(pt$layers[[i]]$data)) pt$layers[[i]]$data <- fix(pt$layers[[i]]$data)
ggsave(file.path(out, "fig12a_temperature_scatter.png"), pt, width = 11, height = 8, dpi = 250, bg = "white")
ggsave(file.path(out, "fig12b_temperature_map_r.png"), ct$maps$temp, width = 12, height = 6, dpi = 250, bg = "white")
a <- readPNG(file.path(out, "fig12a_temperature_scatter.png")); b <- readPNG(file.path(out, "fig12b_temperature_map_r.png"))
W <- 9; ha <- W * dim(a)[1] / dim(a)[2]; hb <- W * dim(b)[1] / dim(b)[2]; H <- ha + hb
ragg::agg_png(file.path(out, "fig12_temperature.png"), width = W, height = H, units = "in", res = 200)
grid.newpage(); grid.raster(a, x = 0.5, y = unit(H - ha / 2, "in"), width = unit(W, "in"), height = unit(ha, "in"), interpolate = TRUE)
grid.raster(b, x = 0.5, y = unit(hb / 2, "in"), width = unit(W, "in"), height = unit(hb, "in"), interpolate = TRUE)
grid.text("a", x = unit(0.2, "in"), y = unit(H - 0.25, "in"), gp = gpar(fontsize = 26, fontface = "bold", fontfamily = "Arial"), just = c("left", "center"))
grid.text("b", x = unit(0.2, "in"), y = unit(hb - 0.1, "in"), gp = gpar(fontsize = 26, fontface = "bold", fontfamily = "Arial"), just = c("left", "center"))
invisible(dev.off()); cat("FIM\n")
