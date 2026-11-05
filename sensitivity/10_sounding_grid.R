# Mapa suplementar: numero de sondagens usadas (flag 1) por celula de 1 grau, no periodo todo e por epoca do ano
suppressMessages({library(dplyr); library(ggplot2); library(sf)}); setwd("D:/R/xco2_flux_br")
source("r/mip_groups.R")
biomas <- geobr::read_biomes(year = 2019) |> filter(name_biome != "Sistema Costeiro")
ens <- add_assimilate_flag(readRDS("data/xco2_pre_processed/ensemble/ensemble__IS.rds"))
ens <- ens |> mutate(year = as.integer(format(datetime, "%Y")), month = as.integer(format(datetime, "%m"))) |> filter(year %in% 2015:2023, assimilate_flag == 1)
lv <- c("Dec-Feb", "Mar-May", "Jun-Aug", "Sep-Nov")
ens$season <- lv[c(1,1,2,2,2,3,3,3,4,4,4,1)[ens$month]]
ens$clon <- floor(ens$lon) + 0.5; ens$clat <- floor(ens$lat) + 0.5   # centros .5, como nas celulas do fluxo
cnt <- bind_rows(ens |> count(clon, clat, panel = "All year"), ens |> count(clon, clat, panel = season))
cnt$panel <- factor(cnt$panel, levels = c("All year", lv))
# so celulas dentro dos biomas
pts <- st_as_sf(distinct(cnt, clon, clat), coords = c("clon", "clat"), crs = 4326, remove = FALSE)
inside <- lengths(st_intersects(pts, st_union(st_make_valid(st_transform(biomas, 4326))))) > 0
cnt <- cnt |> semi_join(st_drop_geometry(pts[inside, ]), by = c("clon", "clat"))
s <- cnt |> group_by(panel) |> summarise(cells = n(), median = median(n), mean = round(mean(n), 1), p90 = quantile(n, 0.9), max = max(n)); print(as.data.frame(s))
cat("celulas de 1 grau no Brasil:", sum(inside) , "(com alguma sondagem flag 1 no periodo)\n")
write.csv(s, "output/sounding_grid_summary.csv", row.names = FALSE)
p <- ggplot() + geom_sf(data = biomas, fill = "grey95", color = "grey55", linewidth = 0.2) +
  geom_tile(data = cnt, aes(clon, clat, fill = n), width = 1, height = 1) +
  geom_sf(data = biomas, fill = NA, color = "grey35", linewidth = 0.2) +
  scale_fill_viridis_c(option = "viridis", trans = "log10", breaks = c(1, 3, 10, 30, 100, 300), name = "Soundings per\n1° cell") +
  facet_wrap(~panel, ncol = 3) + scale_x_continuous(breaks = seq(-70, -40, 10)) +
  coord_sf(xlim = c(-75, -33), ylim = c(-34, 6), expand = FALSE) + labs(x = NULL, y = NULL) + theme_bw(base_size = 10) +
  theme(legend.position = "bottom", legend.key.width = unit(1.6, "cm"), strip.background = element_rect(fill = "grey92"), panel.grid.major = element_line(linetype = 3, color = "grey70"))
ggsave("figs_manuscript/supp_sounding_grid.png", p, width = 11, height = 8, dpi = 300, bg = "white")
