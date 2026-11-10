# Mapa suplementar: sondagens OCO-2 usadas (flag 1) e nao usadas (flags 0 e 2), por estacao do ano
suppressMessages({library(dplyr); library(ggplot2); library(sf)}); setwd("D:/R/xco2_flux_br")
source("r/mip_groups.R"); source("r/map_theme.R")
biomas <- geobr::read_biomes(year = 2019) |> filter(name_biome != "Sistema Costeiro")
ens <- add_assimilate_flag(readRDS("data/xco2_pre_processed/ensemble/ensemble__IS.rds"))
ens <- ens |> mutate(year = as.integer(format(datetime, "%Y")), month = as.integer(format(datetime, "%m"))) |> filter(year %in% 2015:2023)
lv <- c("Dec-Feb", "Mar-May", "Jun-Aug", "Sep-Nov")
ens$season <- factor(lv[c(1,1,2,2,2,3,3,3,4,4,4,1)[ens$month]], levels = lv)
ens$used <- factor(ifelse(ens$assimilate_flag == 1, "Used (flag 1)", "Not used (flags 0 and 2)"), levels = c("Not used (flags 0 and 2)", "Used (flag 1)"))
n <- ens |> count(season, used) |> tidyr::pivot_wider(names_from = used, values_from = n, values_fill = 0)
print(as.data.frame(n)); print(table(ens$used))
lab <- setNames(sprintf("%s  (n = %s used / %s not used)", n$season, format(n[["Used (flag 1)"]], big.mark = ","), format(n[["Not used (flags 0 and 2)"]], big.mark = ",")), n$season)
ens <- ens |> arrange(used)   # os usados por cima
p <- ggplot() +
  geom_sf(data = biomas, fill = "white", color = "grey55", linewidth = 0.2) +
  geom_point(data = ens, aes(lon, lat, color = used), size = 0.5, alpha = 0.8, stroke = 0) +
  scale_color_manual(values = c("Not used (flags 0 and 2)" = "#4D4D4D", "Used (flag 1)" = "#D55E00"), name = NULL) +
  facet_wrap(~season, labeller = labeller(season = lab)) +
  guides(color = guide_legend(override.aes = list(size = 2.5, alpha = 1))) +
  scale_x_continuous(breaks = seq(-70, -40, 10)) + coord_sf(xlim = c(-75, -33), ylim = c(-34, 6), expand = FALSE) +
  labs(x = NULL, y = NULL) + theme_bw(base_size = 10) +
  theme(legend.position = "bottom", strip.background = element_rect(fill = "grey92"), panel.grid.major = element_line(linetype = 3, color = "grey70"))
ggsave("figs_manuscript/supp_sounding_map.png", p, width = 9, height = 8.5, dpi = 300, bg = "white")
