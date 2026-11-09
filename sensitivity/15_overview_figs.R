suppressMessages({library(dplyr); library(ggplot2); library(tidyr)})
setwd("D:/R/xco2_flux_br")
sets <- c(all = "All groups", g12 = "12 groups", g3 = "3 groups")
cases <- expand.grid(set = names(sets), case = c("A", "B"), flag = c("flag1", "w05"), stringsAsFactors = FALSE)
get <- function(i) { r <- cases[i, ]; d <- file.path(if (r$flag == "w05") "figs_lnlgis_minus_is_w05" else "figs_lnlgis_minus_is", r$set, r$case); x <- readRDS(file.path(d, "res.rds"))
  attr(x, "meta") <- r; x }
L <- lapply(seq_len(nrow(cases)), get)
lab <- function(r) paste0(ifelse(r$case == "A", "A: estimate vs LNLGIS-IS", "B: estimate+IS vs LNLGIS"), "\n", ifelse(r$flag == "w05", "flags 0 (w=0.5) + 1 + 2", "flag 1 only"))
tag <- function(x, f) { m <- attr(x, "meta"); d <- f(x); d$set <- factor(sets[m$set], levels = sets); d$scn <- factor(lab(m), levels = unique(sapply(split(cases, seq_len(nrow(cases))), lab))); d }
cols <- c("Estimate" = "#2a78d6", "Reference" = "#eb6834")
th <- theme_bw(base_size = 10) + theme(legend.position = "bottom", legend.title = element_blank(), strip.text = element_text(size = 8, face = "bold"), panel.grid.minor = element_blank())
bind <- function(f) bind_rows(lapply(L, tag, f = f))
# 1 balanco anual (Brasil)
b <- bind(function(x) x$balance_year |> filter(group == "Brasil") |> select(year, Estimate = est_TgC, Reference = ref_TgC)) |> pivot_longer(c(Estimate, Reference), names_to = "serie", values_to = "TgC")
p1 <- ggplot(b, aes(factor(year), TgC, fill = serie)) + geom_col(position = "dodge", width = 0.75) + geom_hline(yintercept = 0, colour = "grey40") + facet_grid(set ~ scn) +
  scale_fill_manual(values = cols) + scale_x_discrete(breaks = c(2015, 2017, 2019, 2021, 2023)) + labs(x = NULL, y = "Brazil annual balance (Tg C)") + th
ggsave("figs_lnlgis_minus_is/overview_balance_year_brazil.png", p1, width = 14, height = 8, dpi = 200, bg = "white")
# 2 serie mensal (Brasil)
m <- bind(function(x) x$flux_monthly |> filter(group == "Brasil") |> transmute(date = as.Date(sprintf("%d-%02d-15", year, month)), Estimate = est_flux, Reference = ref_flux)) |> pivot_longer(c(Estimate, Reference), names_to = "serie", values_to = "flux")
p2 <- ggplot(m, aes(date, flux, colour = serie)) + geom_hline(yintercept = 0, colour = "grey60") + geom_line(linewidth = 0.4) + facet_grid(set ~ scn) + scale_colour_manual(values = cols) +
  labs(x = NULL, y = expression("Brazil mean flux (g C m"^-2*" d"^-1*")")) + th
ggsave("figs_lnlgis_minus_is/overview_monthly_brazil.png", p2, width = 14, height = 8, dpi = 200, bg = "white")
# 3 perfil latitudinal (media 2015-2023)
l <- bind(function(x) x$lat |> filter(!grepl("^Difference", series)) |> group_by(series, latb) |> summarise(flux = mean(flux), .groups = "drop") |> mutate(serie = ifelse(grepl("estimate", series, ignore.case = TRUE) & !grepl("^LNLGIS", series), "Estimate", "Reference")))
p3 <- ggplot(l, aes(latb, flux, colour = serie)) + geom_hline(yintercept = 0, colour = "grey60") + geom_line(linewidth = 0.7) + coord_flip() + facet_grid(set ~ scn) + scale_colour_manual(values = cols) +
  labs(x = "Latitude", y = expression("Annual flux, 2015-2023 mean (g C m"^-2*" yr"^-1*")")) + th
ggsave("figs_lnlgis_minus_is/overview_latitudinal.png", p3, width = 14, height = 8, dpi = 200, bg = "white")
print(unique(l$series))
