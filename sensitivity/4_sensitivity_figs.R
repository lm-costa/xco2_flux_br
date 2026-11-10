suppressMessages({library(dplyr); library(tidyr); library(ggplot2); library(patchwork)})
setwd("D:/R/xco2_flux_br"); out <- "figs_sensitivity"
en <- c("Brasil" = "Brazil", "Amazônia" = "Amazon", "Caatinga" = "Caatinga", "Cerrado" = "Cerrado", "Mata Atlântica" = "Atlantic Forest", "Pampa" = "Pampa", "Pantanal" = "Pantanal")
th <- theme_minimal(base_size = 11) + theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold", size = 11), legend.position = "bottom")
cv <- c("Flag 1 (base case)" = "#2a78d6", "All soundings (flags 0, 1, 2)" = "#4D4D4D", "Flag 0 (not assimilated)" = "#eb6834")

# ---- 1. assimilate_flag
S <- read.csv("output/sens_assimilate_flag.csv", check.names = FALSE) |>
  mutate(variant = factor(recode(variant, "flag 1" = "Flag 1 (base case)", "todas" = "All soundings (flags 0, 1, 2)", "flag 0" = "Flag 0 (not assimilated)"), levels = names(cv)),
         group = factor(en[group], levels = unname(en)))
source("D:/R/xco2_flux_br/r/mip_groups.R"); ens <- add_assimilate_flag(readRDS("data/xco2_pre_processed/ensemble/ensemble__IS.rds")) |> mutate(delta = xco2 - xco2_ens_mean, year = as.integer(format(datetime, "%Y"))) |> filter(year %in% 2015:2023)
d <- ens |> mutate(flag = factor(assimilate_flag, levels = 0:2, labels = c("0", "1", "2"))) |> group_by(flag) |> summarise(n = n(), m = mean(delta), se = sd(delta) / sqrt(n()), .groups = "drop")
d$lab <- paste0(d$flag, "
(n = ", format(d$n, big.mark = ","), ")")
pa <- ggplot(d, aes(lab, m, fill = flag)) + geom_col(width = 0.6) + geom_errorbar(aes(ymin = m - 1.96 * se, ymax = m + 1.96 * se), width = 0.15) +
  geom_hline(yintercept = 0, colour = "grey40") +
  scale_fill_manual(values = c("0" = "#eb6834", "1" = "#2a78d6", "2" = "#2a78d6"), guide = "none") +
  labs(x = "Assimilation flag", y = expression("Mean " * Delta * "Xco"[2] * " (ppm)"), title = "a  Offset of the soundings") + th
bar <- function(y, lab, ttl, ref0 = FALSE) { p <- ggplot(S, aes(group, .data[[y]], fill = variant)) + geom_col(position = position_dodge(0.8), width = 0.75) + scale_fill_manual(values = cv, name = NULL) +
  labs(x = NULL, y = lab, title = ttl) + th + theme(axis.text.x = element_text(angle = 35, hjust = 1)); if (ref0) p <- p + geom_hline(yintercept = 0, colour = "grey40"); p }
pb <- bar("r_ann", "Pearson r (annual balance, 9 years)", "b  Agreement of the annual balance with the MIP", TRUE)
pc <- bar("diff_ann", expression("Mean difference, estimate " - " MIP (Tg C " * yr^{-1} * ")"), "c  Mean difference with the MIP", TRUE)
pd <- bar("r_mon", "Pearson r (monthly means, 107 months)", "d  Agreement of the monthly means with the MIP", TRUE)
p1 <- (pa | pb) / (pc | pd) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
ggsave(file.path(out, "sens_assimilate_flag.png"), p1, width = 12, height = 9, dpi = 300, bg = "white")

# ---- 2. IS de cada modelo como fundo
B <- read.csv("output/sens_background_by_model.csv") |> mutate(background = factor(background, levels = c("ensemble mean", "own IS"), labels = c("Ensemble mean of the IS (base case)", "IS of the same group")))
ord <- B |> filter(background == levels(background)[1]) |> arrange(r_pooled) |> pull(model); B$model <- factor(B$model, levels = ord)
cb <- c("Ensemble mean of the IS (base case)" = "#2a78d6", "IS of the same group" = "#eb6834")
dum <- function(y, lab, ttl, ref0 = FALSE) { w <- B |> select(model, background, v = all_of(y)) |> pivot_wider(names_from = background, values_from = v)
  p <- ggplot(B, aes(.data[[y]], model)) + geom_segment(data = w, aes(x = .data[[names(w)[2]]], xend = .data[[names(w)[3]]], y = model, yend = model), colour = "grey70", linewidth = 0.6, inherit.aes = FALSE) +
    geom_point(aes(colour = background), size = 2.6) + scale_colour_manual(values = cb, name = NULL) + labs(x = lab, y = NULL, title = ttl) + th
  if (ref0) p <- p + geom_vline(xintercept = 0, colour = "grey40"); p }
q1 <- dum("r_pooled", "Pearson r (54 biome-years)", "a  Annual balances by biome", TRUE)
q2 <- dum("rmse_pooled", expression("RMSE (Tg C " * yr^{-1} * ")"), "b  RMSE of the annual balances")
q3 <- dum("r_month_brazil", "Pearson r (107 months)", "c  Monthly means of Brazil", TRUE)
p2 <- (q1 | q2 | q3) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
ggsave(file.path(out, "sens_background_by_model.png"), p2, width = 13, height = 6.5, dpi = 300, bg = "white"); cat("ok\n")
