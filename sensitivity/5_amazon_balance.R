suppressMessages({library(dplyr); library(ggplot2)}); setwd("D:/R/xco2_flux_br")
B <- readRDS("output/metrics_temporal.rds")$balance_year
mk <- function(g, ttl, file) {
  b <- B |> filter(group == g); ct <- cor.test(b$est_TgC, b$ref_TgC)
  rl <- sprintf("r = %.2f (p %s)  |  mean difference = %+.0f Tg C/yr", ct$estimate, ifelse(ct$p.value < 0.001, "< 0.001", sprintf("= %.3f", ct$p.value)), mean(b$est_TgC - b$ref_TgC))
  d <- bind_rows(data.frame(year = b$year, serie = "Our estimate", v = b$est_TgC, s = b$est_sigma_indep_TgC), data.frame(year = b$year, serie = "MIP Net Flux", v = b$ref_TgC, s = b$ref_sigma_indep_TgC)) |> mutate(serie = factor(serie, levels = c("Our estimate", "MIP Net Flux")))
  p <- ggplot(d, aes(factor(year), v, fill = serie)) + geom_col(position = position_dodge(0.8), width = 0.75) +
    geom_errorbar(aes(ymin = v - s, ymax = v + s), position = position_dodge(0.8), width = 0.25, linewidth = 0.5) + geom_hline(yintercept = 0, colour = "grey40") +
    scale_fill_manual(values = c("Our estimate" = "#2a78d6", "MIP Net Flux" = "#eb6834"), name = NULL) + labs(x = NULL, y = "Annual balance (Tg C)", title = ttl, subtitle = rl) +
    theme_minimal(base_size = 18) + theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(), plot.title = element_text(face = "bold", size = 22), plot.subtitle = element_text(size = 17, colour = "grey20"), legend.position = "top", legend.justification = "left")
  ggsave(file, p, width = 10, height = 5.6, dpi = 300, bg = "white"); cat(g, rl, "\n") }
mk("Amazônia", "Amazon", "figs/flux_balance_year_amazon.png"); mk("Brasil", "Brazil", "figs/flux_balance_year_brazil.png")
