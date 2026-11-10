#' Ciclo sazonal do IS e do incremento (LNLGIS - IS) e a estimativa somada ao fluxo IS
#'
#' O IS-only captura o ciclo sazonal zonal aproximado dos tropicos, mas nao o detalhe espacial; a estimativa por delta e uma
#' correcao do IS baseada no satelite. Somando o fluxo IS medio (grupo a grupo e depois a media, mesmos 12 grupos) a
#' estimativa, recupera-se o fluxo total, que pode ser comparado com o LNLGIS. Usa as mesmas celulas x mes pareadas.
#'
#' @param cells `res$cells` de compare_flux(): lon, lat, year, month, biome, est (g C m-2 d-1)
#' @param inc   saida de mip_increment(): inc_mean (LNLGIS - IS), a_mean (LNLGIS), b_mean (IS)
#' @param out_dir pasta de saida das figuras
#' @return lista: monthly (grupo x ano x mes), seasonal (grupo x mes), metrics (r, RMSE, vies por grupo e escala)
is_addback <- function(cells, inc, out_dir = "figs_increment") {
  library(ggplot2); dir.create(out_dir, showWarnings = FALSE)
  cells$lon <- round(cells$lon, 4); cells$lat <- round(cells$lat, 4); inc$lon <- round(inc$lon, 4); inc$lat <- round(inc$lat, 4)
  d <- merge(cells[, c("lon", "lat", "year", "month", "biome", "est")], inc[, c("lon", "lat", "year", "month", "inc_mean", "a_mean", "b_mean")], by = c("lon", "lat", "year", "month"))
  d <- d[is.finite(d$est) & is.finite(d$inc_mean) & is.finite(d$a_mean) & is.finite(d$b_mean), ]
  d$est_is <- d$est + d$b_mean
  agg <- function(x) aggregate(cbind(est, inc = inc_mean, lnlgis = a_mean, is = b_mean, est_is) ~ biome + year + month, x, mean)
  mon <- agg(d); br <- aggregate(cbind(est, inc = inc_mean, lnlgis = a_mean, is = b_mean, est_is) ~ year + month, d, mean); br$biome <- "Brasil"
  mon <- rbind(mon, br[names(mon)]); names(mon)[1] <- "group"
  sea <- aggregate(cbind(est, inc, lnlgis, is, est_is) ~ group + month, mon, mean)
  ann <- aggregate(cbind(est, inc, lnlgis, is, est_is) ~ group + year, mon, mean)
  en <- c("Brasil" = "Brazil", "Amazônia" = "Amazon", "Caatinga" = "Caatinga", "Cerrado" = "Cerrado", "Mata Atlântica" = "Atlantic Forest", "Pampa" = "Pampa", "Pantanal" = "Pantanal")
  lg <- function(x) factor(unname(en[x]), levels = unname(en))
  mt <- function(x, y) c(r = suppressWarnings(stats::cor(x, y)), rmse = sqrt(mean((x - y)^2)), bias = mean(x - y))
  one <- function(df, scale) do.call(rbind, lapply(split(df, df$group), function(g) rbind(
    data.frame(group = g$group[1], scale = scale, comparison = "estimate vs LNLGIS - IS", t(mt(g$est, g$inc))),
    data.frame(group = g$group[1], scale = scale, comparison = "estimate + IS vs LNLGIS", t(mt(g$est_is, g$lnlgis))),
    data.frame(group = g$group[1], scale = scale, comparison = "estimate vs LNLGIS", t(mt(g$est, g$lnlgis))))))
  metrics <- rbind(one(mon, "monthly"), one(sea, "seasonal"), one(ann, "annual (mean flux)"))
  rownames(metrics) <- NULL
  # amplitude sazonal (maximo - minimo da media mensal) de cada serie
  amp <- do.call(rbind, lapply(split(sea, sea$group), function(g) data.frame(group = g$group[1], amp_is = diff(range(g$is)), amp_inc = diff(range(g$inc)), amp_lnlgis = diff(range(g$lnlgis)), amp_est = diff(range(g$est)))))
  rownames(amp) <- NULL

  nm <- c(is = "IS (in situ only)", inc = "LNLGIS - IS (OCO-2 increment)", lnlgis = "LNLGIS (total)", est = "Our estimate")
  cols <- setNames(c("#7f7f7f", "#eb6834", "#222222", "#2a78d6"), nm); lty <- setNames(c("solid", "solid", "22", "solid"), nm)
  th <- theme_bw(base_size = 10) + theme(legend.position = "bottom", legend.title = element_blank(), panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey92"), strip.text = element_text(face = "bold"))
  # 1. ciclo sazonal medio de cada termo
  ls <- do.call(rbind, lapply(names(nm), function(v) data.frame(group = lg(sea$group), month = sea$month, flux = sea[[v]], serie = factor(nm[v], levels = nm))))
  p1 <- ggplot(ls, aes(month, flux, colour = serie, linetype = serie)) + geom_hline(yintercept = 0, colour = "grey70") + geom_line(linewidth = 0.7) + geom_point(size = 1.1) +
    facet_wrap(~group, ncol = 2, scales = "free_y") + scale_x_continuous(breaks = 1:12) + scale_colour_manual(values = cols) + scale_linetype_manual(values = lty) +
    labs(x = "Month", y = expression("Mean flux (g C m"^-2*" d"^-1*")")) + th
  ggsave(file.path(out_dir, "is_seasonal_cycle.png"), p1, width = 9, height = 9, dpi = 300, bg = "white")
  # 2. estimativa + IS x LNLGIS, serie mensal (r por painel)
  mm <- metrics[metrics$scale == "monthly" & metrics$comparison == "estimate + IS vs LNLGIS", ]
  lab <- setNames(sprintf("%s (r = %.2f)", en[mm$group], mm$r), mm$group)
  ms <- rbind(data.frame(group = mon$group, date = as.Date(sprintf("%d-%02d-15", mon$year, mon$month)), flux = mon$est_is, serie = "Our estimate + IS"),
              data.frame(group = mon$group, date = as.Date(sprintf("%d-%02d-15", mon$year, mon$month)), flux = mon$lnlgis, serie = "LNLGIS (total)"))
  ms$panel <- factor(lab[ms$group], levels = lab[names(en)])
  p2 <- ggplot(ms, aes(date, flux, colour = serie)) + geom_hline(yintercept = 0, colour = "grey70") + geom_line(linewidth = 0.5) + facet_wrap(~panel, ncol = 2, scales = "free_y") +
    scale_colour_manual(values = c("Our estimate + IS" = "#2a78d6", "LNLGIS (total)" = "#222222")) + labs(x = NULL, y = expression("Mean flux (g C m"^-2*" d"^-1*")")) + th
  ggsave(file.path(out_dir, "is_addback_monthly.png"), p2, width = 9, height = 9, dpi = 300, bg = "white")
  list(monthly = tibble::as_tibble(mon), seasonal = tibble::as_tibble(sea), annual = tibble::as_tibble(ann), metrics = tibble::as_tibble(metrics), amplitude = tibble::as_tibble(amp))
}
