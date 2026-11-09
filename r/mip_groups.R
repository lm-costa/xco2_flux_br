#' Grupos do OCO-2 MIP e flag de assimilação
#'
#' Funções para (i) acrescentar o `assimilate_flag` do MIP a cada sondagem e (ii) montar a referência de fluxo
#' (média e desvio entre grupos) sem os grupos excluídos.

#' Quatro grupos de baixa ordem (resolvem fatores de escala para regiões amplas, não fluxos por célula): excluídos do
#' fundo (IS) e da referência de fluxo (LNLGIS) por padrão no main.R.
low_order_groups <- c("CTE-FMI", "CT", "WOMBAT-GC", "WOMBAT-TM5")

#' Acrescenta o assimilate_flag (0: não assimilada pelo MIP; 1: assimilada; 2: retida para avaliação) às sondagens
#'
#' O flag fica em `nc_file` (OCO2.nc, mesma ordem de variáveis do mip_extractor) e não é guardado nos .rds extraídos;
#' a junção é pela chave (time, lon, lat).
#' @param df     data.frame com lon, lat, time (ex.: ensemble__IS.rds)
#' @param nc_file caminho do OCO2.nc
#' @return df com a coluna assimilate_flag (inteiro)
add_assimilate_flag <- function(df, nc_file = "data-raw/OCO2.nc") {
  nc <- ncdf4::nc_open(nc_file); on.exit(ncdf4::nc_close(nc))
  key <- function(lon, lat, time) paste(time, round(lon, 4), round(lat, 4))
  k_nc <- key(as.numeric(ncdf4::ncvar_get(nc, "longitude")), as.numeric(ncdf4::ncvar_get(nc, "latitude")), as.numeric(ncdf4::ncvar_get(nc, "time")))
  fl <- as.integer(ncdf4::ncvar_get(nc, "assimilate_flag"))
  m <- match(key(df$lon, df$lat, df$time), k_nc)
  if (anyNA(m)) warning(sum(is.na(m)), " sondagem(ns) sem correspondência no OCO2.nc")
  df$assimilate_flag <- fl[m]
  df
}

#' Média e desvio entre grupos do fluxo de um experimento do MIP, sem os grupos excluídos
#'
#' Reproduz os arquivos EnsMean/EnsStd do MIP (net_flux = land_flux + ocean_flux; o fóssil fica à parte), mas só com os
#' grupos que sobram. Escreve `EnsMean__<exp>.rds` em `out_mean` e `EnsStd__<exp>.rds` (desvio entre grupos) em `out_std`.
#' @param model_dir pasta com `<Grupo>__<Experimento>.rds` (flux_extractor)
#' @param experiment experimento (padrão "LNLGIS")
#' @param exclude grupos a excluir (padrão low_order_groups)
#' @param out_mean,out_std pastas de saída
flux_ensemble <- function(model_dir = "data/Fluxes_MIP_completo", experiment = "LNLGIS", exclude = low_order_groups,
                          out_mean = "data/Fluxes_MIP", out_std = "data/Fluxes_MIP_std") {
  fs <- list.files(model_dir, paste0("__", experiment, "\\.rds$"), full.names = TRUE)
  fs <- fs[!grepl("EnsMean|EnsStd", fs)]
  grp <- sub("__.*$", "", basename(fs)); keep <- !(grp %in% exclude)
  message("flux_ensemble: ", sum(keep), " grupos (", paste(grp[keep], collapse = ", "), "); excluídos: ", paste(intersect(grp, exclude), collapse = ", "))
  vars <- c("land_flux", "ocean_flux", "fossil_flux")
  all <- dplyr::bind_rows(lapply(fs[keep], function(f) {
    d <- readRDS(f); d$net_flux <- d$land_flux + d$ocean_flux
    d[, c("lon", "lat", "time", "datetime", "year", "month", vars, "net_flux")] }))
  g <- dplyr::group_by(all, lon, lat, time, datetime, year, month)
  mk <- function(fun, nm) { x <- dplyr::summarise(g, dplyr::across(dplyr::all_of(c(vars, "net_flux")), fun), .groups = "drop")
    x$submission <- nm; x$experiment <- experiment; x[, c("lon", "lat", "time", "datetime", "year", "month", "submission", "experiment", vars, "net_flux")] }
  dir.create(out_mean, recursive = TRUE, showWarnings = FALSE); dir.create(out_std, recursive = TRUE, showWarnings = FALSE)
  mean_f <- file.path(out_mean, paste0("EnsMean__", experiment, ".rds")); std_f <- file.path(out_std, paste0("EnsStd__", experiment, ".rds"))
  saveRDS(mk(function(x) mean(x, na.rm = TRUE), "EnsMean"), mean_f); saveRDS(mk(function(x) stats::sd(x, na.rm = TRUE), "EnsStd"), std_f)
  invisible(c(mean_f, std_f))
}

#' Referência de fluxo = incremento do OCO-2 no MIP (LNLGIS - IS), grupo a grupo
#'
#' O delta (OCO-2 - Xco2 do IS) responde ao fluxo que o OCO-2 acrescenta ao IS (D. Baker), então a referência do artigo é a
#' diferença LNLGIS - IS de cada grupo (mesmo transporte e mesmo prior nos dois experimentos), resumida pela média e pelo
#' desvio entre os grupos. Escreve `EnsMean__<A>-<B>.rds` (net_flux = incremento médio; net_flux_a = fluxo médio de A;
#' net_flux_b = fluxo médio de B; n_models) em `out_mean` e `EnsStd__<A>-<B>.rds` (net_flux = desvio do incremento entre
#' grupos) em `out_std`. Os totais (LNLGIS e IS) ficam em `out_total`, no mesmo formato do EnsMean do MIP.
#' @param exp_a,exp_b experimentos (A - B)
#' @param exclude grupos excluídos (padrão: low_order_groups)
flux_increment_ensemble <- function(model_dir = "data/Fluxes_MIP_completo", exp_a = "LNLGIS", exp_b = "IS", exclude = low_order_groups,
                                    out_mean = "data/Fluxes_MIP", out_std = "data/Fluxes_MIP_std") {
  inc <- mip_increment(model_dir, exp_a = exp_a, exp_b = exp_b, exclude = exclude)
  dir.create(out_mean, recursive = TRUE, showWarnings = FALSE); dir.create(out_std, recursive = TRUE, showWarnings = FALSE)
  nm <- paste0(exp_a, "-", exp_b)
  mean_df <- inc |> dplyr::transmute(lon, lat, year, month, net_flux = inc_mean, net_flux_a = a_mean, net_flux_b = b_mean, n_models)
  std_df  <- inc |> dplyr::transmute(lon, lat, year, month, net_flux = inc_sd)
  saveRDS(mean_df, file.path(out_mean, paste0("EnsMean__", nm, ".rds"))); saveRDS(std_df, file.path(out_std, paste0("EnsStd__", nm, ".rds")))
  invisible(list(mean = mean_df, std = std_df))
}
