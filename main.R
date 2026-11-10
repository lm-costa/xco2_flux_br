############################################
#   0. loading functions and libraries     #
############################################

biomas   <- geobr::read_biomes(year = 2019)


purrr::map(list.files('r',full.names = T),source)
setup_packages()

biomas <- biomas |>
  filter(
    name_biome!='Sistema Costeiro'
  )

south_file <- list.files('data-raw/South_America/',pattern = 'shp',full.names = T)
south_america <- sf::read_sf(south_file[1])

############################################
#       1. Pre - processesing              #
############################################

# YOU DON'T NEED TO RUN THIS SECTION EVERYTIME
# ALSO, ALL PRE PROCESSED DATA ARE AVAILABLE AT DATA FOLDER

## XCO2 submodel and expirement extraction considering a geometry

mip_extractor(
  nc_file = 'data-raw/OCO2.nc', # raw data from <https://gml.noaa.gov/ccgg/OCO2_v11mip/release_downloads.php>
  out_dir = 'data/xco2_pre_processed', #output folder
  geometry = geobr::read_country(year = 2025), # geometry used

)

## Choices of the main analysis (suggested by D. Baker; the alternatives are in sensitivity/):
##  - flags_use: OCO-2 soundings used. The MIP inversions assimilated only assimilate_flag == 1 (2 = withheld, 0 = not
##    assimilated; the flag-0 soundings have the largest near-cloud biases), so the base case uses flag 1 only.
##  - low_order_groups (r/mip_groups.R): CTE-FMI, CT, WOMBAT-GC and WOMBAT-TM5 solve for broad regional scalings and cannot
##    reproduce the grid-scale pattern, so they are removed from the IS background (delta) and from the LNLGIS reference.
flags_use <- c(0, 1, 2)

## Settings that the sensitivity branches change (the base case is below):
##  - ref_experiment: MIP experiment of the reference flux ("LNLGIS"; "LNLGOGIS" also uses the ocean data)
##  - flag0_weight: NULL = all soundings used weigh the same; a number (e.g. 0.5) is the weight of the flag-0 soundings in the
##    daily and monthly means (the flag 1 and 2 soundings weigh 1); use it with flags_use <- c(0, 1, 2)
##  - ref_subtract: experiment subtracted from the reference, group by group. The delta (OCO-2 - Xco2 of the IS experiment)
##    responds to what OCO-2 adds to the in situ constraint, so the reference of the paper is the OCO-2 increment of the MIP,
##    LNLGIS - IS ("IS" here; NULL = total LNLGIS net flux, which also contains the part already constrained by the in situ data)
ref_experiment <- "LNLGIS"
ref_subtract   <- "IS"
options(flux.ref_label = "MIP LNLGIS - IS")   # label of the reference in figures (NULL option = "MIP net flux")
flag0_weight   <- NULL

## ensemble of XCO2 data by experiments (IS background without the low-order groups)
mip_ensemble(
  in_dir = 'data/xco2_pre_processed',
  experiments = 'IS',
  exclude = low_order_groups
)

## Flux submodel and expirement extraction considering a geometry

# df_flux <- flux_extractor(
#   in_dir      = 'data-raw/OCO2_v11MIP_gridded_fluxes_all_20260729.v2r3',
#   out_dir     = "data/Fluxes_MIP",
#   geometry    = geobr::read_country(year = 2025),
#   submissions = "EnsMean",
#   experiments = "LNLGIS"
# )
#
# df_flux_std <- flux_extractor('data-raw/OCO2_v11MIP_gridded_fluxes_all_20260729.v2r3',
#                               "data/fluxes_MIP_std",
#                               geometry = geobr::read_country(year = 2025),
#                               submissions = "EnsStd",
#                               experiments = "LNLGIS")

## Reference flux: mean (data/Fluxes_MIP) and standard deviation among groups (data/Fluxes_MIP_std) of the OCO-2 increment of the
## MIP net flux, LNLGIS - IS, computed group by group and without the low-order groups. The total LNLGIS flux (12 groups) is in
## data/Fluxes_MIP_total (and its standard deviation in data/Fluxes_MIP_std_total); the files with the 16 groups (MIP
## EnsMean/EnsStd) are in data/backup_16groups/.
# flux_increment_ensemble("data/Fluxes_MIP_completo", exp_a = ref_experiment, exp_b = ref_subtract, exclude = low_order_groups)
# flux_ensemble("data/Fluxes_MIP_completo", experiment = ref_experiment, exclude = low_order_groups,
#               out_mean = "data/Fluxes_MIP_total", out_std = "data/Fluxes_MIP_std_total")

df_flux <- list.files('data/Fluxes_MIP',full.names = T)
df_flux_std <- list.files('data/Fluxes_MIP_std',full.names = T)

df_flux <- readr::read_rds(df_flux) # or you can insert the path directly. e.g: 'data/Fluxes_MIP_completo/<Submission>__<Exp>.rds

df_std <- readr::read_rds(df_flux_std) |> # or you can insert the path directly. e.g: 'data/Fluxes_MIP_completo/<Submission>__<Exp>.rds
  dplyr::transmute(lon = round(lon, 4), lat = round(lat, 4),
                   year, month, net_flux_sd = net_flux)

#####

df <- readr::read_rds(
  list.files('data/xco2_pre_processed/ensemble',
             full.names = T)
)

# assimilate_flag of each sounding (from the raw OCO2.nc) and selection of the flags used
df <- add_assimilate_flag(df, 'data-raw/OCO2.nc')
table(df$assimilate_flag)
df <- df |> dplyr::filter(assimilate_flag %in% flags_use)

## general view
df |>
  sample_n(1000) |>
  ggplot(
    aes(x=lon,y=lat,col=xco2)
  )+
  geom_point()

############################################
#       2. Delta and total uncertanty      #
############################################
df_n <- df |>
  #rowwise() |>
  mutate(
    delta = xco2 - xco2_ens_mean,
    sigma = sqrt((xco2_ens_se^2)+(uncertanty^2)+(model_error^2))
  )

df_n |>
  dplyr::mutate(
    date = lubridate::date(datetime),
    year = lubridate::year(date),
    month = lubridate::month(date)
  ) |>
  dplyr::filter(year %in% 2015:2023) |>
  dplyr::mutate(
    date = lubridate::make_date(year,month,'15')
  ) |>
  dplyr::group_by(date) |>
  dplyr::summarise(xco2_mean=mean(delta)) |>
  ggplot2::ggplot(ggplot2::aes(x=date,y=xco2_mean))+
  ggplot2::geom_point(shape=21,color="black",fill="gray") +
  ggplot2::geom_line(color="red")+
  ggplot2::geom_smooth(method = "lm") +
  #ggplot2::ylim(390,420)+
  ggpmisc::stat_poly_eq(formula = y ~ x,
                        ggplot2::aes(label = paste(..eq.label..,
                                                   ..rr.label..,
                                                   #..p.value.label..,
                                                   sep = "*`,`~")),
                        label.y = 0.01,
                        parse = TRUE
  )+
  #ggplot2::facet_wrap(~year,scales ='free_x')+
  ggplot2::theme_bw()+
  ggplot2::labs(x='',y=expression(Delta~'Xco'[2]~' (ppm)'),fill='' )

############################################
#       3. Fluxes estimative               #
############################################

# f_a (Eq. 3) depende da profundidade da PBL, como sugerido por D. Baker: fração da coluna de 10 km ocupada pela PBL
# (profundidades do ECMWF por estação, von Engeln e Teixeira, 2013). Segundo D. Baker, o mesmo f_a (0.18) para todos os biomas
# (com 0.05 a amplitude da Amazônia ficava pequena demais), multiplicado por 1.3 (o sinal está concentrado na metade de baixo da
# coluna, pois o IS cancela a parte de cima; a razão de amplitude sazonal contra LNLGIS - IS indicou um fator menor que o 2 usado
# antes). Os fluxos (e a incerteza) escalam com f_a x fa_mult. tau = 2 dias, como no texto do artigo.
fa_amazon <- 0.18; fa_other <- 0.18; fa_mult <- 1.3; tau_days <- 2

biome_of <- function(xy) {                       # bioma de cada sondagem; fora dos biomas usa o valor dos demais
  s2 <- sf::sf_use_s2(FALSE); on.exit(sf::sf_use_s2(s2))
  b <- sf::st_make_valid(sf::st_transform(biomas, 4326))
  hit <- sf::st_intersects(sf::st_as_sf(xy[, c('lon', 'lat')], coords = c('lon', 'lat'), crs = 4326), b)
  idx <- vapply(hit, function(i) if (length(i)) i[1] else NA_integer_, integer(1))
  as.character(sf::st_drop_geometry(b)$name_biome)[idx]
}
df_n$biome <- biome_of(df_n)
df_n$flux_fraction <- fa_mult * ifelse(df_n$biome %in% 'Amazônia', fa_amazon, fa_other)   # 0.234 em todos os biomas
df_n$w <- if (is.null(flag0_weight)) 1 else ifelse(df_n$assimilate_flag == 0, flag0_weight, 1)   # peso da sondagem nas médias

df_n <- fco2_from_delta(
  df_n,
  delta='delta',
  sigma_delta = 'sigma',
  method = 'massa',
  tau_days = tau_days,
  flux_fraction = df_n$flux_fraction   # vetor: um f_a por sondagem (o fluxo e a incerteza escalam com ele)
)


############################################
# 4. Aggregation of OCO-2 to MIP 1deg      #
############################################

df_comp <- agg_xco2_flux(
  df_n,
  df_flux,
  vars = 'fco2',
  method = 'dois_estagios',
  sigma = 'sigma_f',
  min_days = 1,
  join='left',
  weight = if (is.null(flag0_weight)) NULL else 'w',
  out_file = 'data/comparison_new.rds',

)

df_comp <- dplyr::left_join(
  dplyr::mutate(df_comp |>
                  filter(
                    fco2_mean > -15

                    ), lon = round(lon, 4), lat = round(lat, 4)),
  df_std, by = c("lon", "lat", "year", "month")
  )



############################################
# 5. Compare fluxes estimated with MIP     #
############################################

### temporal

res <- compare_flux(
  df_comp |> filter(
    fco2_mean > -15
  ),
  flux_all   = df_flux,
  biomes     = biomas,
  min_days   = 1,            # exige >= 3 dias com sondagem na célula x mês
  years      = 2015:2023,    # período em que existe net_flux
  ref_factor = 1,            # ajuste se o net_flux não estiver em g C m-2 d-1,
  ref_sigma = "net_flux_sd",
  sigma_bars = "indep"
)




res$metrics          # Brasil + biomas: bias, rmse, r, slope...
res$balance_total    # balanço acumulado (Tg C): estimado x net_flux
res$balance_year     # por ano
res$flux_monthly |> view()     # fluxo médio mensal (g C m-2 d-1) por grupo
res$plots$scatter; res$plots$balance; res$plots$monthly;res$plots$balance_year   # por bioma, em inglês

res |> readr::write_rds('output/metrics_temporal.rds')

save_flux_plots(res, dir = "figs/")                       # salva PNGs

#### Spatial


out <- map_flux_annual(df_comp, biomes = biomas,
                       south_america = south_america,   # seu objeto sf
                       map_theme = map_theme,         # seu tema
                       est_sigma = 'sigma_f_cell',
                       ref_sigma = 'net_flux_sd',
                       years = 2015:2023,
                       min_months = 3,   # meses pareados mínimos na célula x ano
                       min_years  = 3,)   # anos mínimos para a regressão da célula

out$summary         # Brasil: medianas de r, slope, rmse, bias; fração de células com p < 0.05
out$summary_biome   # o mesmo por bioma
out$regression      # métricas célula a célula (lon, lat, slope, r, p, rmse, bias...)
out$maps$flux_estimated; out$maps$flux_reference;
out$maps$sigma_estimated;out$maps$sigma_reference;
out$maps$bias; out$maps$r; out$maps$slope;out$maps$rmse

out |> readr::write_rds('output/metrics_spatial.rds')

save_flux_maps(out, "figs/")

#### Latitudinal distribution (one line per year)

lat <- plot_lat_profile(out$annual,
                        bin = 2,          # largura da faixa de latitude (graus)
                        min_cells = 5,    # mínimo de células por faixa x ano
                        min_months = 3,   # mínimo de meses pareados na célula x ano
                        flip = TRUE)      # latitude no eixo y
lat$plot                                  # estimado, MIP e diferença; linha preta = média dos anos
lat$data                                  # média por faixa de latitude x ano x série
ggplot2::ggsave("figs/flux_latitudinal_profile.png", lat$plot,
                width = 12, height = 6, dpi = 300, bg = "white")


############################################################
# 5.1 Compare fluxes estimated with MIP and forme beta     #
############################################################

# dfall   <- readxl::read_xlsx("data/beta_significant.xlsx")   # ou o dfall do seu loop
# res <-  compare_beta(dfall, df_comp, biomes = biomas, maps = TRUE,
#                      map_args = list(south_america = south_america, map_theme = map_theme),
#                      unit='repo')
# res$metrics     # Brasil e biomas, três pares
# res$plots       # scatter_brazil, scatter_beta_ref, scatter_beta_est, scatter_est_ref
#
#
# res$maps
#
# bal <- balance_beta(res)            # aceita a saída da compare_beta (ou o data frame res$pairs)
# bal$year                            # Tg C por grupo × ano (beta, estimado, net_flux)
# bal$total                           # Tg C por grupo (soma de todas as células e anos)
# bal$plots$balance_year              # 3 barras por ano, uma facet por Brasil/bioma
# bal$plots$balance_total             # 3 barras por grupo
# save_beta_balance(bal, "figs_beta/")
#
# save_beta_plots(res, "figs_beta/")
# save_beta_maps(res, "figs_beta_maps/")


############################################################
# 6.  Compare fluxes estimated and from MIP with climate   #
############################################################

res_climatica <- compare_climate(df_comp,
                       biomes = biomas,
                       time_scale = "annual",
                       data_dir = "data-raw/nasa_power",
                       download = FALSE,
                       anom_years = 2015:2023,        # mediana de referência da anomalia: mesmo período da comparação
                       out_dir = "data/nasa_power",   # salva o POWER mensal por célula, antes do match com df_comp
                       map_args = list(
                         south_america = south_america,
                         map_theme = map_theme
                         )
                       )

res_climatica$summary                # mediana de r por bioma, variável e fonte (estimado x MIP)
res_climatica$pooled                 # r, rho, inclinação do scatter geral por bioma
res_climatica$plots$prec             # scatter: fluxo x anomalia da precipitação, por bioma
res_climatica$maps$temp              # mapa de r (estimado e MIP lado a lado) com a temperatura
save_climate_plots(res_climatica, "figs_climate/")


############################################################
# 7.  Fire (INPE AQ1KM) and deforestation (PRODES)         #
############################################################

# 7.1 Área queimada mensal do INPE (AQ1KM, Coleção 2, 1 km, MODIS): download dos GeoTIFFs mensais.
#     YOU DON'T NEED TO RUN THIS EVERY TIME: os arquivos ficam em data-raw/aq1km (~90 MB para 2015-2023)
# aq1km_download(dir = "data-raw/aq1km", years = 2015:2023)

# 7.2 Agregação para a grade de 1° do fluxo (só pixels dentro dos biomas). `annual` usa a união dos meses
fire <- aq1km_aggregate("data-raw/aq1km",
                        years    = 2015:2023,
                        biomes   = biomas,
                        out_dir  = "data/fire")
# fire <- readRDS("data/fire/aq1km_cell_month.rds")
fire$annual         # lon, lat, year, burned_km2 (área queimada ao menos uma vez no ano)
fire$total_biome    # km2 queimados por bioma x ano (conferir contra outras fontes)

# 7.3 Desmatamento anual do PRODES (TerraBrasilis, WFS): baixa os polígonos em páginas e já agrega para 1°
#     (os polígonos não são guardados; cada bioma x ano fica em data/prodes). `year` = ano PRODES (ago-jul)
#     YOU DON'T NEED TO RUN THIS EVERY TIME: ~1 GB de transferência, retoma de onde parou
# prodes <- prodes_aggregate(years = 2015:2023, out_dir = "data/prodes")
prodes <- readRDS("data/prodes/prodes_cell_year.rds")
prodes$cell         # biome, lon, lat, year, def_km2, n_poly
prodes$total        # km2 desmatados por bioma x ano (conferir contra os números oficiais do PRODES)

# Biomas x anos com dado no PRODES: Caatinga, Mata Atlântica, Pampa e Pantanal só têm série a partir de 2016
# (em 2015 vêm vazios, o Pampa com 1 polígono), então 2015 conta como "sem dado" neles, e não como zero
prodes_cov <- prodes$total |>
  dplyr::filter(n_poly > 0,
                !(biome %in% c("Caatinga", "Mata Atlântica", "Pampa", "Pantanal") & year == 2015)) |>
  dplyr::select(biome, year)

# 7.4 Mapas anuais de área queimada e de desmatamento nas células de 1° (escala em Mha; 1 Mha = 10 mil km2)
m_fire <- map_disturbance_annual(fire$annual,
                                 value = "burned_km2", label = "Burned area",
                                 years = 2015:2023,
                                 cells = fire$land,              # células sem registro de fogo entram como 0
                                 biomes = biomas,
                                 south_america = south_america,
                                 map_theme = map_theme)
m_fire$maps$annual     # um painel por ano, mesma escala (0 até o percentil 99, em Mha)
m_fire$maps$total      # acumulado 2015-2023
save_disturbance_maps(m_fire, "figs_disturbance/", prefix = "fire")

m_def <- map_disturbance_annual(prodes$cell,
                                value = "def_km2", label = "Deforestation",
                                years = 2015:2023,
                                cells = fire$land,              # mesma grade de células (dentro dos biomas)
                                coverage = prodes_cov,   # biomas x anos com dado no PRODES
                                biomes = biomas,
                                south_america = south_america,
                                map_theme = map_theme)
m_def$maps$annual
save_disturbance_maps(m_def, "figs_disturbance/", prefix = "deforestation")

# acumulado só de 2016-2023, para todos os biomas terem os mesmos anos
m_def_total <- map_disturbance_annual(prodes$cell,
                                      value = "def_km2", label = "Deforestation",
                                      years = 2016:2023, cells = fire$land, coverage = prodes_cov,
                                      biomes = biomas, south_america = south_america, map_theme = map_theme)
m_def_total$maps$total
ggplot2::ggsave("figs_disturbance/deforestation_total_2016_2023.png", m_def_total$maps$total,
                width = 8.4, height = 7.2, dpi = 300, bg = "white")

# 7.5 Fogo e desmatamento x fluxo estimado, fluxo do MIP e viés (usa out$annual, da seção 5)
#     pooled: ρ de Spearman (e IC95% por bootstrap de células) por bioma; by_year: por ano;
#     within_cell / anomalies: variação interanual dentro da célula; classes: fluxo por classe de área;
#     robustness: só >= 6 meses pareados, fração da célula e resíduos de latitude
cmp_fire <- compare_disturbance(out$annual, fire$annual,
                                value = "burned_km2", label = "Burned area",
                                area_land = fire$land)
cmp_def  <- compare_disturbance(out$annual, prodes$cell,
                                value = "def_km2", label = "Deforestation",
                                coverage = prodes_cov,
                                area_land = fire$land)
cmp_fire$pooled; cmp_fire$by_year; cmp_fire$within_cell; cmp_fire$classes; cmp_fire$robustness
cmp_def$pooled;  cmp_def$by_year;  cmp_def$within_cell;  cmp_def$classes;  cmp_def$robustness

# 8. Comparação modelo a modelo (OCO-2 MIP, experimento LNLGIS) e figuras suplementares ------------------------------------
#    balanço anual por bioma x ano: cada grupo do MIP (x) contra o estimado (y), com r e p (Pearson)
mm <- compare_models(res$cells, "data/Fluxes_MIP_completo", experiment = ref_experiment, subtract = ref_subtract)
mm$metrics; mm$metrics_brasil
saveRDS(mm, "output/compare_models.rds")
plot_models(mm, "figs_manuscript/supp_model_by_model.png")
plot_biome_scatter(res$balance_year, "figs_manuscript/supp_biome_scatter.png")

# 8b. Médias mensais e ciclo sazonal, modelo a modelo (g C m-2 d-1) -----------------------------------------------------------------
#     monthly = grupo x ano x mês; seasonal = grupo x mês do calendário; r e p (Pearson) pooled nos 6 biomas
mmm <- compare_models_monthly(res$cells, "data/Fluxes_MIP_completo", experiment = ref_experiment, subtract = ref_subtract)
mmm$metrics
saveRDS(mmm, "output/compare_models_monthly.rds")
met <- mmm$metrics
plot_models_flux(mmm$monthly,  met[met$escala == "mensal"  & met$nivel == "biomas (pooled)", ], "figs_manuscript/supp_model_monthly.png")
plot_models_flux(mmm$seasonal, met[met$escala == "sazonal" & met$nivel == "biomas (pooled)", ], "figs_manuscript/supp_model_seasonal.png", pt_size = 1.6)
plot_seasonal_cycle(mmm$seasonal, "figs_manuscript/supp_seasonal_cycle.png")

# 9. Comparacao com o incremento do OCO-2 no MIP (LNLGIS - IS) ----------------------------------------------------------------
#    O delta usa o Xco2 do experimento IS como fundo, entao representa o que o OCO-2 acrescenta a rede in situ. A referencia
#    do artigo e a diferenca LNLGIS - IS (grupo a grupo, 12 grupos, sem os de baixa ordem); aqui ela e comparada, para contraste,
#    com o net_flux total do LNLGIS (data/Fluxes_MIP_total), que contem tambem a parte ja restrita pelo in situ.
inc <- mip_increment("data/Fluxes_MIP_completo", exp_a = ref_experiment, exp_b = "IS", exclude = low_order_groups)
full_lnlgis <- readr::read_rds(list.files("data/Fluxes_MIP_total", full.names = TRUE)) |> dplyr::mutate(lon = round(lon, 4), lat = round(lat, 4))
df0 <- df_comp |> dplyr::select(-dplyr::any_of(c("net_flux", "land_flux", "ocean_flux", "fossil_flux", "time", "datetime")))
cmp_inc <- compare_increment(df0, inc, full_lnlgis, biomas, min_days = 1, ref_factor = 1)
cmp_inc$inc$metrics; cmp_inc$total$metrics                       # celula x mes: incremento vs total
cmp_inc$inc$balance_year; cmp_inc$total$balance_year             # balanco anual (Tg C)
saveRDS(list(inc = cmp_inc$inc[c("balance_year", "metrics", "flux_monthly")], total = cmp_inc$total[c("balance_year", "metrics", "flux_monthly")]),
        "output/compare_increment.rds")
plot_increment(cmp_inc, "figs_increment")   # series, dispersoes (anual, mensal, celula x mes) e resumo de r

# 9a. Ciclo sazonal do IS, do incremento e do total, e a estimativa somada ao fluxo IS (comparada com o LNLGIS total) --------------------
#     O IS capta o ciclo sazonal zonal aproximado dos tropicos; a estimativa e a correcao baseada no satelite, e somada ao IS recupera o total.
isab <- is_addback(res$cells, inc, "figs_increment")
isab$metrics; isab$amplitude
saveRDS(isab, "output/is_addback.rds")

# 9b. Fogo e desmatamento x incremento do OCO-2 (LNLGIS - IS) e x net_flux total (mesmas celulas x mes) -----------------------------
fire   <- readRDS("data/fire/aq1km_cell_month.rds"); prodes <- readRDS("data/prodes/prodes_cell_year.rds")
inc_dist <- increment_disturbance(df0, inc, full_lnlgis, biomas, fire, prodes, prodes_cov)
inc_dist$fire_inc$pooled; inc_dist$def_inc$pooled          # rho (IC95%) de fogo e desmatamento x delta, incremento e diferenca
saveRDS(inc_dist, "output/increment_disturbance.rds")
plot_increment_disturbance(inc_dist, "figs_increment/inc_disturbance_rho.png")

# 6b. Mapas das medias anuais do clima (NASA POWER, 2015-2023) nas celulas de 1 grau: figura suplementar 1
pw <- readRDS("data/nasa_power/power_cell_month.rds")
clim_maps <- plot_climate_maps(pw, biomas, south_america, years = 2015:2023, out = "figs_climate/climate_maps_supp1.png")
clim_maps$by_biome                     # media por bioma de cada variavel

# 9c. Dados reais contra o incremento LNLG - IS (satelite sem in situ) -----------------------------------------------------------
#     O LNLG assimila so o OCO-2 sobre terra, entao LNLG - IS e a referencia coerente com o delta (satelite menos fundo in situ) e
#     nao carrega o vies das observacoes in situ do lado do satelite. Mesma comparacao da secao 9, mais amostragem e nulos nessa referencia.
inc_lg    <- mip_increment("data/Fluxes_MIP_completo", exp_a = "LNLG", exp_b = "IS")
full_lnlg <- readr::read_rds("data/Fluxes_MIP_completo/EnsMean__LNLG.rds") |> dplyr::mutate(lon = round(lon, 4), lat = round(lat, 4))
cmp_lg <- compare_increment(df0, inc_lg, full_lnlg, biomas, min_days = 1, ref_factor = 1)
cmp_lg$inc$metrics; cmp_lg$total$metrics                         # celula x mes: incremento LNLG - IS vs total (LNLG direto)
cmp_lg$inc$balance_year; cmp_lg$total$balance_year               # balanco anual (Tg C)
saveRDS(list(inc = cmp_lg$inc[c("balance_year", "metrics", "flux_monthly")], total = cmp_lg$total[c("balance_year", "metrics", "flux_monthly")]),
        "output/compare_increment_lnlg.rds")
plot_increment(cmp_lg, "figs_increment_lnlg", exp_a = "LNLG")
cov_lg <- sampling_coverage(cmp_lg$inc$cells, inc_lg, biomas, ref_col = "inc_mean", years = 2015:2023)
nul_lg <- null_models(cmp_lg$inc$cells, n_perm = 1000, seed = 1)
saveRDS(list(coverage = cov_lg, null_summary = nul_lg$summary, n_perm = nul_lg$n_perm), "output/sampling_null_lnlg.rds")
plot_sampling(cov_lg, nul_lg, biomas, south_america, "figs_sampling_lnlg")

# 10. Teste controlado com dados sinteticos: o delta aplicado ao XCO2 simulado pelos modelos do MIP ----------------------------------------------
#     Reproduz a estimativa real com o XCO2 simulado no lugar do observado. A "observacao do satelite" e o XCO2 simulado do
#     experimento LNLG (assimila so o OCO-2 sobre terra, sem in situ, para nao carregar o vies das observacoes in situ) e o fundo
#     e o do experimento IS, como na estimativa real. O delta (LNLG - IS) passa pela mesma conversao (f_a, tau) e agregacao, e a
#     referencia e o fluxo direto (net_flux) do mesmo modelo no experimento LNLGIS, a mesma referencia da comparacao real (secao 5).
syn <- synthetic_test("data/xco2_pre_processed", "data/Fluxes_MIP_completo",
                   exp_sim = "LNLG", exp_bkg = "IS", exp_flux = "LNLGIS",
                   biomes = biomas, years = 2015:2023, tau_days = 2.5, flux_fraction = 0.2)
syn$summary          # mediana (e faixa) entre os 16 modelos: r (celula x mes e anual), inclinacao, razao do balanco total, f_a/tau implicado
syn$annual_r; syn$balance_total
saveRDS(syn, "output/synthetic_test.rds")
plot_synthetic(syn, "figs_synthetic")

# 10b. Separando os efeitos no teste controlado: qual experimento faz o papel do satelite e qual e a referencia ----------------------
#      1) LNLG - IS contra o fluxo direto do LNLGIS (secao 10); 2) contra o fluxo direto do LNLG (mesma assimilacao);
#      3) contra o incremento LNLG - IS (a referencia coerente com o que o delta mede); 4) LNLGIS - IS contra o LNLGIS direto
syn_scn <- list(
  "1. LNLG - IS  vs  LNLGIS direct"        = syn,
  "2. LNLG - IS  vs  LNLG direct"          = synthetic_test(biomes = biomas, exp_sim = "LNLG",   exp_bkg = "IS", exp_flux = "LNLG",   ref = "direct"),
  "3. LNLG - IS  vs  LNLG - IS (increment)" = synthetic_test(biomes = biomas, exp_sim = "LNLG",   exp_bkg = "IS", exp_flux = "LNLG",   ref = "increment"),
  "4. LNLGIS - IS  vs  LNLGIS direct"      = synthetic_test(biomes = biomas, exp_sim = "LNLGIS", exp_bkg = "IS", exp_flux = "LNLGIS", ref = "direct"))
scn <- compare_synthetic(syn_scn, "figs_synthetic")
scn$table             # mediana e faixa entre os modelos: r (celula x mes e anual) e inclinacao, por cenario e grupo
saveRDS(syn_scn, "output/synthetic_scenarios.rds")

# 11. Amostragem do satelite e modelos nulos ------------------------------------------------------------------------------------------
#     cobertura (fracao de celulas x meses com estimativa, por bioma e mes; Amazonia chuvosa x seca), representatividade da
#     referencia (net_flux do LNLGIS) nas celulas amostradas e permutacao da estimativa no tempo, no espaco e em ambos
#     (1000 permutacoes), usando as celulas x meses pareadas da secao 5 (res$cells)
df_flux_r <- df_flux |> dplyr::mutate(lon = round(lon, 4), lat = round(lat, 4))
cov <- sampling_coverage(res$cells, df_flux_r, biomas, ref_col = "net_flux", years = 2015:2023)
cov$by_biome_month; cov$season_amazon; cov$effect_summary
nul <- null_models(res$cells, n_perm = 1000, seed = 1)
nul$summary           # observado, nulo (media, dp, percentil 95) e p por esquema x estatistica x grupo
saveRDS(list(coverage = cov, null_summary = nul$summary, n_perm = nul$n_perm), "output/sampling_null.rds")
plot_sampling(cov, nul, biomas, south_america, "figs_sampling")
