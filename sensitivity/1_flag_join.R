# Contagem do assimilate_flag nas sondagens do ensemble IS (a juncao em si esta em r/mip_groups.R: add_assimilate_flag)
suppressMessages(library(dplyr)); setwd("D:/R/xco2_flux_br"); source("r/mip_groups.R")
ens <- add_assimilate_flag(readRDS("data/xco2_pre_processed/ensemble/ensemble__IS.rds"))
ens$year <- as.integer(format(ens$datetime, "%Y")); ens <- ens[ens$year %in% 2015:2023, ]
cat("flags nas sondagens do Brasil (2015-2023):\n"); print(table(ens$assimilate_flag, useNA = "ifany")); print(round(prop.table(table(ens$assimilate_flag)), 3))
