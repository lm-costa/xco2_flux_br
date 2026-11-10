# Sensibilidade ao assimilate_flag. Caso base: flag 1 (o que as inversoes do MIP assimilaram). Variantes: todas as sondagens
# (flags 0, 1 e 2) e so flag 0. Fundo e referencia sem os grupos de baixa ordem, como no main.R.
source("D:/R/xco2_flux_br/sensitivity/variant_lib.R")
ens <- add_assimilate_flag(readRDS("data/xco2_pre_processed/ensemble/ensemble__IS.rds"))
ens <- ens |> mutate(delta = xco2 - xco2_ens_mean, sigma = sqrt(xco2_ens_se^2 + uncertanty^2 + model_error^2))
r1 <- run_variant(ens |> filter(assimilate_flag == 1)); r_all <- run_variant(ens); r0 <- run_variant(ens |> filter(assimilate_flag == 0))
S <- bind_rows(summ(r1, "flag 1"), summ(r_all, "todas"), summ(r0, "flag 0"))
write.csv(S, "output/sens_assimilate_flag.csv", row.names = FALSE); print(as.data.frame(S |> arrange(group, variant)))
cat("FIM\n")
