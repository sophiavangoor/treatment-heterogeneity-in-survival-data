#=========================================#
# Reproduce full pipeline on the toy data #
#=========================================#

library(here)

load(here("Code", "0 Data", "toy_data.Rdata"))

source(here("Code", "1 Pre-processing", "high_corr_pairs.R"))
source(here("2 HL-Cox", "1_impute_data.R"))
source(here("2 HL-Cox", "2_hl_variable_selection.R"))
source(here("2 HL-Cox", "3_fit_cox.R"))
source(here("3 CSF", "1_rsf_variable_selection.R"))
source(here("3 CSF", "2_fit_csf.R"))

horizon <- 5 * 30.33

# HL-Cox pipeline
imputed_dfs    <- impute_data(df)
hl_stable_vars <- hl_variable_selection(imputed_dfs)
cox_results    <- fit_cox(imputed_dfs, hl_stable_vars, horizon)

# CSF pipeline
rsf_stable_vars <- rsf_variable_selection(df)
csf_results     <- fit_csf(df, rsf_stable_vars, horizon)