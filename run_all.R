#=========================================#
# Reproduce full pipeline on the toy data #
#=========================================#

# Set your working directory to this repository's root before running
# e.g. via setwd("path/to/code")

set.seed(1)
library(dplyr)

load("0 Data/toy_data.Rdata")
source("1 Pre-processing/high_corr_pairs.R")
source("2 HL-Cox/1_impute_data.R")
source("2 HL-Cox/2_hl_var_selection.R")
source("2 HL-Cox/3_fit_cox.R")
source("2 HL-Cox/4_cox_cates.R")
source("2 HL-Cox/5_bootstrap_ci.R")
source("2 HL-Cox/6_hl_sensitivity.R")
source("3 CSF/1_rsf_var_selection.R")
source("3 CSF/2_fit_csf.R")
source("3 CSF/3_rsf_sensitivity.R")
source("3 CSF/4_missing_data_sensitivity.R")
source("4 Plotting/kaplan_meier.R")
source("4 Plotting/cate_hist.R")
source("4 Plotting/cox_trajectories.R")
source("4 Plotting/csf_trajectories.R")
source("4 Plotting/csf_vi.R")

# Pre-processing
high_corr <- high_corr_pairs(df)

# Data imputation and variable selection
imputed_dfs     <- impute_data(df)
hl_stable_vars  <- hl_var_selection(imputed_dfs)$stable_vars
rsf_stable_vars <- rsf_var_selection(df, 9)$selected_vars

# Gather results per horizon
horizons <- 12 * c(1, 3, 5)
cox      <- list(fit = list(), results = NULL)
csf      <- list(fit = list(), results = NULL, vi = NULL)

for (i in seq_along(horizons)) {
  h <- horizons[i]
  cat(sprintf("\n=== Gathering results for horizon = %d year(s) ===\n", h/12))

  cox$fit[[i]] <- fit_cox(imputed_dfs, hl_stable_vars, h)
  cates_h      <- cox_cates(cox$fit[[i]]$fit, imputed_dfs, hl_stable_vars, h)
  ci_h         <- bootstrap_ci(imputed_dfs, hl_stable_vars, h)
  cox$results  <- bind_rows(cox$results, bind_cols(cates_h$results,
                  select(ci_h$results, -horizon)))

  csf_h        <- fit_csf(df, rsf_stable_vars, h)
  csf$results  <- bind_rows(csf$results, csf_h$results)
  csf$vi       <- bind_rows(csf$vi, csf_h$vi)
}

# Plotting
km               <- kaplan_meier(df, "Event-Free Survival (EFS)")

cox$hist         <- cate_hist(cox$results, "cox", "efs")
cox$trajectories <- cox_trajectories(df, cox$fit[[3]]$fit, imputed_dfs,
                    hl_stable_vars, 12*5)

csf$hist         <- cate_hist(csf$results, "csf", "efs")
csf$vi_plot      <- csf_vi(df, csf$vi, "Event-Free Survival (EFS)")
csf$trajectories <- csf_trajectories(df, rsf_stable_vars, 5)

# Sensitivity analyses
missing_data_sens <- missing_data_sensitivity(df, imputed_dfs, 9)
hl_sens           <- hl_sensitivity(imputed_dfs)
rsf_sens          <- rsf_sesnitivity(df)