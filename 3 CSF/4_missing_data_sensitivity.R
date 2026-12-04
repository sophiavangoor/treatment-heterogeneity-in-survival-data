#=============================================#
#  Missing data approach sensitivity analysis #
#          Supplementary Material C           #
#=============================================#

library(grf)
library(dplyr)

missing_data_sensitivity <- function(df, imputed_dfs, n_keep) {

  # Same patients for MIA and MICE
  keep        <- which(!is.na(df$time) & df$time > 0)
  imputed_dfs <- lapply(imputed_dfs, function(d) d[keep, , drop = FALSE])

  # MIA
  sel_mia  <- rsf_var_selection(df, n_keep, verbose = FALSE)
  cate_mia <- lapply(horizons, function(h)
              fit_csf(df, sel_mia$selected_vars, h)$results$cates)

  # MICE
  cate_mice <- lapply(horizons, function(h) matrix(NA, length(cate_mia[[1]]),
               length(imputed_dfs)))
  for (m in seq_len(length(imputed_dfs))) {
    sel_m <- rsf_var_selection(imputed_dfs[[m]], n_keep, verbose = FALSE)
    for (i in seq_along(horizons)) {
      cate_mice[[i]][, m] <- fit_csf(imputed_dfs[[m]], sel_m$selected_vars,
                             horizons[i])$results$cates
    }
  }

  results <- NULL
  for (i in seq_along(horizons)) {
    tau     <- cate_mia[[i]]
    pooled  <- rowMeans(cate_mice[[i]])
    results <- bind_rows(results, data.frame(
      horizon    = horizons[i],
      bias       = mean(pooled - tau),
      rmse       = sqrt(mean((pooled - tau)^2)),
      sd_between = sqrt(mean(apply(cate_mice[[i]], 1, var)))))
  }

  results
}