#=========================================#
#       Causal Survival Forest (CSF)      #
# Section 2.4 | Implementation step 3+4+5 #
#=========================================#

library(grf)
library(dplyr)

fit_csf <- function(df, selected_vars, horizon, n_trees = 2000,
                    new_X = NULL) {

  df <- df %>% filter(time > 0)

  csf <- causal_survival_forest(X = selected_vars,
                                Y = df[["time"]],
                                W = as.numeric(as.character(df[["A"]])),
                                D = df[["status"]],
                                W.hat = 0.5,
                                target = "RMST",
                                horizon = horizon,
                                num.trees = n_trees,
                                seed = 42)
  
  vi     <- variable_importance(csf)
  vi_df  <- data.frame(variable = colnames(selected_vars), importance = vi,
                      rank = rank(-vi), horizon = horizon) %>%
            arrange(desc(importance))

  pred   <- predict(csf, estimate.variance = TRUE)
  cates  <- pred$predictions
  se     <- sqrt(pred$variance.estimates)
  ate    <- unname(average_treatment_effect(csf))
  ate_ci <- unname(c(ate[1] - 1.96 * ate[2], ate[1] + 1.96 * ate[2]))

  # CATEs and 95% CIs for new patients (optional)
  new_preds <- if (!is.null(new_X)) {
    p <- predict(csf, new_X, estimate.variance = TRUE)
    data.frame(cates   = p$predictions,
               cate_lo = p$predictions - 1.96 * sqrt(p$variance.estimates),
               cate_hi = p$predictions + 1.96 * sqrt(p$variance.estimates))
  }

  list(results   = data.frame(horizon = horizon,
                              cates   = cates,
                              cate_lo = cates - 1.96 * se,
                              cate_hi = cates + 1.96 * se,
                              ate     = ate[1],
                              ate_lo  = ate_ci[1],
                              ate_hi  = ate_ci[2]),
       vi        = vi_df,
       csf       = csf,
       new_preds = new_preds)
}