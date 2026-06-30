#=========================================#
#       Causal Survival Forest (CSF)      #
# Section 2.4 | Implementation step 3+4+5 #
#=========================================#

library(grf)
library(dplyr)

fit_csf <- function(df, selected_vars, horizon, n_trees = 2000) {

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

  cates  <- predict(csf)$predictions
  ate    <- unname(average_treatment_effect(csf))
  ate_ci <- unname(c(ate[1] - 1.96 * ate[2], ate[1] + 1.96 * ate[2]))

  list(results = data.frame(horizon = horizon,
                            cates   = cates,
                            ate     = ate[1],
                            ate_lo  = ate_ci[1],
                            ate_hi  = ate_ci[2]),
       vi      = vi_df,
       csf     = csf)
}