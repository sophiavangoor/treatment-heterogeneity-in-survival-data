#=====================================#
#         Multiple imputation         #
# Section 2.3 | Implementation step 1 #
#=====================================#

library(mice)

impute_data <- function(df, n_imputations = 20) {
  miceResult  <- mice(data = df, m = n_imputations, maxit = 10, seed = 42,
                     printFlag = F)
  imputed_dfs <- lapply(1:n_imputations, function(i) {
    complete(miceResult, action = i)
  })
  return(imputed_dfs)
}