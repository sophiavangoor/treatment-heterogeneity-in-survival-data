#=============================================#
# Fit Marginal Structural Cox Model (MSM Cox) #
#     Section 2.3 | Implementation step 3     #
#=============================================#

library(survival)

fit_cox <- function(imputed_dfs, stable_vars, horizon, verbose = TRUE) {
  
  # Fit Cox on each imputed dataset
  cox <- lapply(imputed_dfs, function(df) {
    formula <- reformulate(stable_vars, response = "Surv(time, status)")
    fit <- coxph(formula, data = df, model = TRUE)
    list(fit = fit, coef = coef(fit), vcov = vcov(fit))
  })
  
  # PH assumption
  violations <- do.call(rbind, lapply(seq_along(cox), function(i) {
    table <- as.data.frame(cox.zph(cox[[i]]$fit)$table)
    viol  <- setdiff(rownames(table)[table$p < 0.05], "GLOBAL")
    if (length(viol)) data.frame(imputation = i, variable = viol,
                                 p_value = table[viol, "p"])
  }))
  if (verbose == TRUE) {
    if (is.null(violations)) {
      cat(sprintf("No PH violations found across any imputed set.\n"))
    } else {
      cat(sprintf("Found the following PH violations:\n"))
      print(violations, row.names = FALSE)
    }
  }
  
  # Pool coefficients (Rubin's rules)
  M            <- length(imputed_dfs)
  pooled_coefs <- do.call(rbind, lapply(names(cox[[1]]$coef), function(nm) {
    coefs <- sapply(cox, function(x) x$coef[nm])
    U     <- mean(sapply(cox, function(x) x$vcov[nm, nm]))
    B     <- var(coefs)
    Qbar  <- mean(coefs)
    se    <- sqrt(U + (1 + 1/M) * B)
    dfree <- if (B == 0 || !is.finite(B)) M - 1
             else (M - 1) * (1 + U / ((1 + 1/M) * B))^2
    tc    <- qt(0.975, dfree)
    data.frame(name     = nm,
               HR       = round(exp(Qbar), 3),
               CI_lower = round(exp(Qbar - tc * se), 3),
               CI_upper = round(exp(Qbar + tc * se), 3))
  }))
  
  list(fit = cox, pooled_coefs = pooled_coefs)
}