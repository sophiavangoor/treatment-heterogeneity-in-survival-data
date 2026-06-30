#================================================================#
# Compute Conditional Average Treatment Effect (CATE) for HL-Cox #
#              Section 2.3 | Implementation step 4               #
#================================================================#

library(survival)

cox_cates <- function(cox_fit, imputed_dfs, stable_vars, horizon,
                      pred_df = NULL) {
  
  M          <- length(imputed_dfs)
  formula    <- reformulate(stable_vars, response = "Surv(time, status)")
  pred_dfs   <- if (is.null(pred_df)) imputed_dfs
                else if (is.data.frame(pred_df)) replicate(M, pred_df,
                                                           simplify = FALSE)
                else if (length(pred_df) == M) pred_df
                else stop("pred_df must be NULL, a data frame, or a list of
                          length M (= number of imputed datasets).")
  S1_list    <- vector("list", M)
  S0_list    <- vector("list", M)
  times_list <- vector("list", M)
  
  for (m in seq_len(M)) {
    
    # Baseline hazard
    X  <- model.matrix(formula, data = imputed_dfs[[m]])[, -1]
    lp <- drop(X %*% cox_fit[[m]]$coef[colnames(X)])
    bh <- basehaz(coxph(Surv(time, status) ~ offset(lp),
                        data = imputed_dfs[[m]], ties = "breslow"),
                        centered = FALSE)
    
    # Counterfactuals
    lvls <- levels(imputed_dfs[[m]]$A)
    d1   <- pred_dfs[[m]]; d1$A <- factor(lvls[2], levels = lvls)
    d0   <- pred_dfs[[m]]; d0$A <- factor(lvls[1], levels = lvls)
    X1   <- model.matrix(formula, data = d1)[, -1]
    X0   <- model.matrix(formula, data = d0)[, -1]
    lp1  <- drop(X1 %*% cox_fit[[m]]$coef[colnames(X1)])
    lp0  <- drop(X0 %*% cox_fit[[m]]$coef[colnames(X0)])
    
    # Survival curves
    S1_list[[m]]    <- exp(-outer(exp(lp1), bh$hazard))
    S0_list[[m]]    <- exp(-outer(exp(lp0), bh$hazard))
    times_list[[m]] <- bh$time
  }
  
  # Pool survival curves on a common time grid
  t_common <- sort(unique(unlist(times_list)))
  interp <- function(S_list) Reduce("+", Map(function(S, t)
    t(apply(S, 1, function(r) approx(t, r, xout = t_common, rule = 2)$y)),
    S_list, times_list)) / M
  S1_avg <- interp(S1_list); S0_avg <- interp(S0_list)
  
  n <- nrow(pred_dfs[[1]])
  survival_curves <- data.frame(
    patient = rep(seq_len(n), each = length(t_common)),
    time    = rep(t_common, n),
    S1      = as.vector(t(S1_avg)),
    S0      = as.vector(t(S0_avg)))
  
  # RMST and per-patient CATE
  rmst <- function(time, S, horizon) {
    keep <- time <= horizon
    sum(c(1, S[keep]) * (c(time[keep], horizon) - c(0, time[keep])))
  }
  cates <- sapply(seq_len(n), function(p) {
    sub <- survival_curves[survival_curves$patient == p, ]
    sub <- sub[order(sub$time), ]
    rmst(sub$time, sub$S1, horizon) - rmst(sub$time, sub$S0, horizon)
  })

  list(results = data.frame(horizon = horizon,
                            cates   = cates,
                            ate     = mean(cates)),
       survival_curves = survival_curves)
}