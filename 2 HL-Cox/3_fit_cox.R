#=============================================#
# Fit Marginal Structural Cox Model (MSM Cox) #
#   Section 2.3 | Implementation step 3+4+5   #
#=============================================#

fit_cox <- function(imputed_dfs, stable_vars, horizon, newdata = NULL) {
  
  # Build formula from stable Lasso variables
  formula_parts <- unique(sapply(stable_vars, function(x) {
    main <- if (!grepl(":", )) sub("_.*", "", x) else x
    if (grepl(":", x)) paste0("A:`", main, "`")
    else paste0("`", main, "`")
  }))
  
  # Fit Cox on each imputed dataset
  cox <- lapply(imputedSets, function(df) {
    formula <- reformulate(formula_parts, response = "Surv(Time, Status)")
    fit <- coxph(formula, data = df, model = TRUE)
    list(fit = fit, coef = coef(fit), vcov = vcov(fit))
  })
  
  # Check PH assumption
  ph <- lapply(cox, function(x) cox.zph(x$fit))
  violations <- lapply(seq_along(ph), function(i) {
    tab  <- as.data.frame(ph[[i]]$table)
    viol <- rownames(tab)[tab$p < 0.05]
    viol <- viol[viol != "GLOBAL"]
    if (length(viol) > 0) data.frame(imputation = i, variable = viol, p_value = tab[viol, "p"])
  })
  violations <- do.call(rbind, violations)
  if (is.null(violations)) {
    message("No PH violations found (p < 0.05) across any imputed set.")
    violations <- data.frame(imputation = integer(), variable = character(), p_value = numeric())
  }
  
  # Pool coefficients
  coefs_pooled <- do.call(rbind, lapply(names(cox[[1]]$coef), function(nm) {
    coefs <- sapply(cox, function(x) x$coef[nm])
    vars  <- sapply(cox, function(x) x$vcov[nm, nm])
    Qbar  <- mean(coefs); U <- mean(vars)
    B     <- var(coefs)
    se    <- sqrt(U + (1 + 1/M) * B)
    df    <- if (B == 0 || !is.finite(B)) M - 1
    else (M - 1) * (1 + U / ((1 + 1/M) * B))^2
    tc    <- qt(0.975, df)
    data.frame(name     = nm,
               HR       = round(exp(Qbar), 3),
               CI_lower = round(exp(Qbar - tc * se), 3),
               CI_upper = round(exp(Qbar + tc * se), 3))}))
  
  # Define prediction data
  M <- length(imputedSets)
  predSets <- if (is.null(newdata)) imputedSets
  else if (is.data.frame(newdata)) replicate(M, newdata, simplify = FALSE)
  else stop("newdata must be NULL or a single data frame")
  
  # Storage
  S1_list    <- vector("list", M)
  S0_list    <- vector("list", M)
  times_list <- vector("list", M)
  
  formula <- reformulate(formula_parts, response = "Surv(Time, Status)")
  for (m in seq_len(M)) {
    
    # Baseline hazard
    X_train  <- model.matrix(formula, data = imputedSets[[m]])[, -1]
    lp_train <- drop(X_train %*% cox[[m]]$coef[colnames(X_train)])
    bh       <- basehaz(coxph(Surv(Time, Status) ~ offset(lp_train),
                              data = imputedSets[[m]], ties = "breslow"), centered = FALSE)
    
    # Counterfactual design matrices
    d1   <- predSets[[m]]; d1$Treatment <- factor("VDC plus IE", levels = levels(baseline$Treatment))
    d0   <- predSets[[m]]; d0$Treatment <- factor("VIDE",        levels = levels(baseline$Treatment))
    X_w1 <- model.matrix(formula, data = d1)[, -1]
    X_w0 <- model.matrix(formula, data = d0)[, -1]
    lp1  <- drop(X_w1 %*% cox[[m]]$coef[colnames(X_w1)])
    lp0  <- drop(X_w0 %*% cox[[m]]$coef[colnames(X_w0)])
    
    # Compute survival curves
    S1_list[[m]]    <- exp(-outer(exp(lp1), bh$hazard))
    S0_list[[m]]    <- exp(-outer(exp(lp0), bh$hazard))
    times_list[[m]] <- bh$time
  }
  
  # Pool survival curves on a common time grid
  t_common <- sort(unique(unlist(times_list)))
  interp <- function(S_list, times_list) {
    Reduce("+", Map(function(S, t) {
      t(apply(S, 1, function(row) approx(t, row, xout = t_common, rule = 2)$y))
    }, S_list, times_list)) / M
  }
  S1_avg <- interp(S1_list, times_list)
  S0_avg <- interp(S0_list, times_list)
  survival_curves <- data.frame(
    patient = rep(1:nrow(predSets[[1]]), each = length(t_common)),
    time    = rep(t_common, nrow(predSets[[1]])),
    S1      = as.vector(t(S1_avg)),
    S0      = as.vector(t(S0_avg))
  )
  
  # RMST via step function
  compute_rmst <- function(time, S, horizon) {
    keep <- time <= horizon
    t_k  <- c(0, time[keep])
    s_k  <- c(1, S[keep])
    deltat <- c(time[keep], horizon) - t_k
    sum(s_k * deltat)
  }
  
  # Per-patient CATE = RMST_1 - RMST_0
  patients <- sort(unique(survival_curves$patient))
  cates    <- sapply(patients, function(p) {
    sub <- survival_curves[survival_curves$patient == p, ]
    sub <- sub[order(sub$time), ]
    compute_rmst(sub$time, sub$S1, horizon) -
      compute_rmst(sub$time, sub$S0, horizon)})
  ate <- mean(cates)
  
  list(violations      = violations,
       coefs_pooled    = coefs_pooled,
       survival_curves = survival_curves,
       horizon_year    = horizon / 365.25,
       cates           = cates,
       ate             = ate)
}
