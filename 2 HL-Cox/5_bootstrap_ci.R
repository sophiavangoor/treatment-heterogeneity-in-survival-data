#=============================================#
# Compute CATE 95% Confidence Intervals (CIs) #
#     Section 2.3 | Implementation step 5     #
#=============================================#

bootstrap_ci <- function(imputed_dfs, stable_vars, horizon, n_boot = 1000,
                         traj_df = NULL) {

  set.seed(42)
  
  boot_resample <- function(df) {
    df$row <- seq_len(nrow(df))
    strategies <- unique(df$A)
    effect_mod <- unique(df$disease_type)
    sampled_rows <- NULL
    for (a in strategies) {
      for (v in effect_mod) {
        sub_idx <- df$row[df$A == a & df$disease_type == v]
        sampled  <- sample(sub_idx, length(sub_idx), replace = TRUE)
        sampled_rows <- c(sampled_rows, sampled)
      }
    }
    
    return(sampled_rows)
  }
  
  ate_boot  <- rep(NA_real_, n_boot)
  cate_boot <- matrix(NA_real_, nrow = nrow(imputed_dfs[[1]]), ncol = n_boot)
  t_grid    <- sort(unique(unlist(lapply(imputed_dfs, `[[`, "time"))))
  if (!is.null(traj_df)) traj_boot <- array(NA_real_, c(nrow(traj_df),
                                      length(t_grid), n_boot))
  
  for (b in seq_len(n_boot)) {
    
    # Same bootstrap patients in every imputed dataset
    rows_b    <- boot_resample(imputed_dfs[[1]])
    boot_data <- lapply(imputed_dfs, function(df) {
      df_b           <- df[rows_b, , drop = FALSE]
      rownames(df_b) <- NULL
      df_b
    })
    tryCatch({
      fit_b          <- fit_cox(boot_data, stable_vars, horizon, verbose = F)
      effect_b       <- cox_cates(fit_b$fit, boot_data, stable_vars, horizon,
                        imputed_dfs)
      cate_boot[, b] <- effect_b$results$cates
      ate_boot[b]    <- mean(cate_boot[rows_b, b])
      
      # CATE trajectories for traj_df (optional)
      if (!is.null(traj_df)) {
        sc_b <- cox_cates(fit_b$fit, boot_data, stable_vars, horizon,
                traj_df)$survival_curves
        for (p in seq_len(nrow(traj_df))) {
          sub <- sc_b[sc_b$patient == p, ]
          d_p <- approx(sub$time, sub$S1 - sub$S0, xout = t_grid, rule = 2)$y
          traj_boot[p, , b] <- cumsum(d_p * c(0, diff(t_grid)))
        }
      }
    }, error = function(e) { message("Bootstrap iteration ", b, " failed: ",
                                     e$message)})
    
    if (b %% 50 == 0) message("Bootstrap iteration ", b, " / ", n_boot)
  }
  
  ate_ci  <- quantile(ate_boot, probs = c(0.025, 0.975), na.rm = TRUE)
  
  trajectories <- if (!is.null(traj_df)) {
    q <- function(prob) as.vector(t(apply(traj_boot, c(1, 2), quantile,
                                          probs = prob, na.rm = TRUE)))
    data.frame(patient = rep(seq_len(nrow(traj_df)), each = length(t_grid)),
               time    = rep(t_grid, nrow(traj_df)),
               cate_lo = q(0.025),
               cate_hi = q(0.975))
  }
  
  list(results = data.frame(
        horizon = horizon,
        cate_lo = apply(cate_boot, 1, quantile, probs = 0.025, na.rm = TRUE),
        cate_hi = apply(cate_boot, 1, quantile, probs = 0.975, na.rm = TRUE),
        ate_lo  = unname(ate_ci[1]),
        ate_hi  = unname(ate_ci[2])),
       trajectories = trajectories)
}