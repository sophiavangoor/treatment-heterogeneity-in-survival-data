#=============================================#
# Compute CATE 95% Confidence Intervals (CIs) #
#     Section 2.3 | Implementation step 5     #
#=============================================#

bootstrap_ci <- function(imputed_dfs, stable_vars, horizon, n_boot = 1000) {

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
    df_b <- df[sampled_rows, , drop = FALSE]
    rownames(df_b) <- NULL
    df_b$row <- NULL
    
    return(df_b)
  }
  
  ate_boot  <- numeric(n_boot)
  
  for (b in seq_len(n_boot)) {
    
    boot_data <- lapply(imputed_dfs, boot_resample)
    tryCatch({
      fit_b          <- fit_cox(boot_data, stable_vars, horizon, verbose = F)
      eff_b          <- cox_cates(fit_b$fit, boot_data, stable_vars, horizon)
      ate_boot[b]    <- eff_b$results$ate[1]
    }, error = function(e) { message("Bootstrap iteration ", b, " failed: ",
                                     e$message)})
    
    if (b %% 50 == 0) message("Bootstrap iteration ", b, " / ", n_boot)
  }
  
  ate_ci  <- quantile(ate_boot, probs = c(0.025, 0.975), na.rm = TRUE)
  
  data.frame(horizon = horizon,
             ate_lo  = unname(ate_ci[1]),
             ate_hi  = unname(ate_ci[2]))
}