#============================================#
# Hierarchical lasso (HL) variable selection #
#    Section 2.3 | Implementation step 2     #
#============================================#

library(glmnet)
library(survival)
library(dplyr)

hl_var_selection <- function(imputed_dfs, step = 0.1, max_iter = 250,
                             foldid = NULL) {
  
  n_selected <- integer(0)
  
  for (m in seq_along(imputed_dfs)) {
    cat(sprintf("--- Imputed dataset %d / %d ---\n", m, length(imputed_dfs)))
    
    # Reformat data
    df       <- imputed_dfs[[m]] %>% filter(time > 0)
    X        <- colnames(df)[!colnames(df) %in% c("A", "status", "time")]
    num      <- X[sapply(df[X], is.numeric)]
    df[num]  <- lapply(df[num], function(x) as.numeric(scale(x)))
    formula  <- as.formula(paste("~ A * (", paste(X, collapse = " + "), ")"))
    full_mat <- model.matrix(formula, data = df)
    if (m == 1) {
      assign      <- attr(full_mat, "assign")
      all_terms   <- c("(Intercept)", attr(terms(formula), "term.labels"))
      col_to_term <- setNames(all_terms[assign + 1], colnames(full_mat))[-1]
    }
    mat              <- full_mat[, -1]
    main_cols        <- colnames(mat)[!grepl(":", colnames(mat))]
    Z                <- scale(mat[, main_cols])
    Z[is.na(Z)]      <- 0 # guard against constant columns
    mat[, main_cols] <- Z
    for (j in setdiff(main_cols, "A1")) {
      mat[, paste0("A1:", j)] <- mat[, "A1"] * mat[, j]
    }
    AX       <- mat[, grepl(":", colnames(mat)), drop = FALSE]
    
    # Penalty factor
    # Initially, main and interaction effects have penalty 1
    # Treatment has penalty 0
    penalties        <- rep(1, ncol(mat))
    names(penalties) <- colnames(mat)
    penalties["A1"]  <- 0
    int_penalties    <- setNames(rep(1, ncol(AX)), colnames(AX))

    for (i in 1:max_iter) {
      
      # Interaction penalties grow when hierarchy is violated
      penalties[colnames(AX)] <- int_penalties[colnames(AX)]

      # Hierarchical lasso
      set.seed(589)
      cvfit <- cv.glmnet(x = mat, y = Surv(df$time, df$status),
                         family = "cox", alpha = 1, penalty.factor = penalties,
                         nfolds = 10, foldid = foldid, cox.ties = "breslow")
      coefs        <- as.numeric(coef(cvfit, s = "lambda.min"))
      names(coefs) <- rownames(coef(cvfit, s = "lambda.min"))
      nonzero      <- names(coefs[coefs != 0])
      
      # Check hierarchy violations
      violations <- character(0)
      main <- nonzero[!grepl("A1", nonzero)]
      int  <- nonzero[grepl("A1:", nonzero)]
      for (j in int) {
        main_j <- sub("A1:", "", j)
        if (!(main_j %in% main)) violations <- c(violations, j)
      }

      # Converged: count +1 for each selected variable
      if (length(violations) == 0) {
        for (j in nonzero) {
          if (!j %in% names(n_selected)) n_selected[j] <- 0
          n_selected[j] <- n_selected[j] + 1
        }
        changed <- int_penalties[int_penalties != 1]
        if (length(changed) == 0) {
          cat(sprintf("Converged at %d iterations. No penalties changed.\n\n",
                      i))
        } else {
          cat(sprintf("Converged at %d iterations. Changed penalties:\n %s\n\n",
                      i, paste(names(changed), round(changed, 2), sep = "=",
                               collapse = "\n ")))
        }
        break
      }
      
      # No convergence: increase interaction penalty
      int_penalties[violations] <- int_penalties[violations] + step
      
      if (i == max_iter) {
        cat(sprintf("No convergence yet at %d iterations. Increase step size or
                    max iterations\n", max_iter))
      }
    }
  }
  
  # Keep variables selected in at least half of the imputed datasets
  stable_cols <- names(n_selected)[n_selected >= (length(imputed_dfs) / 2)]
  stable_vars <- unique(col_to_term[stable_cols])

  return(list(stable_vars = stable_vars, n_selected = n_selected,
                col_to_term = col_to_term))
}