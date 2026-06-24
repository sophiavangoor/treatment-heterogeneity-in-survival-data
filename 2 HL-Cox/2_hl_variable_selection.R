#============================================#
# Hierarchical lasso (HL) variable selection #
#    Section 2.3 | Implementation step 2     #
#============================================#

library(glmnet)
library(survival)
library(dplyr)

hl_variable_selection <- function(imputed_dfs, step = 0.1, max_iter = 250) {
  
  selection_count <- integer(0)
  
  for (m in seq_along(imputed_dfs)) {
    cat(sprintf("--- Imputed dataset %d / %d ---\n", m, length(imputed_dfs)))
    
    # Reformat data
    df          <- imputed_dfs[[m]] %>% filter(time > 0)
    X           <- colnames(df)[!colnames(df) %in% c("A", "status", "time")]
    num         <- X[sapply(df[X], is.numeric)]
    df[num]     <- lapply(df[num], function(x) as.numeric(scale(x)))
    formula     <- paste("~ A * (", paste(X, collapse = " + "), ")")
    full_matrix <- model.matrix(as.formula(formula), data = df)[, -1]
    AX          <- full_matrix[, grepl(":", colnames(full_matrix)),
                               drop = FALSE]
    
    # Penalty factor
    # Initially, main and interaction effects have penalty 1
    # Treatment has penalty 0
    penalties        <- rep(1, ncol(full_matrix))
    names(penalties) <- colnames(full_matrix)
    penalties["A1"]  <- 0
    int_penalties    <- setNames(rep(1, ncol(AX)), colnames(AX))
    
    for (i in 1:max_iter) {
      
      # Interaction penalties grow when hierarchy is violated
      penalties[colnames(AX)] <- int_penalties[colnames(AX)]
      
      # Hierarchical lasso
      set.seed(m)
      cvfit <- cv.glmnet(x = full_matrix, y = Surv(df$time, df$status),
                         family = "cox", alpha = 1, penalty.factor = penalties,
                         nfolds = 10, cox.ties = "breslow")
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
          if (!j %in% names(selection_count)) selection_count[j] <- 0
          selection_count[j] <- selection_count[j] + 1
        }
        changed <- int_penalties[int_penalties != 1]
        if (length(changed) == 0) {
          cat(sprintf("Converged at %d iterations. No penalties changed.\n\n",
                      i))
        } else {
          cat(sprintf("Converged at %d iterations. Penalties: %s\n\n",
                      i, paste(names(changed), round(changed, 2), sep = "=",
                               collapse = ", ")))
        }
        break
      }
      
      # No convergence: increase interaction penalty
      int_penalties[violations] <- int_penalties[violations] + step
      
      if (i %% 50 == 0) {
        cat(sprintf("No convergence yet at %d iterations \n", i))
      }
    }
  }
  
  print(selection_count)
  
  # Keep variables selected in at least half of the imputed datasets
  stable_vars <- names(selection_count)[selection_count >= (length(imputed_dfs) / 2)]
  stable_vars <- list(main = stable[!grepl(":", stable)],
                      int  = stable[grepl("A1:", stable)])
  return(stable_vars)
}

test <- hierarchical_lasso(imputed_dfs)
