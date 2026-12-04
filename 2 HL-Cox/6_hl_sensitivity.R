#================================================#
#  Hierarchical Lasso (HL) bootstrap sensitivity #
#                  Section 2.5.1                 #
#================================================#

library(dplyr)
library(parallel)

hl_sensitivity <- function(imputed_dfs, n_boot = 1000, n_cores = 1) {

  imputed_dfs <- lapply(imputed_dfs, function(df) df %>% filter(time > 0))
  min_count   <- function(t) ceiling(t * length(imputed_dfs) - 1e-8)

  # Draw all bootstrap rows
  set.seed(42)
  strata <- interaction(imputed_dfs[[1]]$A, imputed_dfs[[1]]$disease_type,
            drop = TRUE)
  draws  <- lapply(seq_len(n_boot), function(b)
            unlist(lapply(split(seq_len(nrow(imputed_dfs[[1]])), strata),
            function(idx)
            idx[sample.int(length(idx), length(idx), replace = TRUE)]),
            use.names = FALSE))

  # One bootstrap replicate: per-column selection counts (NA if it failed)
  one_rep <- function(b) {
    boot_data <- lapply(imputed_dfs, function(df) {
      df_b           <- df[draws[[b]], , drop = FALSE]
      rownames(df_b) <- NULL
      df_b
    })
    tryCatch({
      log <- capture.output(
        s <- hl_var_selection(boot_data))
      list(n_selected    = s$n_selected,
           col_to_term   = s$col_to_term,
           not_converged = sum(grepl("No convergence", log)))
    }, error = function(e) NA)
  }

  # Run all replicates in parallel
  results <- mclapply(seq_len(n_boot), one_rep, mc.cores = n_cores)

  # Failed replicates
  ok     <- sapply(results, is.list)
  failed <- which(!ok)
  if (length(failed)) message(length(failed), " replicate(s) failed: ",
                              paste(failed, collapse = ", "))

  # Per replicate: in how many imputed dataset is each var selected
  terms       <- setdiff(unique(results[ok][[1]]$col_to_term), "A")
  term_counts <- t(sapply(results[ok], function(r) {
    sel <- r$n_selected
    sapply(terms, function(tm)
      max(0, sel[names(sel) %in% names(r$col_to_term)[r$col_to_term == tm]]))
  }))

  # % of replicates in which each var is retained, per threshold
  thresholds    <- c(0.3, 0.4, 0.5, 0.6, 0.7)
  pct           <- sapply(thresholds, function(t)
                   round(100 * colMeans(term_counts >= min_count(t)), 1))
  colnames(pct) <- paste0("Threshold ", round(100 * thresholds), "%")

  # Final results table
  table    <- data.frame(variable = terms, pct, check.names = FALSE,
                         row.names = NULL)
  sort_col <- which.min(abs(thresholds - 0.5))
  table    <- table[order(grepl(":", terms), -pct[, sort_col]), ]
  table    <- table[rowSums(table[, -1, drop = FALSE]) > 0, ]
  rownames(table) <- NULL

  not_conv <- sum(sapply(results[ok], `[[`, "not_converged"))

  list(table         = table,
       failed        = length(failed),
       not_converged = not_conv)
}