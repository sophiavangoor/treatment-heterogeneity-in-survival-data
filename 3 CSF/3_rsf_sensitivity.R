#====================================================#
# Random Survival Forest (RSF) bootstrap sensitivity #
#                     Section 2.5                    #
#====================================================#

library(grf)
library(dplyr)

rsf_sensitivity <- function(df, n_boot = 1000, n_keep = 9:13) {

  df <- df %>% filter(time > 0)

  # Main analysis ranking
  cols <- rsf_var_selection(df, max(n_keep), verbose = F)$vi_ranking$variable

  # Draw all bootstrap rows
  set.seed(42)
  strata <- interaction(df$A, df$disease_type, drop = TRUE)
  draws  <- lapply(seq_len(n_boot), function(b)
            unlist(lapply(split(seq_len(nrow(df)), strata), function(idx)
            idx[sample.int(length(idx), length(idx), replace = TRUE)]),
            use.names = FALSE))

  # One bootstrap rep
  one_rep <- function(b) {
    df_b <- df[draws[[b]], , drop = FALSE]
    rownames(df_b) <- NULL
    tryCatch({
      vi_b <- rsf_var_selection(df_b, max(n_keep), verbose = FALSE)$vi_ranking
      match(cols, vi_b$variable)
    }, error = function(e) NA)
  }
  results <- lapply(seq_len(n_boot), one_rep)

  # Failed reps
  ok     <- sapply(results, function(r) length(r) == length(cols) && !anyNA(r))
  failed <- which(!ok)
  if (length(failed)) message(length(failed), " replicate(s) failed: ",
                              paste(failed, collapse = ", "))
  ranks  <- do.call(cbind, results[ok])

  # % of reps in which each column is among the top n_keep
  pct <- sapply(n_keep, function(k) round(100 * rowMeans(ranks <= k), 1))
  pct <- matrix(pct, nrow = p, dimnames = list(cols, paste("Top", n_keep)))

  table <- data.frame(variable    = cols,
                      rank_median = apply(ranks, 1, median),
                      pct, check.names = FALSE, row.names = NULL)
  table <- table[rowSums(pct) > 0, ]
  rownames(table) <- NULL

  list(table  = table,
       failed = length(failed))
}