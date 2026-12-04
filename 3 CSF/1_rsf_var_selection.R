#=================================================#
# Random Survival Forest (RSF) variable selection #
#       Section 2.4 | Implementation step 2       #
#=================================================#

library(grf)
library(dplyr)

rsf_var_selection <- function(df, n_keep = NULL, verbose = TRUE) {
  
  set.seed(42)
  
  # Reformat data for CSF
  categories <- df %>% select(!where(is.numeric) & !"A") %>% colnames()
  for (cat in categories) {
    cat_col <- df[[cat]]
    lvls <- levels(df[[cat]])
    for (i in 1:length(lvls)) {
      col_name <- paste0(cat, "_", lvls[i])
      df[[col_name]] <- as.numeric(cat_col == lvls[i])
    }
  }
  df    <- df %>% filter(time > 0) %>% select(-any_of(c(categories)))
  
  X     <- as.matrix(df[, !colnames(df) %in% c("A", "status", "time")])
  rsf   <- survival_forest(X, df[["time"]], df[["status"]])
  
  vi    <- variable_importance(rsf)
  vi_df <- data.frame(variable = colnames(X), importance = vi,
                      rank = rank(-vi)) %>% arrange(desc(importance))

  if (verbose || is.null(n_keep)) {
    cat("RSF's variable importance ranking:\n\n")
    print(vi_df, row.names = FALSE)
  }
  if (is.null(n_keep)) {
    repeat {
      answer <- readline(sprintf("How many variables to keep? (1-%d): ",
                                 nrow(vi_df)))
      n_keep <- as.integer(answer)
      if (!is.na(n_keep) && n_keep >= 1 && n_keep <= nrow(vi_df)) break
      cat("Please enter a whole number between 1 and ", nrow(vi_df), ".\n",
          sep = "")
    } 
  }
  keep <- vi_df$variable[seq_len(n_keep)]
  
  return(list(selected_vars = X[ , keep, drop = FALSE], vi_ranking = vi_df))
}