#=============================================#
# Check for highly correlated covariate pairs #
#                 Section 3.3                 #
#=============================================#

high_corr_pairs <- function(df, pearson_threshold = 0.7, eta_threshold = 0.14,
                            cramers_threshold = 0.5) {
  
  cat <- names(df)[sapply(df, is.factor)]
  num <- setdiff(names(df), c(cat, "A", "time", "status"))
  
  # Pearson (numeric-numeric)
  pearson <- function() {
    if (length(num) < 2) return(NULL)
    corr_matrix <- cor(df[, num, drop = FALSE],
                       use = "pairwise.complete.obs")
    idx <- which(abs(corr_matrix) > pearson_threshold & upper.tri(corr_matrix),
                 arr.ind = TRUE)
    if (nrow(idx) == 0) return(NULL)
    data.frame(var1 = num[idx[, 1]],
               var2 = num[idx[, 2]],
               corr = round(corr_matrix[idx], 2),
               type = "Pearson")
  }
  
  # Eta-squared (numeric-categorical)
  eta <- function() {
    if (length(num) < 1 || length(cat) < 1) return(NULL)
    pairs <- expand.grid(num = num, cat = cat, stringsAsFactors = FALSE)
    
    eta_sq   <- mapply(function(num, cat) {
      
      num_vars <- df[[num]]; cat_vars <- df[[cat]]
      complete <- complete.cases(num_vars, cat_vars)
      num_vars <- num_vars[complete]
      cat_vars <- cat_vars[complete]
      
      if (length(unique(cat_vars)) < 2) return(NA)
      ss_total <- sum((num_vars - mean(num_vars))^2)
      if (ss_total == 0) return(NA)
      
      group_means <- tapply(num_vars, cat_vars, mean)
      group_sizes <- tapply(num_vars, cat_vars, length)
      ss_between  <- sum(group_sizes * (group_means - mean(num_vars))^2)
      ss_between / ss_total
    }, pairs$num, pairs$cat)
      
    keep <- !is.na(eta_sq) & eta_sq > eta_threshold
    if (!any(keep)) return(NULL)
    data.frame(var1 = pairs$num[keep],
               var2 = pairs$cat[keep],
               corr = round(eta_sq[keep], 2),
               type = "Eta-squared")
  }
  
  # Cramér's V (categorical-categorical)
  cramer <- function() {
    if (length(cat) < 2) return(NULL)
    pairs <- t(combn(cat, 2))
    
    cv <- mapply(function(cat1, cat2) {
      cat1_vars <- df[[cat1]]; cat2_vars <- df[[cat2]]
      complete  <- complete.cases(cat1_vars, cat2_vars)
      cat1_vars     <- cat1_vars[complete]
      cat2_vars     <- cat2_vars[complete]
      if (length(unique(cat1_vars)) < 2 || length(unique(cat2_vars)) < 2)
        return(NA)
      
      cont_table <- table(cat1_vars, cat2_vars)
      chi_sq     <- suppressWarnings(chisq.test(cont_table, correct = FALSE))
      min_dim    <- min(nrow(cont_table), ncol(cont_table)) - 1
      if (min_dim == 0) return(NA)
      
      as.numeric(sqrt(chi_sq$statistic / (sum(cont_table) * min_dim)))
    }, pairs[, 1], pairs[, 2])
    
    keep <- !is.na(cv) & cv > cramers_threshold
    if (!any(keep)) return(NULL)
    data.frame(var1 = pairs[keep, 1],
               var2 = pairs[keep, 2],
               corr = round(cv[keep], 2),
               type = "Cramér's V")
  }
  
  high_corr <- do.call(rbind, list(pearson(), eta(), cramer()))
  
  # Summary
  if (is.null(high_corr)) {
    cat("No highly correlated covariate pairs found.\n")
    return(NULL)
  }
  
  cat(sprintf("Found %d highly correlated covariate pairs:\n\n",
              nrow(high_corr)))
  print(high_corr, row.names = FALSE)
  return(high_corr)
}