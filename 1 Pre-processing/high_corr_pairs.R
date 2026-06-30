#=============================================#
# Check for highly correlated covariate pairs #
#                 Section 3.3                 #
#=============================================#

high_corr_pairs <- function(df, pearson_threshold = 0.7, eta_threshold = 0.14,
                            cramers_threshold = 0.5) {
  
  cat <- names(df)[sapply(df, is.factor)]
  cont <- setdiff(names(df), c(cat, "A", "time", "status"))
  
  # Pearson (continuous-continuous)
  pearson <- function() {
    if (length(cont) < 2) return(NULL)
    corr_matrix <- cor(df[, cont, drop = FALSE],
                       use = "pairwise.complete.obs")
    idx <- which(abs(corr_matrix) > pearson_threshold & upper.tri(corr_matrix),
                 arr.ind = TRUE)
    if (nrow(idx) == 0) return(NULL)
    data.frame(var1 = cont[idx[, 1]],
               var2 = cont[idx[, 2]],
               corr = round(corr_matrix[idx], 2),
               type = "Pearson")
  }
  
  # Eta-squared (continuous-categorical)
  eta <- function() {
    if (length(cont) < 1 || length(cat) < 1) return(NULL)
    pairs <- expand.grid(cont = cont, cat = cat, stringsAsFactors = FALSE)
    
    eta_sq   <- mapply(function(cont, cat) {
      
      cont_vars <- df[[cont]]; cat_vars <- df[[cat]]
      complete <- complete.cases(cont_vars, cat_vars)
      cont_vars <- cont_vars[complete]
      cat_vars <- cat_vars[complete]
      
      if (length(unique(cat_vars)) < 2) return(NA)
      ss_total <- sum((cont_vars - mean(cont_vars))^2)
      if (ss_total == 0) return(NA)
      
      group_means <- tapply(cont_vars, cat_vars, mean)
      group_sizes <- tapply(cont_vars, cat_vars, length)
      ss_between  <- sum(group_sizes * (group_means - mean(cont_vars))^2)
      ss_between / ss_total
    }, pairs$cont, pairs$cat)
      
    keep <- !is.na(eta_sq) & eta_sq > eta_threshold
    if (!any(keep)) return(NULL)
    data.frame(var1 = pairs$cont[keep],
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
    cat("Found no variables with correlation above the chosen thresholds.\n")
    return(NULL)
  }
  
  cat(sprintf("Found %d variable pair(s) with high correlation:\n\n",
              nrow(high_corr)))
  print(high_corr, row.names = FALSE)
  
  return(high_corr)
}