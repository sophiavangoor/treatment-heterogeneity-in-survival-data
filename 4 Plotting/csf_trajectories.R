#==========================================================#
# Conditional Average Treatment Effect (CATE) trajectories #
#             for Causal Survival Forest (CSF)             #
#                  Section 4.2 | Figure 9                  #
#==========================================================#

library(dplyr)
library(ggplot2)
library(grf)

csf_trajectories <- function(df, stable_vars, horizon) {
  
  # Create a moderate variable profile
  mod_vars <- df %>%
    summarise(across(where(is.numeric), ~ median(., na.rm = TRUE)),
              across(where(is.factor), ~ names(sort(table(.),
                                                    decreasing = TRUE))[1])) %>%
    mutate(A = factor("1", levels = levels(df$A)),
           across(where(is.character), as.factor))
  
  # Create 4 individuals with moderate variables except for BMI
  bmi_median <- function(lower, upper) {
    median(df$bmi[df$bmi >= lower & df$bmi < upper], na.rm = TRUE)
  }
  new_patients <- bind_rows(
    mod_vars %>% mutate(bmi = bmi_median(0, 18.5)),
    mod_vars %>% mutate(bmi = bmi_median(18.5, 25)),
    mod_vars %>% mutate(bmi = bmi_median(25, 30)),
    mod_vars %>% mutate(bmi = bmi_median(30, Inf)))  %>%
    mutate(across(where(is.factor),
                  ~ factor(., levels = levels(df[[cur_column()]]))))

  # Reformat data for CSF
  categories <- new_patients %>%
    select(!where(is.numeric) & !"A") %>% colnames()
  for (cat in categories) {
    cat_col <- new_patients[[cat]]
    lvls    <- levels(df[[cat]])
    for (i in seq_along(lvls)) {
      col_name <- paste0(cat, "_", lvls[i])
      new_patients[[col_name]] <- as.numeric(cat_col == lvls[i])
    }
  }
  new_patients <- new_patients %>% select(-any_of(categories))

  # Make new predictions at every h
  cates <- lapply(seq(0.2, horizon / 12, by = 0.1), function(h) {
    csf_h <- fit_csf(df, stable_vars, h * 12)$csf
    p     <- predict(csf_h, new_patients[, colnames(stable_vars)])
    data.frame(h     = h,
               label = c("16.3 (Underweight)", "21.3 (Healthy weight)",
                         "26.9 (Overweight)", "34.5 (Obese)"),
               cates = p$predictions)}) %>%
    bind_rows() %>%
    mutate(label = factor(label, levels = c("16.3 (Underweight)",
                                            "21.3 (Healthy weight)",
                                            "26.9 (Overweight)",
                                            "34.5 (Obese)")))
  
  fig <- ggplot(cates, aes(x = h, y = cates, color = label)) +
    geom_line(linewidth = 2) +
    scale_color_manual(values = c("16.3 (Underweight)"    = "#013F62",
                                  "21.3 (Healthy weight)" = "#CFE0A6",
                                  "26.9 (Overweight)"     = "#94B5D8",
                                  "34.5 (Obese)"          = "#B06987")) +
    labs(title  = "CSF | Event-Free Survival (EFS)",
         x      = "Horizon h in years",
         y      = "CATE (RMST difference at h) in months",
         color  = "BMI, kg/m²") +
    theme_minimal(base_size = 24) +
    theme(legend.position  = "bottom",
          panel.grid.minor = element_blank(),
          plot.title       = element_text(size = 32, hjust = 0.5,
                                          face = "bold"))
  
  ggsave("5 Results/csf_trajectories.png", plot = fig, width = 15, height = 10,
         units = "in", dpi = 300)
  
  return(fig)
}