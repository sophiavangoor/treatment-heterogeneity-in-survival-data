#==============================================================#
# Conditional Average Treatment Effect (CATE) trajectories for #
#          Hierarchical Lasso-regularized Cox (HL-Cox)         #
#                                                              #
#                    Section 4.1 | Figure 5                    #
#==============================================================#

library(ggplot2)
library(dplyr)

cox_trajectories <- function(df, cox_fit, imputed_dfs, stable_vars, horizon,
                             n_boot = 1000) {
  
  # Create a moderate variable profile
  mod_vars <- df %>%
              summarise(across(where(is.numeric), ~ median(., na.rm = TRUE)),
                across(where(is.factor), ~ names(sort(table(.),
                decreasing = TRUE))[1])) %>%
              mutate(A = factor("1", levels = levels(df$A)),
                across(where(is.character), as.factor))
  
  # Create 4 individuals with moderate variables except:
  # - Local Extension towards other sites (LE)
  # - Regional lymph node involvement (RLN)
  new_patients <- bind_rows(
                    mod_vars,
                    mod_vars %>% mutate(local_ext = factor(1),
                                        lymph_node = factor(1)),
                    mod_vars %>% mutate(local_ext = factor(1)),
                    mod_vars %>% mutate(lymph_node = factor(1))) %>%
                  mutate(across(where(is.factor), ~
                    factor(.,levels = levels(df[[cur_column()]]))))
  
  survival_curves <- cox_cates(cox_fit, imputed_dfs, stable_vars, horizon,
                               new_patients)$survival_curves
  cates <- survival_curves %>%
    arrange(patient, time) %>%
    group_by(patient) %>%
    mutate(diff = S1 - S0,
           dt = c(0, diff(time)),
           cate = cumsum(diff * dt),
           time_years = time / 12,
           label = case_when(
             patient == 1 ~ "LE = 0, RLN = 0",
             patient == 2 ~ "LE = 1, RLN = 1",
             patient == 3 ~ "LE = 1, RLN = 0",
             patient == 4 ~ "LE = 0, RLN = 1")) %>%
    filter(time_years <= 5) %>%
    ungroup()
  
  # 95% CIs
  traj_ci <- bootstrap_ci(imputed_dfs, stable_vars, horizon, n_boot,
                          traj_df = new_patients)$trajectories
  cates <- left_join(cates, traj_ci, by = c("patient", "time"))
    
  fig <- ggplot(cates, aes(x = time_years, y = cate, color = label), linewidth = 2) +
    geom_line(aes(y = cate_lo), linewidth = 1, linetype = "dotted",
              show.legend = FALSE) +
    geom_line(aes(y = cate_hi), linewidth = 1, linetype = "dotted",
              show.legend = FALSE) +
    geom_line(linewidth = 2) +
    scale_color_manual(values = c("LE = 0, RLN = 0" = "#C5DDA6",
                                  "LE = 1, RLN = 1" = "#A2306A",
                                  "LE = 1, RLN = 0" = "#A9C3EC",
                                  "LE = 0, RLN = 1" = "#27509C")) +
    labs(title = "HL-Cox | Event-Free Survival (EFS)",
         x     = "Horizon h in years",
         y     = "CATE (RMST difference at h) in months",
         color = "Patient") +
    theme_minimal(base_size = 24) +
    guides(color = guide_legend(nrow = 2, byrow = TRUE)) +
    theme(panel.grid.minor = element_blank(),
          legend.position = "bottom",
          plot.title = element_text(hjust = 0.5, face = "bold"),
          legend.key.width = unit(1.5, "cm"))
  
  ggsave("5 Results/cox_trajectories.png", plot = fig, width = 15, height = 10,
         units = "in", dpi = 300)
  
  return(fig)
}