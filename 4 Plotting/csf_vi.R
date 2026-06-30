#===============================================================#
# Causal Survival Forest (CSF) Variable Importance (VI) ranking #
#                    Section 4.2 | Figure 6                     #
#===============================================================#

library(dplyr)
library(ggplot2)

csf_vi <- function(df, vi_dfs, title) {
  
  labels <- c(
    age                     = "Age",
    bmi                     = "BMI",
    ejection_fraction       = "Ejection fraction",
    glomerular_filt_rate    = "Glomerular filtration rate",
    sex_F                   = "Female",
    sex_M                   = "Male",
    disease_type_0          = "Localised disease",
    disease_type_1          = "Lung or pleuropulmonary metastases",
    disease_type_2          = "Other metastases",
    tumour_volume_0         = "Tumour volume <200 mL",
    tumour_volume_1         = "Tumour volume ≥200 mL",
    prim_tum_site_0         = "Primary tumour site: axis",
    prim_tum_site_1         = "Primary tumour site: limb",
    prim_tum_tissue_type_0  = "Primary tumour tissue: bone",
    prim_tum_tissue_type_1  = "Primary tumour tissue: soft tissue",
    prim_tum_shape_0        = "Primary tumour shape: cylindrical",
    prim_tum_shape_1        = "Primary tumour shape: spherical",
    local_ext_0             = "No local extension",
    local_ext_1             = "Local extension towards other sites",
    loco_reg_ext_0          = "No loco-regional extension",
    loco_reg_ext_1          = "Loco-regional extension",
    lymph_node_involv_0     = "No regional lymph node involvement",
    lymph_node_involv_1     = "Regional lymph node involvement",
    pleural_effusion_0      = "No pleural effusion",
    pleural_effusion_1      = "Pleural effusion"
  )
  
  base_variable <- function(var) {
    vapply(var, function(x) {
      hits <- colnames(df)[startsWith(x, colnames(df))]
      if (length(hits) == 0) x else hits[which.max(nchar(hits))]
    }, character(1))
  }

  vi_dfs <- vi_dfs %>%
    mutate(horizon = factor(as.character(horizon)),
           base    = base_variable(as.character(variable)),
           label   = recode(as.character(variable), !!!labels,
                            .default = as.character(variable)))
  horizons <- levels(vi_dfs$horizon)
  h_first  <- horizons[1]
  h_last   <- horizons[length(horizons)]
  df_right <- vi_dfs %>% filter(horizon == h_last)
  n_vars   <- n_distinct(vi_dfs$variable)

  plot <- ggplot(vi_dfs,
                 aes(x = horizon, y = rank, group = variable, color = base)) +
    geom_segment(data = data.frame(rank = 1:n_vars),
                 aes(x = h_first, xend = h_last, y = rank, yend = rank),
                 inherit.aes = FALSE,
                 color = "grey90", linetype = "dotted", linewidth = 0.6) +
    geom_line(linewidth = 1.5) +
    geom_point(aes(size = importance)) +
    geom_text(data = df_right, aes(label = label, x = 3.5, color = base),
              size = 6, hjust = 0, show.legend = FALSE) +
    scale_y_reverse(breaks = 1:n_vars) +
    scale_size_continuous(range = c(5, 14)) +
    scale_color_manual(values = c("#000000", "#013F62", "#94B5D8", "#B06987",
                                  "#C79DAE", "#3D7A5F", "#C0D2A0", "#6B6B6B")) +
    coord_cartesian(clip = "off") +
    labs(title = title) +
    annotate("text", x = h_first, y = 0, hjust = 2.5, label = "Rank",
             fontface = "bold", size = 6) +
    {lapply(horizons, function(h)
      annotate("text", x = h, y = 0, label = paste0("h = ", as.numeric(h)/12),
               fontface = "bold", size = 6))} +
    theme_minimal(base_size = 24) +
    theme(plot.title      = element_text(face = "bold", hjust = 0.5,
                                         vjust = -1.5, size = 20),
          panel.grid      = element_blank(),
          axis.text.y     = element_text(face = "bold", color = "black"),
          axis.text.x     = element_blank(),
          axis.title      = element_blank(),
          legend.position = "none",
          plot.margin     = margin(l = 350, r = 350))
  
  ggsave("5 Results/csf_vi_ranking.png", plot = plot, width = 15, height = 10,
         units = "in", dpi = 300)
  
  return(plot)
}