#========================================================#
# Conditional Average Treatment Effect (CATE) histograms #
#               Section 4 | Figure 3+4+7+8               #
#========================================================#

library(ggplot2)
library(dplyr)
library(patchwork)

cate_hist <- function(cate_df, method, outcome) {

  single_cate_hist <- function(panel) {
    
    horizon <- panel$horizon[1]
    ate     <- panel$ate[1]
    lo      <- panel$ate_lo[1]
    hi      <- panel$ate_hi[1]
    
    h_title <- paste0(round(horizon / 12, 0), " ",
                      if (horizon == 12) "year" else "years")
    
    ggplot(panel, aes(x = cates)) +
      annotate("rect", xmin = lo, xmax = hi, ymin = -Inf, ymax = Inf,
                fill = "#E6E6E6") +
      geom_histogram(aes(y = after_stat(count)), binwidth = 2, fill = "#94B5D8",
                     color = "#E6E6E6") +
      coord_cartesian(xlim = c(-8, 30), ylim = c(0, 640)) +
      geom_vline(xintercept = 0, colour = "#B06987", linewidth = 1,
                 linetype = 2) +
      geom_vline(xintercept = ate, colour = "black", linewidth = 1.2) +
      annotate("label", x = ate, y = 320,
               label = paste0(round(ate, 0), " ",
                              if (round(ate, 0) == 1) "month" else "months"),
               size = 7, fontface = "bold", fill = "white",
               label.padding = unit(0.5, "lines")) +
      labs(title = h_title,
           x = sprintf("CATE (RMST difference at %s) in months", h_title),
           y = "Number of patients") +
      theme_minimal(base_size = 24) +
      theme(panel.grid.minor = element_blank(),
            plot.title = element_text(hjust = 0.5, face = "bold"))
  }
  
  panels <- cate_df %>%
    arrange(horizon) %>%
    group_by(horizon) %>%
    group_split() %>%
    lapply(single_cate_hist)

  plot <- wrap_plots(panels, nrow = 1) +
    plot_annotation(title = sprintf("%s | %s",
                             if (method == "cox") "HL-Cox"
                             else if (method == "csf") "CSF",
                             if (outcome == "efs") "Event-Free Survival (EFS)"
                             else if (outcome == "os") "Overall Survival (OS)"),
                    theme = theme(plot.title = element_text(size = 32,
                                  face = "bold", hjust = 0.52)))

  save <- sprintf("5 Results/%s_%s_cate_hist.png", method, outcome)
  ggsave(save, plot = plot, width = 30, height = 10, units = "in", dpi = 300)
  
  return(plot)
}