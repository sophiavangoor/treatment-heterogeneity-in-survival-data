#========================#
#   Kaplan-Meier curves  #
# Section 3.2 | Figure 2 #
#========================#

library(survival)
library(ggsurvfit)
library(ggplot2)
library(dplyr)

kaplan_meier <- function(df, title) {
  
  df$A <- factor(ifelse(df$A == 0, "VIDE", "VDC/IE"),
                 levels = c("VIDE", "VDC/IE"))
  
  km <- survfit2(Surv(time, status) ~ A, data = df) %>%
   ggsurvfit(linewidth = 2) +
   add_confidence_interval() +
   scale_color_manual(values = c("VIDE" = "#94B5D8", "VDC/IE" = "#B06987")) +
   scale_fill_manual(values = c("VIDE"= "#94B5D8", "VDC/IE" = "#B06987")) +
   labs(title = title,
        x = "Years since randomisation",
        y = "Survival probability") +
   coord_cartesian(ylim = c(0, 1), xlim=c(0,5*12), expand = TRUE) +
   scale_x_continuous(breaks = seq(0, (5*12), 12),
                      labels = c("0", "1", "2", "3", "4", "5")) +
   theme_minimal(base_size = 30) +
   theme(panel.grid.minor = element_blank(),
         plot.title = element_text(face = "bold", hjust = 0.5),
         legend.position = "top", legend.key.width = unit(2, "cm"),
         legend.key.height = unit(1, "cm"),
         axis.title.x = element_text(margin = margin(t = 25))) +
   add_risktable(risktable_stats = "({n.event})\ \ \ \ \ \ {n.risk}",
                 stats_label = "Number at risk",
                 hjust = 0.85, size = 10, risktable_height = 0.15,
                 theme = list(theme_risktable_default(),
                              theme(plot.title =
                                     element_text(face = "bold", size = 30,
                                      margin = margin(l = 10, t = 25, b = 10)),
                                    axis.text.y.left =
                                      element_text(size = 30,
                                       margin = margin(r = 15)))))
  
  ggsave("5 Results/kaplan_meier.png", plot = km, width = 15, height = 15,
         units = "in", dpi = 300)
  
  return(km)
}