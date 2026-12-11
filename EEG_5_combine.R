rm(list = ls())
library(ggplot2)
library(ggpubr) # Install if you don't have it: install.packages("patchwork")

# setwd("path/to/repo") # Run from repository root

# Load the saved plots
plt_erp <- readRDS("figs/ERP_target_C3C4_p2norm_new.rds")
levels(plt_erp$data$type) <- c("Neutral\nExpected", "Neutral\nUnexpected", "Mirative\nExpected", "Mirative\nUnexpected")
plt_point <- readRDS("figs/N400_ptp_P2_point_target_C3C4.rds")
levels(plt_points$data$type) <- c("Neutral\nExpected", "Neutral\nUnexpected", "Mirative\nExpected", "Mirative\nUnexpected")


# Combine them side-by-side using patchwork
combined_plot <- ggarrange(plt_erp, plt_point, ncol=2, widths = c(18, 12),
                           align = "h", labels = c("A", "B"))
print(combined_plot)

# Save the final multi-panel figure
ggsave("figs/Figure_1_Combined_C3C4_clean.png", plot = combined_plot, 
       height = 13.6, width = 34, units = "cm", dpi = 300, bg = "white")
