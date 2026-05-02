library(ggplot2)

SIZE_ORDER <- c("Tiny", "Small", "Intermediate", "Large", "Bulky")

WARM_PALETTE <- c(
  "Tiny"         = "#ffffd4",
  "Small"        = "#fed98e",
  "Intermediate" = "#fe9929",
  "Large"        = "#d95f0e",
  "Bulky"        = "#993404"
)

angle_df <- within(
  read.table("final_output/angles.tsv", sep = "\t", header = TRUE),
  {
    size_class <- factor(size_class, levels = SIZE_ORDER)
    angle      <- ((angle + 180) %% 360) - 180
  }
)

orientation_plot <- ggplot(angle_df, aes(x = angle, color = size_class)) +
  geom_density(size = 1.2, adjust = 1.2) +
  scale_color_manual(values = WARM_PALETTE) +
  scale_x_continuous(limits = c(-180, 180), breaks = seq(-180, 180, by = 50)) +
  labs(
    title = paste0("Tripeptide (XRX) in Helix (n = ", nrow(angle_df), ")"),
    x     = "Angle between adjacent C-alpha → Centroid vectors [°]",
    y     = "Norm. Freq. [A.U.]",
    color = NULL
  ) +
  theme_minimal(base_size = 14) +
  theme(
    panel.background   = element_rect(fill = "#bdbdbd", color = NA),
    plot.background    = element_rect(fill = "#bdbdbd", color = NA),
    panel.grid.major.x = element_line(color = "#dddddd", linetype = "dotted"),
    panel.grid.major.y = element_blank(),
    panel.grid.minor   = element_blank(),
    legend.position    = c(0.2, 0.8),
    legend.background  = element_rect(fill = "white", color = "black"),
    plot.title         = element_text(hjust = 0.5)
  )

ggsave("final_output/angle_plot.png", plot = orientation_plot, width = 10, height = 6, dpi = 300)
invisible(orientation_plot)
