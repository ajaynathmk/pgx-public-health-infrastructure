# install.packages("ggalluvial") # Run this line once if you don't have the package!
library(ggalluvial)

df <- read_tsv("output_imputed_col_sep.tsv")

# 1. Prepare data for the Alluvial Flow
alluvial_df <- df %>%
  filter(!is.na(PolyPhen) & PolyPhen != "NaN" & !is.na(`Superpopulation code`)) %>%
  filter(`Superpopulation code` %in% c("AFR", "AMR", "EAS", "EUR", "SAS")) %>%
  mutate(PolyPhen_clean = str_replace(PolyPhen, "\\(.*\\)", "")) %>%
  filter(PolyPhen_clean %in% c("benign", "possibly_damaging", "probably_damaging")) %>%
  
  # Count how many variants fall into each exact flow path
  count(Gene, `Superpopulation code`, PolyPhen_clean)

# 2. Plot the Alluvial Diagram
alluvial_plot <- ggplot(alluvial_df,
                        aes(y = n, axis1 = `Superpopulation code`, axis2 = PolyPhen_clean)) +
  
  # Draw the flowing rivers, colored by their ultimate impact
  geom_alluvium(aes(fill = PolyPhen_clean), width = 1/12, alpha = 0.7) +
  
  # Draw the blocks at each end
  geom_stratum(width = 1/4, fill = "grey80", color = "white") +
  
  # Add text labels on the blocks
  geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 3) +
  
  # Intuitive coloring: Blue/Grey for benign, Warm colors for damage
  scale_fill_manual(values = c("benign" = "#4A90E2", 
                               "possibly_damaging" = "#F5A623", 
                               "probably_damaging" = "#D0021B")) +
  
  facet_wrap(~ Gene, scales = "free_y", ncol = 4) +
  theme_minimal(base_size = 12) +
  theme(
    strip.background = element_rect(fill = "grey90", color = NA),
    strip.text = element_text(face = "bold"),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    panel.grid = element_blank(),
    legend.position = "bottom"
  ) +
  labs(
    title = "Variant Flow: From Population to Functional Impact",
    subtitle = "Block size and line thickness represent the total volume of variants",
    x = "Population Flowing into Impact Prediction",
    y = "Total Variant Count",
    fill = "PolyPhen Prediction"
  )

# Save as a high-resolution PNG
ggsave(
  filename = "variant_flow_plot.png",
  plot = alluvial_plot,
  width = 14,
  height = 10,
  units = "in",
  dpi = 300            # Production/publication quality resolution
)

print(alluvial_plot)