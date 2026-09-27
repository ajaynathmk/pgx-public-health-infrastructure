library(tidyverse)
library(ggalluvial)

# Load data
df <- read_tsv("output_imputed_col_sep.tsv")

# 1. Prepare data using the complete PolyPhen_class column
alluvial_df <- df %>%
  # Filter out missing Superpopulation codes (PolyPhen_class has 0 missing!)
  filter(!is.na(`Superpopulation code`)) %>%
  filter(`Superpopulation code` %in% c("AFR", "AMR", "EAS", "EUR", "SAS")) %>%
  
  # Count how many variants fall into each exact flow path
  count(Gene, `Superpopulation code`, PolyPhen_class)

# 2. Plot the Alluvial Diagram
alluvial_plot <- ggplot(alluvial_df,
                        aes(y = n, axis1 = `Superpopulation code`, axis2 = PolyPhen_class)) +
  
  # Draw the flowing rivers, colored by their ultimate impact
  geom_alluvium(aes(fill = PolyPhen_class), width = 1/12, alpha = 0.7) +
  
  # Draw the blocks at each end
  geom_stratum(width = 1/4, fill = "grey80", color = "white") +
  
  # Add text labels on the blocks
  geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 3) +
  
  # Intuitive coloring: Blue for benign, Warm colors for damage
  scale_fill_manual(values = c("benign" = "#4A90E2", 
                               "possibly_damaging" = "#F5A623", 
                               "probably_damaging" = "#D0021B")) +
  
  # Facet by gene. 
  # Note: dynamic scales might make thin 'damaging' flows visible next to massive 'benign' flows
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
    fill = "PolyPhen Class"
  )

# Print to your R session
print(alluvial_plot)

# 3. Save the Plot
# Adjust height dynamically depending on how many genes you have in your file!
ggsave(
  filename = "variant_flow_by_polyPhen_class.png",
  plot = alluvial_plot,
  width = 15,          # Generous width for 4 columns
  height = 11,         # Adjust up if you have many rows of genes
  units = "in",
  dpi = 300            # Keeps text sharp
)