# Install if missing: install.packages(c("dplyr", "ggplot2", "ggalluvial", "purrr"))
library(dplyr)
library(purrr)
library(ggplot2)
library(ggalluvial)

# Load your dataset
df <- read.csv("/Users/nishantthalwal/Desktop/DV/ENRICHED/Enriched.csv")

# 1. Aggregate the variant counts
flow_data <- df %>%
  group_by(Gene, Superpopulation.code, CPIC_Feature) %>%
  summarise(Freq = n(), .groups = 'drop')

# 2. Generate the Alluvial Flow Plot
ggplot(flow_data, aes(y = Freq, axis1 = Superpopulation.code, axis2 = CPIC_Feature)) +
  
  # Draw the flowing ribbons, colored by phenotype
  geom_alluvium(aes(fill = CPIC_Feature), width = 1/4, alpha = 0.75) +
  
  # Draw the static grey blocks for the categories
  geom_stratum(width = 1/4, fill = "grey70", color = "white") +
  
  # Add text labels inside the blocks
  geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 3, color = "black") +
  
  # Create the grid, one panel per gene. 'free_y' is critical here!
  facet_wrap(~ Gene, scales = "free_y", ncol = 3) +
  
  # Standardize the CPIC colors
  scale_fill_manual(values = c(
    "normal" = "#4daf4a",       
    "intermediate" = "#377eb8", 
    "poor" = "#e41a1c",         
    "rapid" = "#984ea3",        
    "ultrarapid" = "#ff7f00"    
  )) +
  
  theme_minimal() +
  theme(
    plot.title = element_text(size = 16, face = "bold"),
    strip.background = element_rect(fill = "grey90"),
    strip.text = element_text(face = "bold", size = 10),
    axis.text.y = element_text(size = 8),
    axis.text.x = element_blank(),
    panel.grid.major.x = element_blank(),
    legend.position = "bottom"
  ) +
  labs(
    title = "Variant Flow: From Population to Clinical Phenotype",
    subtitle = "Block size and line thickness represent the total volume of variants per gene",
    y = "Total Variant Count",
    fill = "CPIC Prediction"
  )