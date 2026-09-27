library(dplyr)
library(ggplot2)
library(ggalluvial)

print("--- GENERATING NORMALIZED ALLUVIAL PLOT ---")

# 1. Load the cleaned data 
df <- read.csv("/Users/nishantthalwal/Desktop/DV/ENRICHED/Enriched.csv")



# 1. Normalize the data: Calculate proportions strictly WITHIN each gene
facet_norm_data <- df %>%
  # Get raw counts for every specific flow combination
  group_by(Gene, Superpopulation.code, CPIC_Feature) %>%
  summarise(Count = n(), .groups = 'drop') %>%
  
  # Group by Gene and convert counts to percentages (Total per gene = 100%)
  group_by(Gene) %>%
  mutate(Proportion = (Count / sum(Count)) * 100) %>%
  ungroup()

# 2. Generate the Plot
ggplot(facet_norm_data,
       aes(y = Proportion, 
           axis1 = Superpopulation.code, 
           axis2 = CPIC_Feature)) +
  
  # Draw the flowing ribbons
  geom_alluvium(aes(fill = CPIC_Feature), width = 1/4, alpha = 0.8, curve_type = "cubic") +
  
  # Draw the static blocks
  geom_stratum(width = 1/4, fill = "grey25", color = "white") +
  
  # Add text labels inside the blocks
  geom_text(stat = "stratum", aes(label = after_stat(stratum)), color = "white", size = 3, fontface="bold") +
  
  # Create the 3x4 grid! (Notice scales="free_y" is gone, all axes are locked 0-100)
  facet_wrap(~ Gene, ncol = 3) +
  
  # Standardize your clinical colors
  scale_fill_manual(values = c(
    "normal" = "#4daf4a",       
    "intermediate" = "#377eb8", 
    "poor" = "#e41a1c",         
    "rapid" = "#984ea3",        
    "ultrarapid" = "#ff7f00"    
  )) +
  
  # Clean up the axes
  scale_x_discrete(limits = c("Ancestry", "Phenotype"), expand = c(.05, .05)) +
  
  theme_bw() +
  theme(
    plot.title = element_text(size = 18, face = "bold"),
    strip.background = element_rect(fill = "grey90"),
    strip.text = element_text(face = "bold", size = 11),
    axis.text.x = element_text(size=10, face="bold"),
    axis.text.y = element_text(size=9, color="grey30"),
    panel.grid.major.x = element_blank(),
    legend.position = "bottom"
  ) +
  labs(
    title = "Relative Clinical Risk Profiles by Gene",
    subtitle = "Normalized variant flow from Ancestry to Phenotype (Each panel = 100% of that gene's data)",
    y = "Relative Proportion of Gene Variants (%)",
    fill = "CPIC Prediction"
  )