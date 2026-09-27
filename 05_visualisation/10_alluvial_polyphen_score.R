library(tidyverse)
library(ggalluvial)

# Load data
df <- read_tsv("output_imputed_col_sep.tsv")

# 1. Pipeline using the actual numeric PolyPhen_score column
alluvial_df <- df %>%
  # Filter out missing values for core variables
  filter(!is.na(PolyPhen_score) & !is.na(`Superpopulation code`)) %>%
  filter(`Superpopulation code` %in% c("AFR", "AMR", "EAS", "EUR", "SAS")) %>%
  
  # Apply official PolyPhen-2 continuous score cutoffs
  mutate(
    Real_PolyPhen_Class = case_when(
      PolyPhen_score >= 0.00 & PolyPhen_score <= 0.15 ~ "benign",
      PolyPhen_score >  0.15 & PolyPhen_score <  0.85 ~ "possibly_damaging",
      PolyPhen_score >= 0.85 & PolyPhen_score <= 1.00 ~ "probably_damaging",
      TRUE ~ "unknown"
    )
  ) %>%
  
  # Just in case there are any anomalous classifications outside 0-1
  filter(Real_PolyPhen_Class != "unknown") %>% 
  
  # Group and count the exact flow paths per Gene
  count(Gene, `Superpopulation code`, Real_PolyPhen_Class)

# 2. Plot the Alluvial Diagram
alluvial_plot <- ggplot(alluvial_df,
                        aes(y = n, axis1 = `Superpopulation code`, axis2 = Real_PolyPhen_Class)) +
  
  # Flowing bands colored by recalculated impact
  geom_alluvium(aes(fill = Real_PolyPhen_Class), width = 1/12, alpha = 0.7) +
  
  # Vertical blocks
  geom_stratum(width = 1/4, fill = "grey80", color = "white") +
  
  # Stratum text labels
  geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 3) +
  
  # Standardized palette mapping
  scale_fill_manual(
    values = c(
      "benign"            = "#4A90E2", 
      "possibly_damaging" = "#F5A623", 
      "probably_damaging" = "#D0021B"
    ),
    labels = c(
      "benign"            = "Benign (0.00 - 0.15)",
      "possibly_damaging" = "Possibly Damaging (0.15 - 0.85)",
      "probably_damaging" = "Probably Damaging (0.85 - 1.00)"
    )
  ) +
  
  # Dynamic vertical spacing allows small variant pools to scale visibility
  facet_wrap(~ Gene, scales = "free_y", ncol = 4) + 
  
  theme_minimal(base_size = 12) +
  theme(
    strip.background   = element_rect(fill = "grey90", color = NA),
    strip.text         = element_text(face = "bold"),
    axis.text.x        = element_blank(),
    axis.ticks.x       = element_blank(),
    panel.grid         = element_blank(),
    legend.position    = "bottom",
    legend.title       = element_text(face = "bold")
  ) +
  labs(
    title    = "Variant Flow: From Population to Recalculated Functional Impact",
    subtitle = "Classified strictly by scientific threshold cutoffs using raw PolyPhen scores",
    x        = "Population Flowing into Impact Prediction",
    y        = "Total Variant Volume",
    fill     = "PolyPhen-2 Thresholds"
  )

# Display plot in your environment window
print(alluvial_plot)

# 3. Export high-fidelity copy
ggsave(
  filename = "variant_flow_real_polyphen_thresholds.png",
  plot     = alluvial_plot,
  width    = 15, 
  height   = 11, 
  units    = "in",
  dpi      = 300
)