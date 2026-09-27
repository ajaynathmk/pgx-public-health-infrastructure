# =============================================================================
# PGx — Correlation Plots Only
# Generates a feature correlogram and a gap vs. sample size correlation plot.
#
# REQUIRED PACKAGES:
#   install.packages(c("tidyverse", "data.table", "ggplot2", "ggcorrplot", "ggpubr"))
# =============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
  library(ggplot2)
  library(ggcorrplot) # For the correlation matrix
  library(ggpubr)     # For adding correlation stats to scatter plots
})

out_dir <- "cpic_evidence_gap_analysis"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# =============================================================================
# 1. LOAD & PREPARE DATA
# =============================================================================

cat("Loading and processing data...\n")

raw <- fread("Analysis/Dataset/Final_Annotated_Dataset_all_info_vep_12genes.tsv", 
             na.strings = c("NA", "NaN", "-", "", "nan", "None")) |>
  as_tibble() |>
  dplyr::filter(!grepl(",", Superpopulation_code, fixed = TRUE)) |>
  dplyr::mutate(
    # Convert categorical impact to ordinal integer
    IMPACT_int   = as.integer(factor(IMPACT, levels = c("MODIFIER","LOW","MODERATE","HIGH"))),
    # Ensure numeric types
    max_af_num   = suppressWarnings(as.numeric(MAX_AF)),
    polyphen_num = suppressWarnings(as.numeric(PolyPhen)),
    cpic_score   = suppressWarnings(as.numeric(CPIC_Score)),
    evidence_state = dplyr::case_when(
      CPIC_Feature == "Unspecified"                    ~ "Unspecified",
      !is.na(CPIC_Score)                               ~ "Observed",
      is.na(CPIC_Score) & CPIC_Feature != "Unspecified" ~ "Imputed",
      TRUE                                             ~ NA_character_
    )
  )

# =============================================================================
# PLOT 1: FEATURE CORRELATION MATRIX (CORRELOGRAM)
# =============================================================================

# Select numeric features for the matrix
cor_data <- raw |>
  dplyr::select(
    `CPIC Score` = cpic_score,
    `Max AF` = max_af_num,
    `PolyPhen Score` = polyphen_num,
    `Impact (Ordinal)` = IMPACT_int
  )

# Compute Spearman correlation matrix and p-values
# (Spearman is used because Impact is ordinal and AF/PolyPhen are typically skewed)
cor_matrix <- cor(cor_data, use = "pairwise.complete.obs", method = "spearman")
p_matrix   <- cor_pmat(cor_data, use = "pairwise.complete.obs", method = "spearman")

p_matrix_plot <- ggcorrplot(
  cor_matrix,
  method = "circle",
  type = "lower",
  p.mat = p_matrix,
  sig.level = 0.05,
  insig = "pch",             # Cross out non-significant correlations
  lab = TRUE,                # Display correlation coefficients
  lab_size = 4,
  colors = c("#D62728", "white", "#2CA02C"), # Red (negative) to Green (positive)
  title = "Spearman Correlation of Numeric PGx Features",
  ggtheme = theme_minimal(base_size = 12)
) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5))

ggsave(file.path(out_dir, "cor_01_feature_matrix.png"), 
       p_matrix_plot, width = 7, height = 7, dpi = 300, bg = "white")
cat("Saved: cor_01_feature_matrix.png\n")

# =============================================================================
# PLOT 2: CLINICAL GAP VS POPULATION SIZE (SCATTER)
# =============================================================================

# Compute the composition statistics needed for the Gap vs N correlation
gap_pop <- raw |>
  dplyr::filter(!is.na(evidence_state)) |>
  dplyr::group_by(Superpopulation_code) |>
  dplyr::summarise(
    n_total = dplyr::n(),
    n_unspecified = sum(evidence_state == "Unspecified"),
    gap_index = 100 * (n_unspecified / n_total),
    .groups = "drop"
  )

p_scatter <- ggplot(gap_pop, aes(x = n_total, y = gap_index)) +
  geom_smooth(method = "lm", colour = "grey70", linetype = "dashed", se = FALSE) +
  geom_point(aes(colour = Superpopulation_code), size = 4, alpha = 0.8) +
  scale_colour_manual(
    values = c(AFR = "#E63946", AMR = "#F4A261", EAS = "#2A9D8F", 
               EUR = "#457B9D", SAS = "#9B5DE5")
  ) +
  scale_x_continuous(labels = scales::comma) +
  # Add Spearman correlation coefficient and p-value to the plot automatically
  stat_cor(method = "spearman", label.x.npc = "left", label.y.npc = "bottom", size = 4) +
  labs(
    title = "Correlation: Evidence Gap vs. Population Sample Size",
    subtitle = "Does having more variant data correlate with a smaller structured clinical gap?",
    x = "Total Variants Observed (n_total)",
    y = "Mean Clinical Gap (% Unspecified)",
    colour = "Superpopulation"
  ) +
  theme_bw(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold")
  )

ggsave(file.path(out_dir, "cor_02_gap_vs_samplesize.png"), 
       p_scatter, width = 8, height = 6, dpi = 300, bg = "white")
cat("Saved: cor_02_gap_vs_samplesize.png\n")

cat("\n=== Correlation Plot Generation Complete ===\n")