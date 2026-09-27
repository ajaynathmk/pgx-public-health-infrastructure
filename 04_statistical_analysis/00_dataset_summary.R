# =============================================================================
# PGx — Correlation Plots Only (Robust to High Missingness)
# =============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
  library(ggplot2)
  library(ggcorrplot) 
  library(ggpubr)     
})

out_dir <- "cpic_evidence_gap_analysis"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

cat("Loading and processing data...\n")

raw <- fread("Analysis/Dataset/Final_Annotated_Dataset_all_info_vep_12genes.tsv", 
             na.strings = c("NA", "NaN", "-", "", "nan", "None")) |>
  as_tibble() |>
  dplyr::filter(!grepl(",", Superpopulation_code, fixed = TRUE)) |>
  dplyr::mutate(
    IMPACT_int   = as.integer(factor(IMPACT, levels = c("MODIFIER","LOW","MODERATE","HIGH"))),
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
# SAFE CORRELATION CALCULATION FUNCTION
# Handles <2 overlapping observations and suppresses Spearman tie warnings
# =============================================================================

safe_cor <- function(df, method = "spearman") {
  n_cols <- ncol(df)
  c_names <- colnames(df)
  
  # Initialize empty matrices
  cor_mat <- matrix(0, n_cols, n_cols, dimnames = list(c_names, c_names))
  p_mat   <- matrix(1, n_cols, n_cols, dimnames = list(c_names, c_names))
  diag(cor_mat) <- 1
  diag(p_mat)   <- 0
  
  for (i in 1:(n_cols - 1)) {
    for (j in (i + 1):n_cols) {
      # Count complete pairs
      valid_idx <- complete.cases(df[[i]], df[[j]])
      n_valid <- sum(valid_idx)
      
      if (n_valid > 2) {
        # exact=FALSE prevents the "ties" warning
        res <- suppressWarnings(
          cor.test(df[[i]], df[[j]], method = method, exact = FALSE)
        )
        cor_mat[i, j] <- cor_mat[j, i] <- res$estimate
        p_mat[i, j]   <- p_mat[j, i]   <- res$p.value
      } else {
        # If not enough data, leave as 0 correlation, p=1 (insignificant)
        cor_mat[i, j] <- cor_mat[j, i] <- 0
        p_mat[i, j]   <- p_mat[j, i]   <- 1
      }
    }
  }
  list(cor = cor_mat, p = p_mat)
}

# =============================================================================
# PLOT 1: FEATURE CORRELATION MATRIX (CORRELOGRAM)
# =============================================================================

cor_data <- raw |>
  dplyr::select(
    `CPIC Score` = cpic_score,
    `Max AF` = max_af_num,
    `PolyPhen Score` = polyphen_num,
    `Impact (Ordinal)` = IMPACT_int
  )

# Calculate matrices safely
cor_results <- safe_cor(cor_data, method = "spearman")

p_matrix_plot <- ggcorrplot(
  cor_results$cor,
  method = "circle",
  type = "lower",
  p.mat = cor_results$p,
  sig.level = 0.05,
  insig = "pch",             # Cross out non-significant/empty correlations
  lab = TRUE,                
  lab_size = 4,
  colors = c("#D62728", "white", "#2CA02C"), 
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
  stat_cor(
    method = "spearman", 
    label.x.npc = "left", 
    label.y.npc = "bottom", 
    size = 4,
    cor.coef.name = "rho"
  ) +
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