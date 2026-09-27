# =============================================================================
# PGx Dataset — Superpopulation × CPIC Analysis & Mixed Correlation Matrix
# =============================================================================
# Association methods used:
#   Cramér's V  : categorical × categorical
#   Eta (η)     : categorical × numeric  (correlation ratio, range 0-1)
#   |Pearson r| : numeric × numeric      (absolute, for scale consistency)
#
# Variable selection rationale:
#   - CPIC_Score    : 62% missing; analysed only on complete subset
#   - CPIC_Feature  : complete; also encoded as ordered integer
#   - AF columns    : 59% missing; pairwise complete obs used
#   - SIFT          : 99% missing — excluded from correlation matrix
#   - PolyPhen: complete; PolyPhen_score paired with it
# =============================================================================

# --- 0. Dependencies ----------------------------------------------------------
required_pkgs <- c("data.table", "tidyverse", "ggplot2", "ggcorrplot",
                   "viridis", "scales", "RColorBrewer", "patchwork")

for (pkg in required_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
}

library(data.table)
library(tidyverse)
library(ggplot2)
library(ggcorrplot)
library(viridis)
library(scales)
library(patchwork)

# --- 1. Load Data -------------------------------------------------------------
# Adjust path to your actual file
df <- fread("Analysis/Dataset/Final_Annotated_Dataset_all_info_vep_12genes.tsv",
            na.strings = c("NA", "NaN", "-", "", "nan"))

cat(sprintf("Loaded: %d rows × %d columns\n", nrow(df), ncol(df)))

# --- 2. Clean & Factor --------------------------------------------------------
cpic_feature_levels <- c("poor", "intermediate", "normal",
                         "rapid", "ultrarapid", "Unspecified")
cpic_feature_int    <- c(1, 2, 3, 4, 5, NA)  # Unspecified → NA for numeric use

df <- df %>%
  filter(!grepl(",", Superpopulation_code)) %>%   # drop 44 ambiguous EUR,AFR rows
  mutate(
    Superpopulation_code = factor(Superpopulation_code,
                                  levels = c("AFR", "AMR", "EAS", "EUR", "SAS")),
    Gene         = factor(Gene),
    Sex          = factor(Sex),
    CPIC_Feature = factor(CPIC_Feature, levels = cpic_feature_levels),
    CPIC_Feature_int = cpic_feature_int[match(CPIC_Feature, cpic_feature_levels)],
    IMPACT       = factor(IMPACT, levels = c("MODIFIER", "LOW", "MODERATE", "HIGH")),
    IMPACT_int   = as.integer(IMPACT),
    PolyPhen = factor(PolyPhen,
                            levels = c("benign", "possibly_damaging", "probably_damaging"))
  )

superpop_colours <- c(
  AFR = "#E63946", AMR = "#F4A261", EAS = "#2A9D8F",
  EUR = "#457B9D", SAS = "#9B5DE5"
)

# =============================================================================
# SECTION A — SUPERPOPULATION × CPIC SCORE VISUALISATIONS
# =============================================================================

df_scored <- df %>% filter(!is.na(CPIC_Score))
cat(sprintf("Rows with CPIC_Score: %d (%.1f%%)\n",
            nrow(df_scored), 100 * nrow(df_scored) / nrow(df)))

# --- A1. Violin + Box: CPIC Score by Superpopulation -------------------------
p_violin <- ggplot(df_scored,
                   aes(x = Superpopulation_code, y = CPIC_Score,
                       fill = Superpopulation_code)) +
  geom_violin(alpha = 0.75, trim = FALSE, linewidth = 0.3) +
  geom_boxplot(width = 0.12, fill = "white", outlier.size = 0.4,
               outlier.alpha = 0.3, linewidth = 0.5) +
  stat_summary(fun = mean, geom = "point", shape = 18,
               size = 2.5, colour = "black") +
  scale_fill_manual(values = superpop_colours) +
  scale_y_continuous(breaks = seq(0, 4.5, 0.5)) +
  labs(title = "CPIC Score Distribution by Superpopulation",
       subtitle = sprintf("n = %d rows with non-missing CPIC_Score (diamond = mean)",
                          nrow(df_scored)),
       x = NULL, y = "CPIC Score") +
  theme_bw(base_size = 12) +
  theme(legend.position = "none",
        panel.grid.major.x = element_blank())

# --- A2. Stacked bar: CPIC_Feature proportion by Superpopulation --------------
feat_palette <- c(
  poor          = "#E63946",
  intermediate  = "#F4A261",
  normal        = "#2A9D8F",
  rapid         = "#457B9D",
  ultrarapid    = "#9B5DE5",
  Unspecified   = "#CCCCCC"
)

df_feat <- df %>%
  group_by(Superpopulation_code, CPIC_Feature) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(Superpopulation_code) %>%
  mutate(prop = n / sum(n))

p_stacked <- ggplot(df_feat,
                    aes(x = Superpopulation_code, y = prop, fill = CPIC_Feature)) +
  geom_bar(stat = "identity", position = "stack", width = 0.7) +
  scale_fill_manual(values = feat_palette) +
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  labs(title = "CPIC Feature Composition by Superpopulation",
       subtitle = "All 161,286 rows (post-filter)",
       x = NULL, y = "Proportion", fill = "CPIC Feature") +
  theme_bw(base_size = 12) +
  theme(panel.grid.major.x = element_blank())

# --- A3. Heatmap: Mean CPIC Score — Superpopulation × Gene -------------------
heat_df <- df_scored %>%
  group_by(Superpopulation_code, Gene) %>%
  summarise(mean_cpic = mean(CPIC_Score),
            n         = n(),
            .groups   = "drop")

p_heat <- ggplot(heat_df,
                 aes(x = Superpopulation_code, y = reorder(Gene, mean_cpic),
                     fill = mean_cpic)) +
  geom_tile(colour = "white", linewidth = 0.6) +
  geom_text(aes(label = sprintf("%.2f\n(n=%d)", mean_cpic, n)),
            size = 2.8, lineheight = 1.1) +
  scale_fill_viridis_c(option = "magma", direction = -1, name = "Mean\nCPIC Score") +
  labs(title = "Mean CPIC Score: Superpopulation × Gene",
       x = "Superpopulation", y = NULL) +
  theme_bw(base_size = 12) +
  theme(panel.grid = element_blank())

# --- A4. Faceted box: CPIC Score per gene, coloured by Superpopulation -------
# Exclude genes with < 20 scored rows in any superpop for readability
gene_keep <- df_scored %>%
  count(Gene, Superpopulation_code) %>%
  group_by(Gene) %>%
  summarise(min_n = min(n)) %>%
  filter(min_n >= 10) %>%
  pull(Gene)

p_facet <- df_scored %>%
  filter(Gene %in% gene_keep) %>%
  ggplot(aes(x = Superpopulation_code, y = CPIC_Score,
             fill = Superpopulation_code)) +
  geom_boxplot(outlier.size = 0.3, outlier.alpha = 0.3,
               linewidth = 0.4, alpha = 0.85) +
  facet_wrap(~Gene, scales = "free_y", ncol = 4) +
  scale_fill_manual(values = superpop_colours) +
  labs(title = "CPIC Score by Superpopulation — Gene-Stratified",
       x = NULL, y = "CPIC Score") +
  theme_bw(base_size = 10) +
  theme(axis.text.x  = element_text(angle = 45, hjust = 1, size = 8),
        legend.position = "none",
        strip.background = element_rect(fill = "#f0f0f0"))

# --- A5. Grouped bar: CPIC Feature (excl. Unspecified) — absolute counts ----
p_grouped <- df %>%
  filter(CPIC_Feature != "Unspecified") %>%
  ggplot(aes(x = CPIC_Feature, fill = Superpopulation_code)) +
  geom_bar(position = "dodge") +
  scale_fill_manual(values = superpop_colours) +
  scale_y_continuous(labels = label_comma()) +
  labs(title = "CPIC Feature Counts by Superpopulation (Unspecified Excluded)",
       x = "CPIC Feature", y = "Count", fill = "Superpopulation") +
  theme_bw(base_size = 12) +
  theme(panel.grid.major.x = element_blank())

# =============================================================================
# SECTION B — MIXED ASSOCIATION / CORRELATION MATRIX
# =============================================================================
# All measures scaled 0–1 for a unified heatmap:
#   Cramér's V  : already 0–1
#   Eta (η)     : sqrt(SS_between / SS_total), range 0–1
#   |Pearson r| : absolute value, 0–1
# =============================================================================

# --- Helper functions ---------------------------------------------------------

cramers_v <- function(x, y) {
  ok  <- !is.na(x) & !is.na(y)
  if (sum(ok) < 10) return(NA_real_)
  tbl  <- table(x[ok], y[ok])
  chi2 <- suppressWarnings(chisq.test(tbl, correct = FALSE)$statistic)
  n    <- sum(tbl)
  k    <- min(nrow(tbl), ncol(tbl))
  if (k <= 1) return(NA_real_)
  as.numeric(sqrt(chi2 / (n * (k - 1))))
}

eta_corr <- function(cat_var, num_var) {
  ok <- !is.na(cat_var) & !is.na(num_var)
  if (sum(ok) < 10) return(NA_real_)
  x <- as.character(cat_var[ok])
  y <- num_var[ok]
  grand_mean  <- mean(y)
  ss_between  <- sum(tapply(y, x, function(v) length(v) * (mean(v) - grand_mean)^2))
  ss_total    <- sum((y - grand_mean)^2)
  if (ss_total == 0) return(NA_real_)
  sqrt(ss_between / ss_total)
}

pearson_abs <- function(x, y) {
  abs(cor(x, y, use = "pairwise.complete.obs", method = "pearson"))
}

# --- Variable sets for the matrix --------------------------------------------
#   cat_vars  : pure categorical (Cramér's V with each other)
#   num_vars  : numeric (Pearson with each other)
#   Mixed pairs use Eta

cat_vars <- c("Superpopulation_code", "Gene", "CPIC_Feature",
              "Sex", "IMPACT", "PolyPhen")

num_vars <- c("CPIC_Score", "CPIC_Feature_int",
              "AF", "AFR_AF", "AMR_AF", "EAS_AF", "EUR_AF", "SAS_AF",
              "PolyPhen_score", "IMPACT_int")

# Readable axis labels
var_labels <- c(
  Superpopulation_code = "Superpopulation",
  Gene                 = "Gene",
  CPIC_Feature         = "CPIC Feature",
  Sex                  = "Sex",
  IMPACT               = "VEP Impact",
  PolyPhen       = "PolyPhen Class",
  CPIC_Score           = "CPIC Score",
  CPIC_Feature_int     = "CPIC Feature (ord.)",
  AF                   = "Allele Freq (1KG)",
  AFR_AF               = "AF — AFR",
  AMR_AF               = "AF — AMR",
  EAS_AF               = "AF — EAS",
  EUR_AF               = "AF — EUR",
  SAS_AF               = "AF — SAS",
  PolyPhen_score       = "PolyPhen Score",
  IMPACT_int           = "VEP Impact (ord.)"
)

all_vars  <- c(cat_vars, num_vars)
n_v       <- length(all_vars)
cor_mat   <- matrix(NA_real_, n_v, n_v,
                    dimnames = list(all_vars, all_vars))
diag(cor_mat) <- 1.0

cat("Computing mixed association matrix — this may take ~1–2 min on 161k rows...\n")

for (i in seq_len(n_v)) {
  for (j in seq_len(n_v)) {
    if (i == j) next
    if (!is.na(cor_mat[i, j])) next   # already filled by symmetry
    
    v1 <- all_vars[i]; v2 <- all_vars[j]
    x  <- df[[v1]];    y  <- df[[v2]]
    i_cat <- v1 %in% cat_vars
    j_cat <- v2 %in% cat_vars
    
    val <- if (i_cat  && j_cat)  cramers_v(x, y)      else
      if (!i_cat && !j_cat) pearson_abs(x, y)   else
        if (i_cat)            eta_corr(x, y)       else
          eta_corr(y, x)
    
    cor_mat[i, j] <- val
    cor_mat[j, i] <- val
  }
}

# Rename for plot
rownames(cor_mat) <- var_labels[rownames(cor_mat)]
colnames(cor_mat) <- var_labels[colnames(cor_mat)]

# Add method annotation as subtitle
method_note <- paste(
  "Cramér's V (cat–cat) |",
  "Eta / correlation ratio (cat–num) |",
  "|Pearson r| (num–num)",
  "\nAll measures range 0–1; higher = stronger association"
)

p_corrmat <- ggcorrplot(
  cor_mat,
  type        = "lower",
  lab         = TRUE,
  lab_size    = 3,
  tl.cex      = 9,
  colors      = c("#FFFFFF", "#74ADD1", "#313695"),
  outline.col = "grey85",
  title       = "Mixed Association Matrix — PGx Dataset",
  ggtheme     = theme_bw(base_size = 11)
) +
  labs(subtitle = method_note,
       fill = "Association\nStrength") +
  theme(
    axis.text.x  = element_text(angle = 45, hjust = 1),
    plot.subtitle = element_text(size = 8, colour = "grey40")
  )

# =============================================================================
# SECTION C — SAVE ALL PLOTS TO A DIRECTORY
# =============================================================================

# Define and create the output directory
out_dir <- "pgx_results"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

plots <- list(
  "01_cpic_score_violin_superpop.png"    = list(p = p_violin,  w = 8,  h = 5.5),
  "02_cpic_feature_stacked_superpop.png" = list(p = p_stacked, w = 9,  h = 5.5),
  "03_cpic_heatmap_superpop_gene.png"    = list(p = p_heat,    w = 8,  h = 6.5),
  "04_cpic_score_gene_facet.png"         = list(p = p_facet,   w = 14, h = 10),
  "05_cpic_feature_grouped_bar.png"      = list(p = p_grouped, w = 10, h = 5.5),
  "06_mixed_association_matrix.png"      = list(p = p_corrmat, w = 12, h = 11)
)

for (fname in names(plots)) {
  # Prepend the directory path using file.path()
  save_path <- file.path(out_dir, fname)
  
  ggsave(save_path,
         plot   = plots[[fname]]$p,
         width  = plots[[fname]]$w,
         height = plots[[fname]]$h,
         dpi    = 300,
         bg     = "white")
  cat(sprintf("Saved: %s\n", save_path))
}

# =============================================================================
# SECTION D — QUICK SUMMARY TABLE: Mean CPIC Score by Superpopulation
# =============================================================================

summary_tbl <- df_scored %>%
  group_by(Superpopulation_code) %>%
  summarise(
    n              = n(),
    mean_cpic      = round(mean(CPIC_Score), 3),
    median_cpic    = round(median(CPIC_Score), 3),
    sd_cpic        = round(sd(CPIC_Score), 3),
    pct_poor       = round(100 * mean(CPIC_Feature == "poor",        na.rm = TRUE), 1),
    pct_intermed   = round(100 * mean(CPIC_Feature == "intermediate", na.rm = TRUE), 1),
    pct_normal     = round(100 * mean(CPIC_Feature == "normal",      na.rm = TRUE), 1),
    pct_rapid      = round(100 * mean(CPIC_Feature == "rapid",       na.rm = TRUE), 1),
    pct_ultrarapid = round(100 * mean(CPIC_Feature == "ultrarapid",  na.rm = TRUE), 1),
    .groups = "drop"
  )

cat("\n=== CPIC Summary by Superpopulation ===\n")
print(as.data.frame(summary_tbl))

# Save the CSV to the new folder as well
csv_path <- file.path(out_dir, "cpic_summary_by_superpop.csv")
write.csv(summary_tbl, csv_path, row.names = FALSE)
cat(sprintf("Summary table saved: %s\n", csv_path))

# --- Kruskal-Wallis test (non-parametric; CPIC_Score is 0–4.5 ordinal-ish) --
kw <- kruskal.test(CPIC_Score ~ Superpopulation_code, data = df_scored)
cat(sprintf("\nKruskal-Wallis test — CPIC_Score ~ Superpopulation:\n  H = %.2f, df = %d, p = %.2e\n",
            kw$statistic, kw$parameter, kw$p.value))

# Pairwise Wilcoxon (Bonferroni-corrected)
pw <- pairwise.wilcox.test(df_scored$CPIC_Score,
                           df_scored$Superpopulation_code,
                           p.adjust.method = "bonferroni")
cat("\nPairwise Wilcoxon (Bonferroni-corrected) p-values:\n")
print(pw$p.value)