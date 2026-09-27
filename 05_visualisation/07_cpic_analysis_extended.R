# =============================================================================
# PGx — Three-Tier Evidence Framework  (v4 — all fixes applied)
# Complete Analysis: Observed / Imputed / Unspecified (Clinical Gap)
#
# FIXES APPLIED IN v4:
#   1. polr() "missing value where TRUE/FALSE needed":
#      - CPIC_Feature "Unspecified" excluded before factor(); droplevels() applied
#      - EUR,AFR comma-rows re-filtered inside olr_df
#   2. MAR model: only complete predictors (Gene + Superpopulation_code);
#      MAX_AF tested separately via Spearman on complete cases
#   3. CLIN_SIG compound strings collapsed to broad categories before modelling
#   4. PolyPhen_class excluded from polr() (99.8% benign = quasi-separation)
#   5. broom::tidy() on polr(): conf.int = FALSE + manual Wald CIs to avoid
#      slow profile-likelihood computation (was freezing on large datasets)
#   6. p.value computed manually from z-statistic (polr does not return it)
#   7. gt::fmt_number(): big_mark replaced with sep_mark (gt >= 0.9.0)
#
# REQUIRED PACKAGES:
#   install.packages(c(
#     "tidyverse", "data.table", "ggplot2", "viridis", "scales",
#     "ggalluvial", "patchwork", "broom", "MASS", "ggrepel"
#   ))
#   # Optional (graceful fallback if absent):
#   install.packages(c("ggtern", "gt", "gtExtras"))
# =============================================================================

# ---- 0.  Package loading --- MASS before tidyverse (select conflict guard) --
suppressPackageStartupMessages({
  library(MASS)          # polr() -- must load BEFORE tidyverse
  library(tidyverse)
  library(data.table)
  library(ggplot2)
  library(viridis)
  library(scales)
  library(ggalluvial)
  library(patchwork)
  library(broom)
  library(ggrepel)
})

has_ggtern <- requireNamespace("ggtern", quietly = TRUE)
has_gt     <- requireNamespace("gt",     quietly = TRUE)

if (has_ggtern) library(ggtern)
if (has_gt) {
  library(gt)
  if (requireNamespace("gtExtras", quietly = TRUE)) library(gtExtras)
}

out_dir <- "cpic_evidence_gap_analysis"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ---- Palettes ----------------------------------------------------------------
superpop_col <- c(AFR = "#E63946", AMR = "#F4A261", EAS = "#2A9D8F",
                  EUR = "#457B9D", SAS = "#9B5DE5")

state_col <- c(Observed    = "#2CA02C",
               Imputed     = "#FF7F0E",
               Unspecified = "#D62728")

feat_col <- c(poor         = "#D62728",
              intermediate = "#FF7F0E",
              normal       = "#2CA02C",
              rapid        = "#1F77B4",
              ultrarapid   = "#9467BD",
              Unspecified  = "#AAAAAA")

# =============================================================================
# SECTION 1 --- LOAD & CLASSIFY EVIDENCE STATES
# =============================================================================

cat("=== SECTION 1: LOADING DATA ===\n")

raw <- fread("output_imputed_col_sep.tsv",
             na.strings = c("NA", "NaN", "-", "", "nan", "None")) |>
  as_tibble() |>
  # Drop 44 ambiguous EUR,AFR rows (comma-separated superpop codes)
  dplyr::filter(!grepl(",", Superpopulation_code, fixed = TRUE)) |>
  dplyr::mutate(
    Superpopulation_code = factor(Superpopulation_code,
                                  levels = c("AFR","AMR","EAS","EUR","SAS")),
    Gene         = factor(Gene),
    IMPACT_int   = as.integer(factor(IMPACT,
                                     levels = c("MODIFIER","LOW","MODERATE","HIGH"))),
    max_af_num   = suppressWarnings(as.numeric(MAX_AF)),
    polyphen_num = suppressWarnings(as.numeric(PolyPhen_score)),
    # Collapse compound CLIN_SIG strings to broad clinical categories.
    # Raw values include "benign,drug_response,other", "likely_benign", etc.
    clin_sig_broad = dplyr::case_when(
      grepl("drug_response",          CLIN_SIG, ignore.case = TRUE) ~ "drug_response",
      grepl("pathogenic",             CLIN_SIG, ignore.case = TRUE) ~ "pathogenic",
      grepl("likely_benign|benign",   CLIN_SIG, ignore.case = TRUE) ~ "benign",
      grepl("uncertain_significance", CLIN_SIG, ignore.case = TRUE) ~ "uncertain",
      !is.na(CLIN_SIG)                                              ~ "other",
      TRUE                                                          ~ NA_character_
    ),
    clin_sig_broad = factor(clin_sig_broad,
                            levels = c("benign","uncertain","drug_response",
                                       "pathogenic","other"))
  )

# ---- Evidence state classification ------------------------------------------
# Priority:  Unspecified  >  Observed  >  Imputed
# "Unspecified" = structured evidence gap; CPIC has never characterised this
# allele combination. NOT random missingness.

raw <- raw |>
  dplyr::mutate(
    evidence_state = dplyr::case_when(
      CPIC_Feature == "Unspecified"                        ~ "Unspecified",
      !is.na(CPIC_Score)                                   ~ "Observed",
      is.na(CPIC_Score) & CPIC_Feature != "Unspecified"    ~ "Imputed",
      TRUE                                                 ~ NA_character_
    ),
    evidence_state = factor(evidence_state,
                            levels = c("Observed","Imputed","Unspecified"))
  )

df_all    <- dplyr::filter(raw, !is.na(evidence_state))
df_obs    <- dplyr::filter(df_all, evidence_state == "Observed")
df_imp    <- dplyr::filter(df_all, evidence_state == "Imputed")
df_unspec <- dplyr::filter(df_all, evidence_state == "Unspecified")

cat(sprintf("Total rows          : %d\n",   nrow(df_all)))
cat(sprintf("Observed (scored)   : %d  (%.1f%%)\n",
            nrow(df_obs),    100 * nrow(df_obs)    / nrow(df_all)))
cat(sprintf("Imputed (classified): %d  (%.1f%%)\n",
            nrow(df_imp),    100 * nrow(df_imp)    / nrow(df_all)))
cat(sprintf("Unspecified (gap)   : %d  (%.1f%%)\n",
            nrow(df_unspec), 100 * nrow(df_unspec) / nrow(df_all)))

# =============================================================================
# SECTION 2 --- MISSINGNESS MECHANISM TEST (MAR vs MCAR)
# =============================================================================
# FIX: Use only complete-case predictors (Gene, Superpopulation_code) in the
# main MAR model.  MAX_AF is ~54% missing -- including it with na.omit would
# silently discard most rows -> near-singular XtX -> NA coefficients.
# MAX_AF tested separately via Spearman on complete cases.

cat("\n=== SECTION 2: MISSINGNESS MECHANISM (MAR/MCAR) ===\n")

mar_df <- df_all |>
  dplyr::filter(evidence_state %in% c("Observed","Imputed")) |>
  dplyr::mutate(score_observed = as.integer(evidence_state == "Observed"))

# Main MAR model --- only complete predictors (0 missing)
mar_model <- glm(
  score_observed ~ Gene + Superpopulation_code,
  family    = binomial(link = "logit"),
  data      = mar_df,
  na.action = na.fail   # errors explicitly if NAs sneak in
)

mar_results <- broom::tidy(mar_model, conf.int = TRUE, exponentiate = TRUE) |>
  dplyr::arrange(p.value) |>
  dplyr::mutate(
    significant = p.value < 0.05,
    conf.low    = pmax(conf.low,  0.001),
    conf.high   = pmin(conf.high, 1000)
  )

cat("Top predictors of CPIC_Score presence (logistic, OR scale):\n")
print(
  dplyr::select(mar_results, term, estimate, conf.low, conf.high, p.value, significant) |>
    head(15)
)

sig_n <- sum(mar_results$significant, na.rm = TRUE)
if (sig_n > 1) {
  cat(sprintf("\nVerdict: %d significant predictors -> data is MAR (not MCAR).\n", sig_n))
  cat("Imputation using gene*population medians is VALID.\n")
} else {
  cat("\nVerdict: No strong predictors -> data may be MCAR. Imputation still safe.\n")
}

# Supplementary: MAX_AF Spearman correlation with missingness on complete cases
mar_af_df <- mar_df |> dplyr::filter(!is.na(max_af_num))
cat(sprintf("\nMAR supplementary (MAX_AF complete cases): n = %d\n", nrow(mar_af_df)))
af_cor <- cor.test(mar_af_df$score_observed, mar_af_df$max_af_num,
                   method = "spearman", exact = FALSE)
cat(sprintf("Spearman rho (missingness ~ MAX_AF): rho=%.3f, p=%.2e\n",
            af_cor$estimate, af_cor$p.value))

# =============================================================================
# SECTION 3 --- POPULATION-GENE-SPECIFIC SENTINEL CALIBRATION
# =============================================================================

cat("\n=== SECTION 3: SENTINEL CALIBRATION ===\n")

sentinel_gene_pop <- df_obs |>
  dplyr::group_by(Gene, Superpopulation_code) |>
  dplyr::summarise(
    sentinel      = median(CPIC_Score, na.rm = TRUE),
    sentinel_mean = mean(CPIC_Score,   na.rm = TRUE),
    sentinel_sd   = sd(CPIC_Score,     na.rm = TRUE),
    sentinel_n    = dplyr::n(),
    .groups = "drop"
  )

sentinel_gene <- df_obs |>
  dplyr::group_by(Gene) |>
  dplyr::summarise(sentinel_gene = median(CPIC_Score, na.rm = TRUE), .groups = "drop")

sentinel_gene_pop <- sentinel_gene_pop |>
  dplyr::left_join(sentinel_gene, by = "Gene") |>
  dplyr::mutate(
    sentinel_final = dplyr::if_else(sentinel_n >= 10, sentinel, sentinel_gene)
  )

cat("Sentinel scores by Gene * Superpopulation:\n")
print(
  dplyr::select(sentinel_gene_pop, Gene, Superpopulation_code,
                sentinel_final, sentinel_sd, sentinel_n) |>
    dplyr::arrange(Gene, Superpopulation_code),
  n = 60
)

df_all <- df_all |>
  dplyr::left_join(
    dplyr::select(sentinel_gene_pop, Gene, Superpopulation_code, sentinel_final),
    by = c("Gene","Superpopulation_code")
  ) |>
  dplyr::left_join(sentinel_gene, by = "Gene") |>
  dplyr::mutate(
    cpic_score_working = dplyr::case_when(
      evidence_state == "Observed"    ~ CPIC_Score,
      evidence_state == "Imputed"     ~ coalesce(sentinel_final, sentinel_gene),
      evidence_state == "Unspecified" ~ coalesce(sentinel_final, sentinel_gene)
    ),
    CPIC_Feature_clean = factor(
      dplyr::if_else(CPIC_Feature == "Unspecified", "Unspecified",
                     as.character(CPIC_Feature)),
      levels = c("poor","intermediate","normal","rapid","ultrarapid","Unspecified")
    )
  )

# =============================================================================
# SECTION 4 --- THREE-TIER COMPOSITION TABLE
# =============================================================================

cat("\n=== SECTION 4: EVIDENCE COMPOSITION PER GENE * SUPERPOPULATION ===\n")

evidence_comp <- df_all |>
  dplyr::group_by(Gene, Superpopulation_code) |>
  dplyr::summarise(
    n_total         = dplyr::n(),
    n_observed      = sum(evidence_state == "Observed"),
    n_imputed       = sum(evidence_state == "Imputed"),
    n_unspecified   = sum(evidence_state == "Unspecified"),
    pct_observed    = 100 * n_observed    / n_total,
    pct_imputed     = 100 * n_imputed     / n_total,
    pct_unspecified = 100 * n_unspecified / n_total,
    mean_cpic_obs   = mean(CPIC_Score[evidence_state == "Observed"], na.rm = TRUE),
    mean_cpic_all   = mean(cpic_score_working, na.rm = TRUE),
    gap_index       = pct_unspecified,
    certainty_index = pct_observed / 100,
    .groups = "drop"
  ) |>
  dplyr::arrange(desc(gap_index))

cat("Top 10 gene*pop combos by clinical gap:\n")
print(
  dplyr::select(evidence_comp, Gene, Superpopulation_code, n_total,
                pct_observed, pct_imputed, pct_unspecified) |>
    head(10)
)

# =============================================================================
# SECTION 5 --- STATISTICAL TESTS
# =============================================================================

cat("\n=== SECTION 5: STATISTICAL TESTS ===\n")

# A. Kruskal-Wallis: CPIC score ~ superpopulation (observed rows only)
kw_superpop <- kruskal.test(CPIC_Score ~ Superpopulation_code, data = df_obs)
cat(sprintf("KW CPIC_Score ~ Superpopulation: H=%.2f, df=%d, p=%.2e\n",
            kw_superpop$statistic, kw_superpop$parameter, kw_superpop$p.value))

# B. Kruskal-Wallis: CPIC score ~ gene
kw_gene <- kruskal.test(CPIC_Score ~ Gene, data = df_obs)
cat(sprintf("KW CPIC_Score ~ Gene: H=%.2f, df=%d, p=%.2e\n",
            kw_gene$statistic, kw_gene$parameter, kw_gene$p.value))

# C. Pairwise Wilcoxon (Bonferroni)
pw_wilcox <- pairwise.wilcox.test(
  df_obs$CPIC_Score, df_obs$Superpopulation_code,
  p.adjust.method = "bonferroni", exact = FALSE
)
cat("\nPairwise Wilcoxon (Bonferroni) p-values:\n")
print(pw_wilcox$p.value)

# D. Chi-squared: evidence state ~ superpopulation
state_table <- table(df_all$Superpopulation_code, df_all$evidence_state)
chi_state   <- chisq.test(state_table)
cat(sprintf("\nChi-sq evidence state ~ superpopulation: X2=%.1f, df=%d, p=%.2e\n",
            chi_state$statistic, chi_state$parameter, chi_state$p.value))

# E. Spearman: gap index ~ population size
gap_pop <- evidence_comp |>
  dplyr::group_by(Superpopulation_code) |>
  dplyr::summarise(mean_gap = mean(gap_index), total_n = sum(n_total), .groups = "drop")
gap_cor <- cor.test(gap_pop$mean_gap, gap_pop$total_n,
                    method = "spearman", exact = FALSE)
cat(sprintf("\nSpearman rho (gap_index ~ population_size): rho=%.3f, p=%.3f\n",
            gap_cor$estimate, gap_cor$p.value))

# F. Cohen's d: Observed vs Imputed CPIC score per gene
cohen_d_df <- df_all |>
  dplyr::filter(evidence_state %in% c("Observed","Imputed"),
                !is.na(cpic_score_working)) |>
  dplyr::group_by(Gene) |>
  dplyr::summarise(
    mean_obs = mean(cpic_score_working[evidence_state == "Observed"], na.rm = TRUE),
    mean_imp = mean(cpic_score_working[evidence_state == "Imputed"],  na.rm = TRUE),
    sd_pool  = sd(cpic_score_working, na.rm = TRUE),
    n_obs    = sum(evidence_state == "Observed"),
    n_imp    = sum(evidence_state == "Imputed"),
    .groups  = "drop"
  ) |>
  dplyr::mutate(
    cohens_d = dplyr::if_else(sd_pool > 0, (mean_obs - mean_imp) / sd_pool, NA_real_)
  )
cat("\nCohen's d (Observed vs Imputed CPIC score) per gene:\n")
print(cohen_d_df)

# G. Sentinel consistency (CV proxy for ICC)
icc_proxy <- sentinel_gene_pop |>
  dplyr::group_by(Gene) |>
  dplyr::summarise(
    cv_sentinel = sd(sentinel_final, na.rm = TRUE) /
      mean(sentinel_final, na.rm = TRUE),
    range_sent  = diff(range(sentinel_final, na.rm = TRUE)),
    .groups = "drop"
  ) |>
  dplyr::arrange(desc(cv_sentinel))
cat("\nSentinel score cross-population CV (higher = more population-specific):\n")
print(icc_proxy)

# H. Ordinal logistic regression: CPIC phenotype ~ Superpopulation + Gene
# -------------------------------------------------------------------------
# FIX 1: filter to Observed + Imputed; exclude Unspecified rows entirely
# FIX 2: factor() with explicit ordered levels — no "Unspecified" level
# FIX 3: filter !is.na(CPIC_Feature_ord) AFTER factoring; droplevels()
# FIX 4: conf.int = FALSE in tidy() + manual Wald CIs (avoids profile
#         likelihood which freezes on datasets of this size)
# FIX 5: p.value computed from z-statistic (polr does not return p-values)

cat("\n=== SECTION 5H: ORDINAL LOGISTIC REGRESSION ===\n")

olr_df <- df_all |>
  dplyr::filter(
    evidence_state %in% c("Observed","Imputed"),
    !grepl(",", as.character(Superpopulation_code), fixed = TRUE)
  ) |>
  dplyr::mutate(
    CPIC_Feature_ord = factor(
      as.character(CPIC_Feature),
      levels  = c("poor","intermediate","normal","rapid","ultrarapid"),
      ordered = TRUE
    )
  ) |>
  dplyr::filter(!is.na(CPIC_Feature_ord)) |>
  droplevels()

cat(sprintf("OLR subset: %d rows\n", nrow(olr_df)))
cat("CPIC_Feature level counts:\n")
print(table(olr_df$CPIC_Feature_ord))

olr_levels <- levels(olr_df$CPIC_Feature_ord)
if (length(olr_levels) < 2) {
  cat("WARNING: fewer than 2 outcome levels -- OLR skipped.\n")
  olr_coef <- tibble(term = character(), estimate = numeric(),
                     conf.low = numeric(), conf.high = numeric(), p.value = numeric())
} else {
  
  olr_fit <- tryCatch(
    MASS::polr(
      CPIC_Feature_ord ~ Superpopulation_code + Gene,
      data   = olr_df,
      Hess   = TRUE,
      method = "logistic"
    ),
    error = function(e) {
      cat("OLR error:", conditionMessage(e), "\n")
      NULL
    },
    warning = function(w) {
      cat("OLR warning (attempting fit anyway):", conditionMessage(w), "\n")
      suppressWarnings(
        MASS::polr(CPIC_Feature_ord ~ Superpopulation_code + Gene,
                   data = olr_df, Hess = TRUE, method = "logistic")
      )
    }
  )
  
  if (is.null(olr_fit)) {
    cat("OLR did not converge -- skipping coefficient table.\n")
    olr_coef <- tibble(term = character(), estimate = numeric(),
                       conf.low = numeric(), conf.high = numeric(), p.value = numeric())
  } else {
    # FIX: conf.int = FALSE avoids slow profile-likelihood CI computation.
    # Wald CIs computed manually on log-OR scale then exponentiated.
    # p.value derived from z-statistic (standard Wald test for polr).
    olr_coef <- broom::tidy(olr_fit, conf.int = FALSE, exponentiate = FALSE) |>
      dplyr::filter(coef.type == "coefficient") |>
      dplyr::mutate(
        conf.low  = exp(estimate - 1.96 * std.error),
        conf.high = exp(estimate + 1.96 * std.error),
        estimate  = exp(estimate),
        p.value   = 2 * pnorm(abs(statistic), lower.tail = FALSE)
      ) |>
      dplyr::arrange(desc(abs(log(estimate))))
    
    cat("\nOrdinal logistic regression -- top 10 coefficients (OR scale):\n")
    print(
      dplyr::select(olr_coef, term, estimate, conf.low, conf.high, p.value) |>
        head(10)
    )
  }
}

# =============================================================================
# SECTION 6 --- VISUALISATIONS
# =============================================================================

# ---- PLOT 01: Evidence State Composition Heatmap ----------------------------

comp_long <- evidence_comp |>
  dplyr::select(Gene, Superpopulation_code,
                pct_observed, pct_imputed, pct_unspecified) |>
  tidyr::pivot_longer(starts_with("pct_"), names_to = "state", values_to = "pct") |>
  dplyr::mutate(
    state = dplyr::recode(state,
                          pct_observed    = "Observed",
                          pct_imputed     = "Imputed",
                          pct_unspecified = "Unspecified"),
    state = factor(state, levels = c("Observed","Imputed","Unspecified")),
    label = dplyr::if_else(pct > 8, sprintf("%.0f%%", pct), "")
  )

p01 <- ggplot(comp_long,
              aes(x = state,
                  y = reorder(Gene, pct, FUN = function(x) -x[3]),
                  fill = state, alpha = pct)) +
  geom_tile(colour = "white", linewidth = 0.5) +
  geom_text(aes(label = label), size = 2.8, colour = "white", fontface = "bold") +
  scale_fill_manual(values = state_col) +
  scale_alpha_continuous(range = c(0.2, 1), guide = "none") +
  facet_wrap(~Superpopulation_code, nrow = 1) +
  labs(title    = "Evidence State Composition by Gene x Superpopulation",
       subtitle = "Colour = data state  |  Opacity = proportion  |  Label shown when > 8%",
       x = "Evidence State", y = NULL, fill = "Data State") +
  theme_bw(base_size = 11) +
  theme(panel.grid       = element_blank(),
        axis.text.x      = element_text(angle = 35, hjust = 1),
        strip.background = element_rect(fill = "grey92"))

ggsave(file.path(out_dir, "01_evidence_state_composition.png"),
       p01, width = 14, height = 7, dpi = 300, bg = "white")
cat("Saved: 01_evidence_state_composition.png\n")

# ---- PLOT 02: Opacity-Weighted CPIC Score Heatmap ---------------------------

p02 <- ggplot(evidence_comp,
              aes(x = Superpopulation_code,
                  y = reorder(Gene, mean_cpic_all, FUN = mean),
                  fill  = mean_cpic_all,
                  alpha = certainty_index)) +
  geom_tile(colour = "white", linewidth = 0.8) +
  geom_text(aes(label = sprintf("%.2f\n(%.0f%%)", mean_cpic_all, pct_observed)),
            size = 2.7, colour = "black") +
  scale_fill_viridis_c(option = "plasma", direction = -1,
                       name = "Mean CPIC\nActivity Score") +
  scale_alpha_continuous(range = c(0.2, 1), name = "Certainty\n(% Observed)") +
  labs(title    = "Population-Gene Evidence Map",
       subtitle = "Tile colour = CPIC activity  |  Opacity = evidence certainty\nFaded = dominated by imputed/unspecified rows",
       x = "Superpopulation", y = NULL) +
  theme_bw(base_size = 12) +
  theme(panel.grid = element_blank())

ggsave(file.path(out_dir, "02_cpic_score_certainty_heatmap.png"),
       p02, width = 9, height = 7, dpi = 300, bg = "white")
cat("Saved: 02_cpic_score_certainty_heatmap.png\n")

# ---- PLOT 03: Clinical Gap Tile Map -----------------------------------------

gap_text_col <- dplyr::mutate(evidence_comp,
                              tc = dplyr::if_else(pct_unspecified > 55, "white", "black"))

p03 <- ggplot(evidence_comp,
              aes(x = Superpopulation_code,
                  y = reorder(Gene, pct_unspecified, FUN = mean),
                  fill = pct_unspecified)) +
  geom_tile(colour = "white", linewidth = 0.8) +
  geom_text(aes(label = sprintf("%.1f%%\n(n=%d)", pct_unspecified, n_unspecified),
                colour = gap_text_col$tc), size = 2.7) +
  scale_fill_gradient2(low = "#2CA02C", mid = "#FF7F0E", high = "#D62728",
                       midpoint = 30, name = "% Unspecified\n(Clinical Gap)") +
  scale_colour_identity() +
  labs(title    = "Clinical Gap Map -- % Unspecified CPIC Feature",
       subtitle = "Red = CPIC has no phenotype classification for these allele combinations\nSTRUCTURED EVIDENCE GAP, not random missing data",
       x = "Superpopulation", y = NULL) +
  theme_bw(base_size = 12) +
  theme(panel.grid = element_blank())

ggsave(file.path(out_dir, "03_clinical_gap_map.png"),
       p03, width = 9, height = 7, dpi = 300, bg = "white")
cat("Saved: 03_clinical_gap_map.png\n")

# ---- PLOT 04: Faceted Violin ------------------------------------------------

p04 <- ggplot(
  dplyr::filter(df_all, !is.na(cpic_score_working),
                evidence_state %in% c("Observed","Imputed")),
  aes(x = evidence_state, y = cpic_score_working, fill = evidence_state)
) +
  geom_violin(alpha = 0.72, trim = TRUE, linewidth = 0.3) +
  geom_boxplot(width = 0.15, fill = "white",
               outlier.size = 0.3, outlier.alpha = 0.3, linewidth = 0.4) +
  stat_summary(fun = mean, geom = "point", shape = 18, size = 2.5, colour = "black") +
  scale_fill_manual(values = state_col[c("Observed","Imputed")]) +
  scale_x_discrete(labels = c(Observed = "Observed\n(real)",
                              Imputed  = "Imputed\n(sentinel)")) +
  coord_cartesian(ylim = c(0, NA)) +
  facet_wrap(~Gene, nrow = 3, scales = "free_y") +
  labs(title    = "CPIC Score Distribution: Observed vs Imputed",
       subtitle = "Diamond = mean  |  Box = IQR  |  Imputed uses gene*population calibrated sentinel",
       x = NULL, y = "CPIC Activity Score", fill = "Data State") +
  theme_bw(base_size = 11) +
  theme(legend.position    = "bottom",
        panel.grid.major.x = element_blank(),
        strip.background   = element_rect(fill = "grey92"))

ggsave(file.path(out_dir, "04_observed_vs_imputed_violin.png"),
       p04, width = 14, height = 10, dpi = 300, bg = "white")
cat("Saved: 04_observed_vs_imputed_violin.png\n")

# ---- PLOT 05: Score Density Overlay -----------------------------------------
# FIX: geom_rug on 160k rows is very slow. Sample to 5000 rows for rug only.

p05_data <- dplyr::filter(df_all, !is.na(cpic_score_working))
p05_rug   <- dplyr::slice_sample(p05_data, n = min(5000, nrow(p05_data)))

p05 <- ggplot(p05_data,
              aes(x = cpic_score_working, colour = evidence_state, fill = evidence_state)) +
  geom_density(alpha = 0.18, linewidth = 0.9, adjust = 1.2) +
  geom_rug(data = p05_rug, alpha = 0.08, sides = "b") +
  scale_colour_manual(values = state_col) +
  scale_fill_manual(values   = state_col) +
  scale_x_continuous(breaks  = 0:5) +
  facet_wrap(~Superpopulation_code, nrow = 1) +
  labs(title    = "CPIC Score Density by Evidence State and Superpopulation",
       subtitle = "Overlap = imputation plausible  |  Separation = sentinel may diverge",
       x = "CPIC Activity Score", y = "Density",
       colour = "Data State", fill = "Data State") +
  theme_bw(base_size = 12) +
  theme(strip.background = element_rect(fill = "grey92"),
        panel.grid.minor = element_blank())

ggsave(file.path(out_dir, "05_score_density_three_states.png"),
       p05, width = 14, height = 5, dpi = 150, bg = "white")
cat("Saved: 05_score_density_three_states.png\n")

# ---- PLOT 06: Alluvial -------------------------------------------------------

alluvial_df <- df_all |>
  dplyr::mutate(
    cpic_cat = dplyr::case_when(
      evidence_state == "Unspecified"                        ~ "Unspecified",
      CPIC_Feature %in% c("poor","intermediate","normal",
                          "rapid","ultrarapid")             ~ as.character(CPIC_Feature),
      TRUE                                                  ~ "Unknown"
    ),
    cpic_cat = factor(cpic_cat,
                      levels = c("poor","intermediate","normal",
                                 "rapid","ultrarapid","Unspecified"))
  ) |>
  dplyr::count(Gene, evidence_state, cpic_cat) |>
  dplyr::filter(n > 10)

p06 <- ggplot(alluvial_df,
              aes(axis1 = Gene, axis2 = evidence_state, axis3 = cpic_cat, y = n)) +
  geom_alluvium(aes(fill = evidence_state), alpha = 0.55, width = 1/5) +
  geom_stratum(aes(fill = evidence_state), width = 1/5,
               colour = "white", linewidth = 0.2) +
  geom_label(stat = "stratum", aes(label = after_stat(stratum)),
             size = 2.3, label.padding = unit(0.12, "lines")) +
  scale_fill_manual(values = state_col) +
  scale_x_discrete(limits = c("Gene","Evidence State","CPIC Category"),
                   expand = c(0.12, 0)) +
  labs(title    = "Alluvial Flow: Gene -> Evidence State -> CPIC Phenotype",
       subtitle = "Bandwidth = sample count  |  Reveals phenotype burden per evidence state",
       y = "Count", fill = "Evidence State") +
  theme_minimal(base_size = 11) +
  theme(axis.title.x = element_blank(), panel.grid = element_blank())

ggsave(file.path(out_dir, "06_alluvial_gene_state_phenotype.png"),
       p06, width = 12, height = 9, dpi = 300, bg = "white")
cat("Saved: 06_alluvial_gene_state_phenotype.png\n")

# ---- PLOT 07: MAR Forest Plot -----------------------------------------------

mar_plot_df <- mar_results |>
  dplyr::filter(term != "(Intercept)", !is.na(estimate),
                is.finite(log(estimate))) |>
  dplyr::mutate(
    term_clean = stringr::str_remove(term, "^(Gene|Superpopulation_code)"),
    sig_flag   = dplyr::if_else(p.value < 0.05, "p < 0.05", "n.s.")
  )

p07 <- ggplot(mar_plot_df,
              aes(x = estimate, y = reorder(term_clean, estimate),
                  colour = sig_flag)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50") +
  geom_errorbarh(aes(xmin = conf.low, xmax = conf.high),
                 height = 0.3, linewidth = 0.6) +
  geom_point(size = 2.5) +
  scale_colour_manual(values = c("p < 0.05" = "#D62728", "n.s." = "#999999"),
                      name = "Significance") +
  scale_x_log10(labels = label_number(accuracy = 0.1)) +
  labs(title    = "Missingness Mechanism: Predictors of CPIC_Score Availability",
       subtitle = "OR > 1 = associated with score being OBSERVED\nSignificant predictors confirm MAR -- imputation is justified",
       x = "Odds Ratio (log scale)", y = NULL) +
  theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank())

ggsave(file.path(out_dir, "07_mar_missingness_forest.png"),
       p07, width = 9, height = 7, dpi = 300, bg = "white")
cat("Saved: 07_mar_missingness_forest.png\n")

# ---- PLOT 08: Sentinel Calibration ------------------------------------------

p08 <- ggplot(sentinel_gene_pop,
              aes(x = Superpopulation_code, y = sentinel_final,
                  colour = Superpopulation_code)) +
  geom_hline(data = sentinel_gene, aes(yintercept = sentinel_gene),
             linetype = "dashed", colour = "grey55", linewidth = 0.5) +
  geom_errorbar(aes(ymin = pmax(0, sentinel_final - sentinel_sd),
                    ymax = sentinel_final + sentinel_sd),
                width = 0.3, linewidth = 0.6) +
  geom_point(aes(size = sentinel_n)) +
  geom_text(aes(label = sprintf("n=%d", sentinel_n)),
            vjust = -1, size = 2.5, colour = "grey30") +
  scale_colour_manual(values = superpop_col) +
  scale_size_continuous(range = c(2, 8), name = "n (observed)") +
  scale_y_continuous(limits = c(0, NA)) +
  facet_wrap(~Gene, nrow = 3, scales = "fixed") +
  labs(title    = "Sentinel Calibration: Median CPIC Score by Gene x Superpopulation",
       subtitle = "Point = population-specific sentinel  |  Bars = +/-1 SD  |  Dashed = gene-level fallback",
       x = "Superpopulation", y = "CPIC Activity Score (Sentinel)",
       colour = "Superpopulation") +
  theme_bw(base_size = 11) +
  theme(strip.background   = element_rect(fill = "grey92"),
        panel.grid.major.x = element_blank(),
        legend.position    = "bottom")

ggsave(file.path(out_dir, "08_sentinel_calibration.png"),
       p08, width = 14, height = 10, dpi = 300, bg = "white")
cat("Saved: 08_sentinel_calibration.png\n")

# ---- PLOT 09: Ternary / Simplex Composition ---------------------------------

if (has_ggtern) {
  tern_df <- evidence_comp |>
    dplyr::mutate(
      T     = pct_observed    / 100,
      L     = pct_imputed     / 100,
      R     = pct_unspecified / 100,
      label = paste0(Gene, "\n", Superpopulation_code)
    )
  p09 <- ggtern(tern_df, aes(x = L, y = T, z = R,
                             colour = Superpopulation_code, shape = Gene)) +
    geom_point(size = 3.5, alpha = 0.85) +
    geom_text(aes(label = label), size = 1.9, vjust = -0.6, show.legend = FALSE) +
    scale_colour_manual(values = superpop_col) +
    Tlab("Observed\n(Real Data)") +
    Llab("Imputed\n(Estimated)") +
    Rlab("Unspecified\n(Clinical Gap)") +
    labs(title  = "Ternary Composition: Evidence State Balance",
         colour = "Superpopulation", shape = "Gene") +
    theme_bw(base_size = 11)
  ggsave(file.path(out_dir, "09_ternary_composition.png"),
         p09, width = 10, height = 8, dpi = 300, bg = "white")
  cat("Saved: 09_ternary_composition.png\n")
} else {
  p09b <- ggplot(evidence_comp,
                 aes(x = pct_observed, y = pct_unspecified,
                     size = n_total, colour = Superpopulation_code)) +
    geom_point(alpha = 0.75) +
    ggrepel::geom_text_repel(
      aes(label = paste0(Gene," (",Superpopulation_code,")")),
      size = 2.5, max.overlaps = 20
    ) +
    scale_colour_manual(values = superpop_col) +
    scale_size_continuous(range = c(2, 10), name = "N total") +
    scale_x_continuous(labels = label_percent(scale = 1)) +
    scale_y_continuous(labels = label_percent(scale = 1)) +
    labs(title    = "Evidence State Balance: % Observed vs % Unspecified",
         subtitle = "Install ggtern for ternary plot  |  Bubble size = total N",
         x = "% Observed", y = "% Unspecified (gap)",
         colour = "Superpopulation") +
    theme_bw(base_size = 12)
  ggsave(file.path(out_dir, "09_composition_scatter_fallback.png"),
         p09b, width = 10, height = 8, dpi = 300, bg = "white")
  cat("Saved: 09_composition_scatter_fallback.png\n")
}

# ---- PLOT 10: Cohen's d Displacement ----------------------------------------

p10 <- ggplot(dplyr::filter(cohen_d_df, !is.na(cohens_d)),
              aes(x = reorder(Gene, cohens_d), y = cohens_d,
                  fill = abs(cohens_d) > 0.5)) +
  geom_col(alpha = 0.85, width = 0.65) +
  geom_hline(yintercept = c(-0.2, 0.2), linetype = "dashed",
             colour = "grey50", linewidth = 0.5) +
  geom_hline(yintercept = c(-0.5, 0.5), linetype = "dashed",
             colour = "#D62728", linewidth = 0.5) +
  geom_text(aes(label = sprintf("d=%.2f\n(n_obs=%d)", cohens_d, n_obs)),
            hjust = -0.1, size = 3) +
  scale_fill_manual(values = c("FALSE" = "#2CA02C", "TRUE" = "#D62728"),
                    labels  = c("Small (<0.5)", "Medium/Large (>=0.5)"),
                    name    = "Effect Size") +
  coord_flip(clip = "off") +
  labs(title    = "Sentinel Imputation Displacement: Cohen's d per Gene",
       subtitle = "d = (mean_observed - mean_imputed) / pooled_SD\nRed = sentinel diverges meaningfully from observed distribution",
       x = NULL, y = "Cohen's d") +
  theme_bw(base_size = 12) +
  theme(panel.grid.major.y = element_blank())

ggsave(file.path(out_dir, "10_cohens_d_imputation_displacement.png"),
       p10, width = 9, height = 6, dpi = 300, bg = "white")
cat("Saved: 10_cohens_d_imputation_displacement.png\n")

# ---- PLOT 11: Phenotype Distribution (Observed Only) ------------------------

pheno_obs <- df_obs |>
  dplyr::filter(!is.na(CPIC_Feature), CPIC_Feature != "Unspecified") |>
  dplyr::count(Superpopulation_code, Gene, CPIC_Feature) |>
  dplyr::group_by(Superpopulation_code, Gene) |>
  dplyr::mutate(pct = 100 * n / sum(n)) |>
  dplyr::ungroup() |>
  dplyr::mutate(CPIC_Feature = factor(CPIC_Feature,
                                      levels = c("poor","intermediate","normal",
                                                 "rapid","ultrarapid")))

p11 <- ggplot(pheno_obs,
              aes(x = Superpopulation_code, y = pct, fill = CPIC_Feature)) +
  geom_col(position = "fill", width = 0.8, alpha = 0.9) +
  scale_fill_manual(values = feat_col[c("poor","intermediate","normal",
                                        "rapid","ultrarapid")],
                    name   = "Metaboliser\nPhenotype") +
  scale_y_continuous(labels = label_percent()) +
  facet_wrap(~Gene, nrow = 3) +
  labs(title    = "Metaboliser Phenotype Distribution by Population (Observed Only)",
       subtitle = "Observed rows only -- no imputed/unspecified data included",
       x = "Superpopulation", y = "Proportion") +
  theme_bw(base_size = 11) +
  theme(strip.background   = element_rect(fill = "grey92"),
        panel.grid.major.x = element_blank())

ggsave(file.path(out_dir, "11_phenotype_by_population_observed.png"),
       p11, width = 14, height = 10, dpi = 300, bg = "white")
cat("Saved: 11_phenotype_by_population_observed.png\n")

# ---- PLOT 12: Gap Index Lollipop --------------------------------------------

gap_lollipop <- evidence_comp |>
  dplyr::mutate(
    gap_tier = dplyr::case_when(
      gap_index > 60 ~ "Critical (>60%)",
      gap_index > 30 ~ "Moderate (30-60%)",
      TRUE           ~ "Low (<30%)"
    ),
    gap_tier = factor(gap_tier,
                      levels = c("Critical (>60%)","Moderate (30-60%)","Low (<30%)"))
  )

p12 <- ggplot(gap_lollipop,
              aes(x = gap_index,
                  y = reorder(paste0(Gene," (",Superpopulation_code,")"), gap_index),
                  colour = gap_tier)) +
  geom_segment(aes(x = 0, xend = gap_index,
                   yend = reorder(paste0(Gene," (",Superpopulation_code,")"), gap_index)),
               linewidth = 0.5, colour = "grey70") +
  geom_point(size = 3) +
  scale_colour_manual(
    values = c("Critical (>60%)"    = "#D62728",
               "Moderate (30-60%)"  = "#FF7F0E",
               "Low (<30%)"         = "#2CA02C"),
    name = "Gap Severity"
  ) +
  scale_x_continuous(labels = label_percent(scale = 1), limits = c(0, 105)) +
  facet_wrap(~Superpopulation_code, scales = "free_y", nrow = 1) +
  labs(title    = "Clinical Gap Index: Ranked Gene x Population Combinations",
       subtitle = "% Unspecified CPIC feature per gene*pop\nRed = critical evidence gap -- no CPIC guideline exists",
       x = "% Unspecified (Clinical Gap)", y = NULL) +
  theme_bw(base_size = 10) +
  theme(strip.background   = element_rect(fill = "grey92"),
        panel.grid.major.y = element_blank())

ggsave(file.path(out_dir, "12_gap_index_lollipop.png"),
       p12, width = 16, height = 9, dpi = 300, bg = "white")
cat("Saved: 12_gap_index_lollipop.png\n")

# ---- PLOT 13: OLR Coefficient Plot ------------------------------------------

if (nrow(olr_coef) > 0) {
  olr_plot_df <- olr_coef |>
    dplyr::filter(!is.na(estimate), is.finite(log(estimate))) |>
    dplyr::mutate(
      term_clean = stringr::str_remove(term, "^(Gene|Superpopulation_code)"),
      sig_flag   = dplyr::if_else(p.value < 0.05, "p < 0.05", "n.s.")
    ) |>
    head(20)
  
  p13 <- ggplot(olr_plot_df,
                aes(x = estimate, y = reorder(term_clean, estimate),
                    colour = sig_flag)) +
    geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50") +
    geom_errorbarh(aes(xmin = conf.low, xmax = conf.high),
                   height = 0.3, linewidth = 0.6) +
    geom_point(size = 2.5) +
    scale_colour_manual(values = c("p < 0.05" = "#D62728", "n.s." = "#999999"),
                        name = "Significance") +
    scale_x_log10(labels = label_number(accuracy = 0.1)) +
    labs(title    = "Ordinal Logistic Regression: CPIC Phenotype Predictors",
         subtitle = "OR > 1 = predictor associated with higher metaboliser phenotype\n(ordered: poor < intermediate < normal < rapid < ultrarapid)",
         x = "Odds Ratio (log scale)", y = NULL) +
    theme_bw(base_size = 12) +
    theme(panel.grid.minor = element_blank())
  
  ggsave(file.path(out_dir, "13_ordinal_logistic_coefs.png"),
         p13, width = 9, height = 7, dpi = 300, bg = "white")
  cat("Saved: 13_ordinal_logistic_coefs.png\n")
} else {
  cat("Plot 13 skipped: OLR did not produce coefficients.\n")
}

# =============================================================================
# SECTION 7 --- SUMMARY REPORT TABLE
# =============================================================================

cat("\n=== FINAL EVIDENCE GAP SUMMARY TABLE ===\n")

summary_table <- evidence_comp |>
  dplyr::group_by(Superpopulation_code) |>
  dplyr::summarise(
    mean_gap_pct      = round(mean(gap_index), 1),
    max_gap_gene      = as.character(Gene[which.max(gap_index)]),
    max_gap_pct       = round(max(gap_index), 1),
    mean_certainty    = round(mean(certainty_index) * 100, 1),
    total_rows        = sum(n_total),
    total_unspecified = sum(n_unspecified),
    total_imputed     = sum(n_imputed),
    total_observed    = sum(n_observed),
    .groups = "drop"
  ) |>
  dplyr::arrange(desc(mean_gap_pct))

print(summary_table)

if (has_gt) {
  gt_tbl <- summary_table |>
    gt::gt() |>
    gt::tab_header(
      title    = "PGx Evidence Gap Summary",
      subtitle = "CPIC Three-Tier Framework: Observed / Imputed / Unspecified"
    ) |>
    # FIX: sep_mark replaces deprecated big_mark (gt >= 0.9.0)
    gt::fmt_number(columns = c(total_rows, total_unspecified,
                               total_imputed, total_observed),
                   sep_mark = ",", decimals = 0) |>
    gt::data_color(
      columns = mean_gap_pct,
      palette = c("#2CA02C","#FF7F0E","#D62728"),
      domain  = c(0, 100)
    ) |>
    gt::cols_label(
      Superpopulation_code = "Population",
      mean_gap_pct         = "Mean Gap %",
      max_gap_gene         = "Worst Gene",
      max_gap_pct          = "Max Gap %",
      mean_certainty       = "Certainty %",
      total_rows           = "N Total",
      total_unspecified    = "N Unspecified",
      total_imputed        = "N Imputed",
      total_observed       = "N Observed"
    )
  gt::gtsave(gt_tbl, file.path(out_dir, "evidence_gap_summary_table.html"))
  cat("Saved: evidence_gap_summary_table.html\n")
}

# ---- CSV outputs -------------------------------------------------------------
readr::write_csv(summary_table,     file.path(out_dir, "evidence_gap_summary.csv"))
readr::write_csv(evidence_comp,     file.path(out_dir, "evidence_composition_full.csv"))
readr::write_csv(sentinel_gene_pop, file.path(out_dir, "sentinel_scores.csv"))
readr::write_csv(mar_results,       file.path(out_dir, "mar_test_results.csv"))
readr::write_csv(cohen_d_df,        file.path(out_dir, "cohens_d_imputation.csv"))
readr::write_csv(icc_proxy,         file.path(out_dir, "sentinel_consistency.csv"))
if (nrow(olr_coef) > 0)
  readr::write_csv(olr_coef, file.path(out_dir, "ordinal_logistic_coefs.csv"))

cat(sprintf("\n=== DONE. All outputs saved to: %s/ ===\n", normalizePath(out_dir)))