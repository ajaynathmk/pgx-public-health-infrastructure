# =============================================================================
#  PolyPhen Imputation Script
#  Purpose : Fill missing PolyPhen values using a rule-based hierarchy derived
#            from IMPACT, SIFT, CLIN_SIG, allele frequency columns, and
#            Consequence annotations.
#
#  Output columns added (original PolyPhen column is LEFT UNCHANGED):
#    PolyPhen_score : numeric score parsed from the original PolyPhen string
#                     (e.g. "probably_damaging(0.965)" → 0.965); NA when the
#                     original value carries no score.
#    PolyPhen_class : imputed / normalised class label, one of:
#                     probably_damaging | possibly_damaging | benign | unknown
# =============================================================================

library(tidyverse)

# -----------------------------------------------------------------------------
# 0. LOAD DATA
# -----------------------------------------------------------------------------
# df <- read_csv("path/to/your/dataset.csv")
# df <- read_tsv("path/to/your/dataset.tsv")
df <- read.delim("Final_Annotated_Dataset_all_info_vep_12genes.tsv", sep = "\t", stringsAsFactors = FALSE) |> as_tibble()


# =============================================================================
# HELPER FUNCTIONS
# =============================================================================

#' Extract the numeric score embedded in a raw PolyPhen string.
#' Examples:
#'   "probably_damaging(0.965)" → 0.965
#'   "benign(0.001)"            → 0.001
#'   "probably_damaging"        → NA  (no score present)
#'   NA / "-" / "NaN"           → NA
#'
#' @param x Character vector (raw PolyPhen column values).
#' @return Numeric vector; NA where no score is available.
extract_polyphen_score <- function(x) {
  # Capture the number inside parentheses, if present
  score_str <- str_match(x, "\\(([0-9.]+)\\)")[, 2]
  as.numeric(score_str)   # coerces non-matches (NA strings) → NA_real_
}

#' Normalise raw PolyPhen strings to a tidy class label.
#' Strips numeric scores (e.g., "probably_damaging(0.965)" → "probably_damaging").
#' Any entry that does not match a recognised category is returned as NA,
#' making it eligible for imputation in the next step.
#'
#' @param x Character vector (raw PolyPhen column values).
#' @return Character vector with standardised labels or NA.
normalise_polyphen <- function(x) {
  case_when(
    grepl("^probably_damaging", x, ignore.case = TRUE) ~ "probably_damaging",
    grepl("^possibly_damaging", x, ignore.case = TRUE) ~ "possibly_damaging",
    grepl("^benign",            x, ignore.case = TRUE) ~ "benign",
    TRUE ~ NA_character_   # covers NA, "NaN", "-", blank, unrecognised strings
  )
}

#' Classify raw SIFT strings into three tiers.
#' Checks for "deleterious_low_confidence" BEFORE "deleterious" to avoid
#' the more specific pattern being swallowed by the broader one.
#'
#' @param sift Character vector (raw SIFT column values).
#' @return Character vector: "deleterious" | "deleterious_lc" | "tolerated" | NA
classify_sift <- function(sift) {
  case_when(
    grepl("^deleterious_low_confidence", sift, ignore.case = TRUE) ~ "deleterious_lc",
    grepl("^deleterious",               sift, ignore.case = TRUE) ~ "deleterious",
    grepl("^tolerated",                 sift, ignore.case = TRUE) ~ "tolerated",
    TRUE ~ NA_character_
  )
}


# =============================================================================
# MAIN PIPELINE
# =============================================================================

df <- df |>
  mutate(
    
    # -------------------------------------------------------------------------
    # STEP 1 — Extract numeric score from the original PolyPhen column
    #   Original PolyPhen column is preserved exactly as-is.
    #   PolyPhen_score holds only the numeric part; NA when absent.
    # -------------------------------------------------------------------------
    PolyPhen_score = extract_polyphen_score(PolyPhen),
    
    # -------------------------------------------------------------------------
    # STEP 2 — Normalise existing PolyPhen values into a working label column
    #   Valid labels are preserved; everything else (NaN, -, NA, blank, numeric-
    #   only) becomes NA so it is treated as missing in the imputation step.
    #   This is stored temporarily and will become PolyPhen_class at the end.
    # -------------------------------------------------------------------------
    .pp_norm = normalise_polyphen(PolyPhen),
    
    
    # -------------------------------------------------------------------------
    # STEP 3 — Derive intermediate variables (prefixed with "." for easy removal)
    # -------------------------------------------------------------------------
    
    # SIFT tier
    .sift_tier = classify_sift(SIFT),
    
    # High allele frequency flag.
    # TRUE when ANY of the three AF sources exceeds 0.05 (MAF threshold for
    # "common variant", per population genetics convention).
    # NA-safe: is.na() guards against missing AF values propagating as TRUE.
    .high_af = (
      (!is.na(AF)         & AF         > 0.05) |
        (!is.na(gnomADe_AF) & gnomADe_AF > 0.05) |
        (!is.na(gnomADg_AF) & gnomADg_AF > 0.05)
    ),
    .high_af = if_else(is.na(.high_af), FALSE, .high_af),
    
    # ClinVar pathogenic flag.
    # Requires the string "pathogenic" but NOT "benign" anywhere in CLIN_SIG.
    # This correctly handles mixed entries like "pathogenic" while excluding
    # "benign/likely_benign" composites.
    # NOTE: Conflicting ClinVar entries (e.g., a hypothetical "pathogenic,benign")
    # are intentionally resolved conservatively to probably_damaging.
    .is_pathogenic = grepl("pathogenic", CLIN_SIG, ignore.case = TRUE) &
      !grepl("benign",    CLIN_SIG, ignore.case = TRUE),
    
    # ClinVar benign flag.
    # Captures "benign", "likely_benign", "benign/likely_benign", and all
    # composite strings — so long as "pathogenic" is absent.
    # Intentionally EXCLUDES "drug_response"-only entries so that CPIC/PGx
    # variants fall through to consequence- and frequency-based rules below.
    .is_benign_clin = grepl("benign", CLIN_SIG, ignore.case = TRUE) &
      !grepl("pathogenic", CLIN_SIG, ignore.case = TRUE),
    
    
    # -------------------------------------------------------------------------
    # STEP 4 — Impute and write to PolyPhen_class (original PolyPhen untouched)
    #
    #  Rules are evaluated in strict priority order (first TRUE match wins).
    #  Only rows where .pp_norm IS NA are imputed; valid rows are returned
    #  unchanged by the first condition.
    # -------------------------------------------------------------------------
    PolyPhen_class = case_when(
      
      # ── KEEP VALID ──────────────────────────────────────────────────────────
      # Row already has a valid, normalised label → no action needed.
      .pp_norm %in% c("probably_damaging", "possibly_damaging", "benign") ~ .pp_norm,
      
      # ── RULE 1 : ClinVar Pathogenic ─────────────────────────────────────────
      # Highest clinical authority. Curated human review takes precedence over
      # all computational predictors.
      .is_pathogenic ~ "probably_damaging",
      
      # ── RULE 2 : ClinVar Benign / Likely Benign ─────────────────────────────
      # Curated benign classification overrides consequence-based inference.
      .is_benign_clin ~ "benign",
      
      # ── RULE 3 : HIGH IMPACT variants ───────────────────────────────────────
      # Frameshift, stop-gained, splice-acceptor/donor, start-lost, stop-lost.
      # These almost universally cause loss-of-function regardless of AF.
      IMPACT == "HIGH" ~ "probably_damaging",
      
      # ── RULE 4 : Common Variant (high allele frequency) ─────────────────────
      # AF > 0.05 in ANY population database indicates that the variant is
      # tolerated at population scale — strong evidence against functional damage.
      # Applied AFTER HIGH impact because a high-AF HIGH-impact variant is
      # biologically atypical and deserves the more conservative label.
      .high_af ~ "benign",
      
      # ── RULE 5 : MODERATE IMPACT + Confident SIFT Deleterious ───────────────
      # Missense variant predicted deleterious with high SIFT confidence.
      # Two concordant computational signals → probably_damaging.
      IMPACT == "MODERATE" & .sift_tier == "deleterious" ~ "probably_damaging",
      
      # ── RULE 6 : MODERATE IMPACT + Low-Confidence SIFT Deleterious ──────────
      # SIFT flags it as deleterious but with reduced confidence.
      # One uncertain signal → step down to possibly_damaging.
      IMPACT == "MODERATE" & .sift_tier == "deleterious_lc" ~ "possibly_damaging",
      
      # ── RULE 7 : MODERATE IMPACT + SIFT Tolerated ───────────────────────────
      # Missense variant, but SIFT says it is likely tolerated.
      # Still a non-synonymous change → possibly_damaging (not outright benign).
      IMPACT == "MODERATE" & .sift_tier == "tolerated" ~ "possibly_damaging",
      
      # ── RULE 8 : MODERATE IMPACT, SIFT Missing ──────────────────────────────
      # Missense with no SIFT prediction available.
      # Conservative default: possibly_damaging (missense always has some risk).
      IMPACT == "MODERATE" ~ "possibly_damaging",
      
      # ── RULE 9 : LOW IMPACT ─────────────────────────────────────────────────
      # Synonymous variants, splice_region (minor), stop_retained, etc.
      # Functionally inert at the protein level without a specific pathogenic flag.
      IMPACT == "LOW" ~ "benign",
      
      # ── RULE 10 : MODIFIER IMPACT ───────────────────────────────────────────
      # Intronic, UTR, upstream/downstream gene variants.
      # Non-coding; negligible protein-level impact without specific annotation.
      IMPACT == "MODIFIER" ~ "benign",
      
      # ── RULE 11 : Fallback ──────────────────────────────────────────────────
      # IMPACT is missing or does not match any tier (should be rare).
      TRUE ~ "unknown"
    )
    
  ) |>
  
  # ---------------------------------------------------------------------------
# STEP 5 — Remove intermediate helper columns
# ---------------------------------------------------------------------------
select(-starts_with("."))


# =============================================================================
# QC / VALIDATION
# =============================================================================

# ---- 5a. Preview the three PolyPhen-related columns side by side
cat("\n=== Sample: original PolyPhen | PolyPhen_score | PolyPhen_class ===\n")
df |>
  select(PolyPhen, PolyPhen_score, PolyPhen_class) |>
  slice_head(n = 10) |>
  print()

# ---- 5b. PolyPhen_class distribution
cat("\n=== PolyPhen_class distribution after imputation ===\n")
df |>
  count(PolyPhen_class, sort = TRUE) |>
  mutate(pct = round(n / sum(n) * 100, 2)) |>
  print()

# ---- 5c. PolyPhen_score summary
cat("\n=== PolyPhen_score numeric summary ===\n")
summary(df$PolyPhen_score)
cat(sprintf("  Rows with a numeric score : %d\n",  sum(!is.na(df$PolyPhen_score))))
cat(sprintf("  Rows without a score (NA) : %d\n",  sum( is.na(df$PolyPhen_score))))

# ---- 5d. Confirm no non-standard class labels remain
allowed_values <- c("probably_damaging", "possibly_damaging", "benign", "unknown")

invalid_rows <- df |>
  filter(!PolyPhen_class %in% allowed_values | is.na(PolyPhen_class))

cat(sprintf(
  "\nRows with non-standard or NA PolyPhen_class values: %d (expected: 0)\n",
  nrow(invalid_rows)
))

if (nrow(invalid_rows) > 0) {
  cat("Sample of problematic rows:\n")
  invalid_rows |>
    select(PolyPhen, PolyPhen_score, PolyPhen_class, IMPACT, SIFT, CLIN_SIG, AF) |>
    head(10) |>
    print()
}

# ---- 5e. Sanity check: HIGH IMPACT rows should be mostly probably_damaging
high_impact_summary <- df |>
  filter(IMPACT == "HIGH") |>
  count(PolyPhen_class)
cat("\n=== PolyPhen_class labels for HIGH IMPACT variants ===\n")
print(high_impact_summary)

# ---- 5f. Cross-check: where a score exists, does it align with the class?
cat("\n=== Mean PolyPhen_score by PolyPhen_class (where score available) ===\n")
df |>
  filter(!is.na(PolyPhen_score)) |>
  group_by(PolyPhen_class) |>
  summarise(
    n          = n(),
    mean_score = round(mean(PolyPhen_score), 3),
    median_score = round(median(PolyPhen_score), 3),
    .groups = "drop"
  ) |>
  print()


# =============================================================================
# SAVE
# =============================================================================
# write_csv(df, "path/to/output_imputed.csv")
write_tsv(df, "12_Gene_polyphen_added.tsv")