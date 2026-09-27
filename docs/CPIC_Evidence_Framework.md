# CPIC Evidence Framework: Deep Research
## What We Know, What We Don't, and How to Visualise It
### PGx Three-Tier Analysis — Research Briefing

---

## 1. THE CPIC EVIDENCE SYSTEM — WHAT IT ACTUALLY MEASURES

### 1.1 The Activity Score: A Continuous Proxy for Enzyme Function

The CPIC Activity Score (AS) is not a clinical measurement — it is a **constructed ordinal-continuous hybrid** that summarises predicted enzyme function from diplotype data. Each allele is assigned a functional value:

| Allele Function | Activity Value |
|---|---|
| Normal function (e.g. *1, *2) | 1.0 |
| Decreased function (e.g. *9, *17, *29, *41) | 0.5 |
| Decreased function, lower tier (e.g. *10) | 0.25 (revised 2019) |
| No function (e.g. *3, *4, *5, *6) | 0.0 |
| Gene duplication | × copies |

The diplotype AS = sum of both allele values. This creates a **pseudo-continuous scale** (0 to ~3+) that is then **discretised** into phenotype buckets:

| Phenotype | Activity Score Threshold |
|---|---|
| Poor Metaboliser (PM) | AS = 0 |
| Intermediate Metaboliser (IM) | AS = 0.25–1.0 |
| Normal Metaboliser (NM) | AS = 1.25–2.25 |
| Ultrarapid Metaboliser (UM) | AS > 2.25 |

**Critical analytical insight:** The AS is a sum of categorical values, not a measured biochemical quantity. The thresholds are expert-consensus, not empirically derived breakpoints. The 2019 revision downgraded *CYP2D6*10* from 0.5 to 0.25, causing hundreds of diplotypes to shift phenotype categories retroactively. This is a **constructed, revisable scaffold** — not ground truth.

### 1.2 What "Observed" Actually Means

In your three-tier framework, **Observed = CPIC_Score is not NA**. This means CPIC has assigned a numeric activity score to that diplotype. But "observed" in the CPIC sense does not mean the phenotype was directly measured in a patient. It means:

1. The allele combination appears in the CPIC diplotype-phenotype lookup table
2. Sufficient literature exists to assign allele function values
3. The arithmetic sum of those values was computed and recorded

The actual clinical evidence linking that specific AS to a drug outcome may still be sparse. CPIC uses a graded evidence system: **High / Moderate / Weak** for genotype-phenotype links, and **Strong / Moderate / Optional** for prescribing recommendations. A diplotype with an AS doesn't automatically mean a clinician has strong prescribing guidance — it just means CPIC has a number for it.

### 1.3 What "Unspecified" Actually Means — The Structured Gap

**"Unspecified" is the most clinically important category in your dataset.** It is not missing data in the statistical sense. It means:

- The diplotype exists in real patients
- CPIC has **never assigned a phenotype or activity score** to this allele combination
- No prescribing recommendation is possible from CPIC for this patient
- The clinician effectively has no PGx guidance

This happens for several reasons:
1. **Rare allele combinations** — the specific diplotype (*X/*Y) hasn't appeared in enough study populations to characterise
2. **Population-specific alleles** — alleles common in AFR or SAS populations (e.g. CYP2D6*17, *29, frequent in sub-Saharan Africa) were historically understudied; combinations involving these alleles may lack CPIC annotation
3. **Novel or subvariant alleles** — e.g. CYP2D6*4.012 subvariants, which technically exist but are not catalogued in most diplotype tables
4. **Indeterminate function alleles** — alleles with uncertain function assigned neither normal nor no-function status; diplotypes containing them get "indeterminate" or no assignment

**The clinical consequence is severe:** A patient with an unspecified diplotype cannot receive genotype-guided prescribing. The clinician must either ignore the genetic data or make an educated guess. This is not a data quality problem — it is a **knowledge production problem** with direct patient safety implications.

---

## 2. THE THREE TIERS: EPISTEMOLOGICAL DISTINCTIONS

Your analysis frames three evidence states. Here is what each tier represents epistemologically:

### Tier 1: Observed
- **What we know:** CPIC has a numeric activity score for this diplotype
- **What we don't know:** Whether the evidence is high-quality or weak; whether the AS threshold is correct; whether the phenotype actually predicts clinical outcome for this patient's ancestry
- **Key risk:** Treating all observed scores as equally reliable — some rest on robust pharmacokinetic studies, others on extrapolation or single case reports

### Tier 2: Imputed (your sentinel approach)
- **What we know:** The gene and population context; gene-level or population-level median AS from observed cases
- **What we don't know:** Whether the specific diplotype deviates meaningfully from the sentinel; whether the imputed value would result in a different clinical action than the true (unknown) value
- **Key risk:** Cohen's d > 0.5 for a gene means the sentinel systematically misrepresents some diplotypes. Your analysis correctly flags this.
- **Methodological note:** Sentinel imputation is conservative and clinically pragmatic — it does not invent a phenotype but carries forward the most representative known value. It is stronger than mean imputation because it preserves the population-gene structure.

### Tier 3: Unspecified
- **What we know:** The allele combination exists; CPIC has no phenotype for it
- **What we don't know:** Everything clinically relevant — AS, phenotype, drug response
- **Key risk:** These patients are invisible to PGx-guided prescribing. If unspecified cases cluster in specific populations (AFR, SAS), this constitutes a **systematic health equity failure**.

---

## 3. THE POPULATION DIVERSITY PROBLEM — THE CORE OF THE CLINICAL GAP

### 3.1 Scale of Underrepresentation

The clinical gap is not randomly distributed. Research as of 2024 shows:
- European ancestry individuals make up **~63.6%** of all individuals in PharmGKB-curated studies
- East Asian ancestry makes up **~28.1%**
- Sub-Saharan African: **~1.6%**
- South Asian: **~2.2%**
- Latino/Admixed American: **~1.6%**

This means CPIC's evidence base is built overwhelmingly on European and East Asian populations. Alleles common in AFR populations (CYP2D6*17, *29; CYP2C19*9; CYP2B6 sub-Saharan specific alleles like *19, *20, *21, *28) are:
1. Less likely to appear in CPIC's diplotype tables
2. More likely to produce "Unspecified" outcomes when present
3. More likely to produce "Imputed" outcomes with sentinels derived from non-AFR populations

**Your gap_index (% Unspecified) by superpopulation is therefore a proxy for health equity failure.** Higher AFR or SAS gap_index = those populations are receiving less actionable PGx guidance per variant detected.

### 3.2 African Population Genetic Architecture

African populations have **higher genetic diversity** than European populations due to greater effective population size and no founder bottleneck from the out-of-Africa migration. This means:
- More rare and population-specific alleles
- More unique diplotype combinations
- More combinations falling outside CPIC's current diplotype tables
- Systematically higher Unspecified rates — not because of data quality, but because of the architecture of genetic diversity itself

This is a fundamental mismatch: CPIC's allele frequency tables were calibrated on populations with lower diversity, and that calibration fails for populations with higher diversity.

### 3.3 The *10 Allele Example — Population Specificity in Action

CYP2D6*10 is **highly prevalent in East Asian populations** (~40-50% allele frequency) but rare in Europeans. The 2019 consensus revision lowered its activity value from 0.5 to 0.25, shifting AS=1 diplotypes from Normal to Intermediate Metaboliser. This single revision:
- Reclassified hundreds of EAS diplotype entries
- Changed prescribing recommendations for atomoxetine and tamoxifen for EAS patients
- Created a historical inconsistency between pre- and post-2019 data

This illustrates how the Observed tier is **not static** — its values are expert-revised constructs, and the revision history is clinically meaningful. Your analysis's activity score data should ideally be versioned.

---

## 4. WHAT THE CURRENT ANALYSIS DOES WELL — AND ITS LIMITS

### 4.1 Strengths of the Current Framework

1. **MAR vs MCAR distinction** — correctly identifies that score missingness is systematic (gene- and population-dependent), not random. This validates sentinel imputation over simple mean/mode imputation.

2. **Sentinel calibration at gene×population level** — avoids collapsing across population structure, which would introduce confounding.

3. **Cohen's d displacement metric** — quantifies how much the sentinel diverges from observed values per gene. This is the correct diagnostic for imputation quality.

4. **Gap index = % Unspecified** — a clean, interpretable summary of clinical knowledge absence. This is publishable as a novel metric.

5. **Evidence state as a factor, not just missingness** — treating Unspecified as a structured category rather than NA is methodologically correct and important.

### 4.2 Current Analytical Limits

1. **The AS is treated as continuous but is ordinal-discrete.** The distribution has a small number of possible values (0, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 1.75, 2.0, 2.25, 2.5, 3.0...). Using mean and density plots can obscure this — the AS is **not normally distributed** and has structural spikes.

2. **Phenotype boundaries are not incorporated.** You have AS values but don't currently test whether imputed values land near phenotype boundaries (e.g. AS = 1.1 vs 1.4 — both "Observed" but one is just inside NM, one is just inside IM). **Clinical risk is highest near boundary zones.**

3. **Evidence quality within Observed is ignored.** All Observed rows are treated equally. A diplotype with CPIC evidence grade "High" is treated the same as one with grade "Weak." Incorporating evidence grade would allow a 4-tier framework: High-evidence Observed / Weak-evidence Observed / Imputed / Unspecified.

4. **Drug-level consequences are not modelled.** The same AS of 0.5 (IM) has different clinical implications for codeine (high risk opioid toxicity) vs tamoxifen (reduced efficacy). The gap index doesn't weight by drug severity.

5. **Temporal dynamics absent.** CPIC revises allele tables regularly. An "Unspecified" diplotype today may become "Observed" next year. Tracking the rate of gap closure over CPIC versions would be valuable.

6. **No allele frequency weighting.** A rare diplotype with Unspecified status is clinically less important than a common one. Gap index should ideally weight by allele frequency in the target population.

---

## 5. NEW METHODS AND VISUALISATION IDEAS

### 5.1 Evidence Certainty Spectrum Plot (Radial/Circular)

**Concept:** A radar/spider chart per gene, with axes = superpopulations, and values = certainty index (% Observed). All 5 populations on one chart per gene, repeated across 12 genes. Allows immediate visual comparison of which genes have even vs uneven population coverage.

**R implementation note:** `fmsb::radarchart()` or `ggradar` package. Each polygon = one gene; overlay all 12 genes on one chart with transparency, or use `facet_wrap` one per gene.

**Why it works:** Current heatmaps require scanning rows/columns. A radar chart makes the asymmetry between populations immediately visible as a shape — a circle = perfect equity, a collapsed edge = a critical gap population.

---

### 5.2 Phenotype Boundary Risk Map

**Concept:** Plot the AS distribution for Observed rows per gene, with vertical lines marking phenotype boundaries (0, 0.25, 1.0, 1.25, 2.25). Shade the zones within ±0.25 of each boundary as "boundary risk zones." Then overlay where imputed sentinels fall.

**Why this matters:** A sentinel value of 1.3 (solidly NM) is safe to impute. A sentinel of 1.15 (just inside NM) is risky — the true value could easily be IM. This converts Cohen's d into a **clinical actionability metric**.

**R implementation:** `ggplot2` with `geom_rect()` for boundary shading + `geom_vline()` for thresholds + `geom_density()` for AS distribution + `geom_point()` for sentinel values.

---

### 5.3 Evidence Debt Lollipop / Waterfall Chart

**Concept:** Rank all gene×population combinations by `n_unspecified × allele_frequency_weight`. This gives an "evidence debt" — how many patient encounters per year are occurring without actionable PGx guidance. Use a waterfall chart showing cumulative gap across combinations, sorted by debt.

**Why it's powerful:** Moves the framing from "% unspecified" (relative) to "patients without guidance" (absolute clinical burden). The highest bars are where CPIC investment would have the most patient impact.

---

### 5.4 Knowledge State Transition Diagram (Sankey with Temporal Layer)

**Concept:** Extend the alluvial plot to show how evidence states would shift if the 10 most common Unspecified diplotypes per gene were characterised. Show the "before" (current state) and "after" (modelled state) side by side. This creates a **research prioritisation tool**: which diplotypes, if characterised, would most reduce the gap?

---

### 5.5 Dual-Axis Uncertainty Heatmap

**Concept:** A heatmap where tile fill = mean AS (what we think the phenotype is) and tile outline thickness = evidence uncertainty (SD of AS within that cell, or % Unspecified). Thick red outlines = high uncertainty, thin green outlines = solid evidence. This encodes both "what we believe" and "how confident we are" in a single glyph.

**R implementation:** Custom `geom_tile()` + `geom_rect()` overlay where `linewidth` is mapped to uncertainty. Requires careful scaling but is visually striking.

---

### 5.6 Population Equity Deviation Chart

**Concept:** For each gene, compute the expected % Unspecified if gaps were randomly distributed across populations (= overall % Unspecified). Then plot the deviation of each population from this null. Populations above the null are underserved relative to their share of variants. This directly quantifies **the equity gap** as a deviation from proportionate representation.

```
equity_deviation = actual_pct_unspecified - expected_pct_unspecified_if_equal
```

A bar chart of these deviations, faceted by gene, with red bars = populations worse than expected, green = better than expected. This is suitable for a clinical equity argument.

---

### 5.7 Activity Score Spike Plot (Discreteness-Aware Density)

**Concept:** Replace `geom_density()` with a combination of `geom_col()` (for the discrete AS values) and `geom_line()` (connecting observed proportions). This correctly represents the discrete-continuous hybrid nature of the AS. Show observed and imputed side by side per gene, with phenotype zones shaded.

This fixes a current methodological issue: density plots imply continuous distributions, but AS has structural mass only at ~12 possible values. A spike plot is statistically honest.

---

### 5.8 Evidence Coverage Treemap

**Concept:** A treemap where area = number of rows (variant×population combinations), fill = evidence state (Observed/Imputed/Unspecified), with tiles nested by Gene > Superpopulation. The `treemap` or `ggplot2 + treemapify` packages can implement this.

**Why:** Current plots show proportions. A treemap shows **absolute scale** — CYP2D6's dominance (41,305 rows) vs smaller genes becomes visually apparent, and the proportion of red (Unspecified) tiles within each gene block communicates both volume and gap simultaneously.

---

### 5.9 Imputation Reliability Score (New Composite Metric)

**Proposed metric:** For each gene×population sentinel, compute:

```
IRS = (1 - CV_sentinel) × (1 - phenotype_boundary_proximity) × log10(n_observed)
```

Where:
- CV_sentinel = coefficient of variation of the sentinel (already in your `icc_proxy`)
- phenotype_boundary_proximity = min distance from sentinel AS to any phenotype threshold / 0.25
- n_observed = sample size underpinning the sentinel

IRS ranges roughly 0–1, where 1 = highly reliable imputation, 0 = unreliable. Plot as a heatmap. This is a **novel publishable metric** for communicating imputation quality in PGx.

---

### 5.10 Clinical Gap Priority Matrix (2×2 Quadrant Plot)

**Concept:** Scatter plot with:
- X-axis: % Unspecified (gap size)
- Y-axis: Sentinel CV (gap quality — how uncertain is the imputation?)
- Bubble size: n_unspecified (absolute gap volume)
- Colour: Superpopulation

Four quadrants:
- Top-right: **Critical** — large gap, unreliable imputation → research priority
- Top-left: **Manageable** — small gap, unreliable imputation → needs better sentinels
- Bottom-right: **Quantified** — large gap, but reliable imputation → acceptable for now
- Bottom-left: **Covered** — small gap, reliable imputation → lowest concern

This is a **decision-support tool** for research prioritisation and is highly communicable to non-technical audiences (clinicians, funders, CPIC working groups).

---

## 6. RECOMMENDED ANALYSIS ADDITIONS

### 6.1 Phenotype Boundary Proximity Analysis

```r
# For each observed AS, compute distance to nearest phenotype boundary
phenotype_boundaries <- c(0, 0.25, 1.0, 1.25, 2.25)

df_obs <- df_obs |>
  dplyr::mutate(
    boundary_proximity = sapply(CPIC_Score, function(x) {
      min(abs(x - phenotype_boundaries))
    }),
    boundary_risk = boundary_proximity < 0.15,  # within 0.15 AS of a threshold
    at_risk_label = dplyr::case_when(
      boundary_risk & CPIC_Score < 0.25  ~ "PM/IM boundary",
      boundary_risk & CPIC_Score < 1.0   ~ "IM lower",
      boundary_risk & CPIC_Score < 1.25  ~ "IM/NM boundary",
      boundary_risk & CPIC_Score < 2.25  ~ "NM/UM boundary",
      TRUE ~ "Safe zone"
    )
  )
```

### 6.2 Weighted Gap Index

```r
# If allele frequency data available: weight unspecified count by MAX_AF
evidence_comp_weighted <- df_all |>
  dplyr::filter(evidence_state == "Unspecified", !is.na(max_af_num)) |>
  dplyr::group_by(Gene, Superpopulation_code) |>
  dplyr::summarise(
    weighted_gap = sum(max_af_num, na.rm = TRUE),
    n_unspec     = dplyr::n(),
    .groups = "drop"
  )
```

### 6.3 Sentinel Reliability Score (IRS)

```r
sentinel_gene_pop <- sentinel_gene_pop |>
  dplyr::mutate(
    cv          = sentinel_sd / sentinel_final,
    # distance from sentinel to nearest phenotype boundary
    boundaries  = list(c(0, 0.25, 1.0, 1.25, 2.25)),
    bp_dist     = sapply(sentinel_final, function(x) min(abs(x - c(0, 0.25, 1.0, 1.25, 2.25)))),
    bp_norm     = pmin(bp_dist / 0.25, 1),  # normalise: 1 = far from boundary
    IRS         = (1 - pmin(cv, 1, na.rm = TRUE)) * bp_norm * pmin(log10(sentinel_n + 1) / 3, 1)
  )
```

---

## 7. FRAMING FOR A PUBLICATION OR REPORT

### The core argument structure:

1. **What CPIC provides:** A curated, evidence-graded mapping from diplotype to phenotype to prescribing action. For genes and populations with sufficient study, this is the gold standard.

2. **What CPIC cannot yet provide:** Phenotype assignments for allele combinations that have not appeared in adequately powered studies — particularly those involving alleles enriched in AFR, AMR, and SAS populations.

3. **What this analysis quantifies:** The three-tier framework distinguishes not just missingness but its *mechanism* — Unspecified is structured absence of knowledge, Imputed is principled estimation under acknowledged uncertainty, Observed is CPIC-backed annotation. The gap index operationalises the clinical equity deficit.

4. **Why it matters:** A patient with an Unspecified diplotype cannot receive genotype-guided treatment. If such patients cluster in specific ancestry groups, the gaps are not random — they represent a systematic failure of evidence production to match the genetic diversity of the populations served.

5. **What can close the gap:** Targeted sequencing studies in underrepresented populations; expansion of CPIC diplotype tables for AFR/AMR/SAS allele combinations; integration of functional data (enzyme activity assays, pharmacokinetic studies) for currently indeterminate alleles.

---

## 8. KEY REFERENCES

- Caudle et al. (2025) — *Advancing Clinical Pharmacogenomics Worldwide Through CPIC* — CPT
- Corpas et al. / Cell Genomics (2024) — *Bridging Genomics' Greatest Challenge: The Diversity Gap*
- Johnson et al. / npj Genomic Medicine (2020) — *Emerging Strategies to Bridge the Gap*
- Gaedigk et al. — CYP2D6 Activity Score system origin
- CPIC Consensus Project (2019) — CYP2D6*10 reclassification from 0.5 to 0.25
- PharmGKB diversity representation data — EUR 63.6%, EAS 28.1%, AFR 1.6%
- Whirl-Carrillo et al. / PharmVar — allele evidence grading methodology
- PHARMWATCH paper (ResearchGate 2025) — multi-step PGx workflow with ACMG classification
