# PGx Dataset — Complete Analysis Map
## 161,330 rows × 44 columns | 12 Genes | 5 Superpopulations

---

## DATASET QUICK PROFILE

| Dimension | Detail |
|---|---|
| Total rows | 161,330 |
| Genes | 12 (CYP2D6 dominant at 41,305 rows; TPMT smallest at 310) |
| Superpopulations | AFR (44,761), SAS (34,516), EAS (32,014), EUR (31,131), AMR (18,864) |
| Sub-populations | 15+ coded (YRI, CHB, LWK, TSI, GIH, STU, ITU, CEU, JPT, GWD…) |
| Sex | F (81,499) / M (79,831) — nearly balanced |
| CPIC phenotype breakdown | normal 47k, intermediate 43k, Unspecified 39k, poor 15k, indeterminate 13k, rapid 2.3k, ultrarapid 2.2k |
| CPIC Score missingness | 100,016 / 161,330 = **62% missing** |
| Dead columns | Code (100% missing), Status (100% missing), SolutionID (constant=1) |

---

## COLUMN CLASSIFICATION

### ✅ Complete / Near-Complete (usable as-is)
| Column | Type | Notes |
|---|---|---|
| Sample | Categorical | Individual IDs — use for multilevel modelling |
| Gene | Categorical | 12 levels, highly imbalanced |
| Sex | Categorical | Balanced F/M |
| Population code | Categorical | 15+ fine-grained populations |
| Superpopulation code | Categorical | 5 levels + 44 ambiguous "EUR,AFR" rows to drop |
| Diplotype | Categorical | Fine-grained allele combination |
| Major | Categorical | Coarse diplotype (star-allele level) |
| Minor | Categorical | Subvariant diplotype |
| Allele | Categorical | Individual allele called |
| Copy | Numeric (0–8) | Gene copy number; median=1, rare high values |
| CPIC_Feature | Categorical | 7 levels incl. Unspecified & indeterminate |
| Sex | Categorical | Balanced |

### ⚠️ Moderate Missingness (requires imputation or complete-case)
| Column | Missing | Notes |
|---|---|---|
| CPIC_Score | 62% | Core outcome; MAR confirmed |
| Location | 3.9% | Genomic position |
| Type | 3.9% | Variant type (SNP, indel) |
| Coverage | 3.9% | Sequencing depth (2–207x, mean 29x) |
| Effect | 3.9% | Amino acid effect description |
| dbSNP | 3.9% | rs identifier |
| SYMBOL | 53.9% | Gene symbol from VEP — overlaps with Gene |
| BIOTYPE | 53.9% | Always protein_coding or lncRNA |
| Consequence | 53.9% | VEP consequence terms |
| IMPACT | 53.9% | MODIFIER / LOW / MODERATE / HIGH |
| AF / AFR_AF / AMR_AF / EAS_AF / EUR_AF / SAS_AF | 58.6% | Population allele frequencies |
| gnomADe_AF | 62.7% | gnomAD exome AF |
| gnomADg_AF / MAX_AF / MAX_AF_POPS | 54% | gnomAD genome AF |
| HGVSc | 63.4% | cDNA change notation |
| PUBMED | 56% | Literature references |

### 🚫 Severely Missing / Drop or Treat Specially
| Column | Missing | Notes |
|---|---|---|
| HGVSp | 89.6% | Protein change; only for missense/nonsense |
| Amino_acids | 89.6% | Only for coding variants |
| Codons | 89.6% | Only for coding variants |
| SIFT | 98.6% | Only 2,268 rows with data — near-useless |
| PolyPhen | 98.6% | Same — quasi-complete separation |
| CLIN_SIG | 91.4% | Compound strings; only 13,475 rows |
| SOMATIC | 97% | Sparse, compound strings |
| PHENO | 72.9% | Compound strings (0,1 patterns) |

### 🗑️ Drop Entirely
| Column | Reason |
|---|---|
| Code | 100% missing |
| Status | 100% missing |
| SolutionID | Constant = 1, zero variance |

---

## ANALYSIS CATALOGUE

---

### GROUP A — EVIDENCE STATE & CLINICAL GAP (Core of your current work)

**A1. Three-tier evidence state characterisation**
- Classify every row: Observed (CPIC_Score present) / Imputed (score absent, feature ≠ Unspecified) / Unspecified (feature = "Unspecified")
- **Already implemented** in your v4 script
- Extension: add "indeterminate" as a 4th tier (CPIC_Feature = "indeterminate" is distinct from "Unspecified")

**A2. Gap index by gene × superpopulation**
- % Unspecified per cell — your `evidence_comp` table
- Extension: weight by allele frequency (MAX_AF) for a clinically-scaled gap

**A3. Indeterminate tier analysis**
- You currently fold "indeterminate" into Imputed but it's 12,596 rows (7.8%)
- "Indeterminate" = CPIC has acknowledged the diplotype but cannot classify it (uncertain function alleles)
- Separate it: Observed / Indeterminate / Imputed / Unspecified = **4-tier framework**

**A4. Gap closure simulation**
- Model: if the top 5 Unspecified diplotypes per gene were characterised, what % of the gap closes?
- Requires: count Unspecified rows by diplotype, rank by frequency, compute cumulative gap reduction

**A5. Evidence grade within Observed tier**
- CPIC_Score present ≠ high-quality evidence
- Scores near phenotype boundaries (0, 0.25, 1.0, 1.25, 2.25) are higher clinical risk
- Add: `boundary_proximity = min(|CPIC_Score - threshold|)` for all thresholds
- Flag rows within ±0.15 of any boundary as "boundary-risk Observed"

---

### GROUP B — CPIC SCORE & PHENOTYPE DISTRIBUTION

**B1. Activity score distribution — discrete spike plot**
- CPIC_Score has only ~15 possible values (0, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 1.75, 2.0, 2.25, 2.5, 3.0, 3.25, 3.5, 4.0, 4.5)
- Use bar chart / lollipop per gene, not density — density is statistically incorrect for this variable
- Overlay phenotype zone shading (PM/IM/NM/UM)

**B2. Phenotype frequency by gene × population**
- Stacked bar: poor / intermediate / normal / rapid / ultrarapid proportions
- Observed-only vs all-rows comparison
- **Already implemented** in Plot 11

**B3. Rare high activity scores**
- 116 rows with AS = 4.5 (ultraduplication carriers), 65 with AS = 4.0
- Copy number = 3–8 in 863 rows
- Sub-analysis: copy number variation and its distribution by gene and population

**B4. Sex differences in phenotype distribution**
- Chi-squared: CPIC_Feature ~ Sex per gene
- Logistic regression: P(poor) ~ Sex + Gene + Superpopulation
- Clinical relevance: some drugs have sex-specific dosing

**B5. CPIC score ~ copy number**
- Copy ranges 0–8; expected linear relationship with AS for duplications
- Scatter + LOWESS: Copy vs CPIC_Score per gene
- Flag anomalies: Copy=0 with AS>0 (deletion carriers)

---

### GROUP C — POPULATION GENETICS & ALLELE FREQUENCY

**C1. Population allele frequency comparison across superpopulations**
- You have AFR_AF, AMR_AF, EAS_AF, EUR_AF, SAS_AF for each variant
- Compute FST-like differentiation per variant: `max(pop_AF) - min(pop_AF)`
- Identify highly differentiated variants (potential population-specific alleles)

**C2. Population-specific allele enrichment**
- MAX_AF_POPS tells you which population has the highest frequency for each variant
- Count: how many variants are maximally frequent in AFR vs EAS vs EUR etc.
- Expected: AFR should dominate if African alleles are common but understudied

**C3. Allele frequency vs CPIC evidence state**
- Do high-frequency variants (MAX_AF > 0.5) cluster in Observed or Unspecified?
- If common variants are Unspecified, that's a critical equity failure
- Logistic regression: P(Observed) ~ MAX_AF + Gene + Superpopulation

**C4. Population frequency vs CPIC score correlation**
- Spearman: AFR_AF ~ CPIC_Score (by gene)
- Does higher frequency in a population predict better or worse metaboliser status?
- This addresses: are common alleles benign (normal/high AS) or risk alleles (low AS)?

**C5. gnomAD vs 1000 Genomes frequency concordance**
- Compare AF (1000G) vs gnomADe_AF vs gnomADg_AF for the same variant
- Plot: scatter gnomAD_AF vs AF, colour by gene
- Discordant variants may indicate genotyping errors or population stratification

**C6. Sub-population level analysis (Population code)**
- Currently most analyses use superpopulation. Drill to sub-population level
- E.g. within AFR: YRI vs LWK vs GWD vs ESN — do gap indices differ?
- Kruskal-Wallis: CPIC_Score ~ Population code (within each superpopulation)

---

### GROUP D — VARIANT CHARACTERISATION

**D1. Consequence type distribution by gene**
- Stacked bar: intron_variant, 3'UTR, synonymous, upstream, missense etc. per gene
- CYP2D6 intronic variants are known to affect splicing — flag splice consequences

**D2. IMPACT level vs CPIC score**
- MODIFIER / LOW / MODERATE / HIGH vs CPIC_Score (observed rows)
- Expected: HIGH impact → lower AS; MODIFIER → near-normal AS
- Kruskal-Wallis + post-hoc; box plots per IMPACT level

**D3. Variant type (Type column) distribution**
- C>T dominates (32k), T>C (30k), G>A (30k) — transition/transversion ratio
- Compute Ti/Tv ratio per gene (expected ~2.1 for coding, higher for CpG sites)
- Flag indels (delT, insA etc.) separately — these often cause frameshifts

**D4. Splice defect variants**
- Effect column contains "splice defect" (10,330 rows) and "Q172H, splice defect" (3,166)
- Sub-analysis: splice defect variants vs CPIC_Score
- Splice defects should cluster at AS = 0 (no function) — validate this

**D5. Missense variant functional prediction**
- SIFT (2,268 rows) and PolyPhen (2,268 rows) — small but analysable subset
- Cross-tab: SIFT deleterious vs PolyPhen probably_damaging concordance
- SIFT/PolyPhen prediction vs CPIC_Score (do computational predictions match CPIC classification?)
- Note: 98.6% missing — results limited to ~2% of data, report separately

**D6. Coverage depth quality analysis**
- Coverage ranges 2–207x, mean 29x, median 25x
- Flag low-coverage variants (<10x) — these are at higher risk of miscalling
- Plot: Coverage distribution per gene; Coverage vs AF (low coverage should not correlate with AF)

**D7. dbSNP annotation completeness**
- 6,367 variants lack dbSNP IDs — these may be novel or rare variants
- Compare: known (has rsID) vs novel (no rsID) — do they differ in CPIC evidence state?
- Are novel variants more likely to be Unspecified? (Hypothesis: yes)

---

### GROUP E — CLINICAL SIGNIFICANCE & LITERATURE

**E1. ClinVar classification distribution**
- CLIN_SIG (13,475 non-missing rows): drug_response (6,615), benign (5,976), likely_benign (354)
- Only 3 "pathogenic" rows — extreme rarity
- After collapsing compound strings: cross-tab CLIN_SIG_broad × CPIC_Feature
- Are "drug_response" ClinVar entries always associated with non-normal CPIC phenotypes?

**E2. ClinSig vs IMPACT cross-tabulation**
- Pathogenic/likely_pathogenic ClinVar × HIGH IMPACT VEP
- These should overlap — discordant cases are analytically interesting

**E3. PUBMED citation density per variant**
- Count PMIDs per row (split by comma)
- High citation count = well-studied variant
- Hypothesis: well-cited variants are more likely Observed (not Unspecified)
- Spearman: PUBMED_count ~ P(evidence_state = "Observed")

**E4. PHENO field analysis**
- 43,741 non-missing rows — value "1" = phenotype-positive
- "0,1" pattern = compound annotation (multiple phenotype entries)
- Cross-tab PHENO × CPIC_Feature

---

### GROUP F — SAMPLE & INDIVIDUAL LEVEL

**F1. Per-sample variant burden**
- Count rows per Sample — ranges from ~126 to ~177
- Plot distribution: are some individuals systematically more complex (more variants)?
- Correlate: variant count per sample vs mean CPIC_Score for that sample

**F2. Individual-level phenotype prediction**
- For each sample, aggregate all gene CPIC_Scores → predicted multi-gene phenotype profile
- This creates a "PGx profile" per individual across all 12 genes
- Visualise: heatmap (sample × gene, fill = CPIC_Score) — shows polypharmacy risk

**F3. Sex × gene interaction on CPIC score**
- Mixed model: CPIC_Score ~ Sex * Gene + (1|Sample)
- Some pharmacogenes have sex-related expression differences (e.g. CYP3A5)

**F4. Within-population sample heterogeneity**
- Do all samples in YRI have similar CPIC scores, or is there high individual variation?
- CV of CPIC_Score per sub-population per gene
- High CV = population label doesn't capture individual risk well

---

### GROUP G — IMPUTATION QUALITY (Extend current work)

**G1. Sentinel displacement analysis (Cohen's d)**
- Already implemented — extend to also compute per-sub-population (Population code level)
- Some sub-populations may have worse sentinel fit than their superpopulation aggregate

**G2. Phenotype boundary proximity of sentinels**
- For each gene×pop sentinel, compute distance to nearest phenotype threshold
- Sentinels within 0.15 of a boundary are "high-risk imputations"
- Proposed metric: Imputation Reliability Score (IRS)

**G3. Imputation error simulation**
- In the Observed subset, randomly withhold 20% of CPIC_Scores
- Apply sentinel imputation to the withheld set
- Compute: % correctly imputed to same phenotype category
- This validates your imputation strategy empirically

**G4. Multiple imputation comparison**
- Compare 3 strategies on the held-out set:
  - Gene-level median (coarse)
  - Gene × Superpopulation median (your current sentinel)
  - Gene × Population code median (finer)
- Which minimises phenotype misclassification rate?

---

### GROUP H — STATISTICAL MODELLING

**H1. Ordinal logistic regression (already implemented)**
- CPIC_Feature ~ Superpopulation + Gene
- Extension: add Sex, Copy, IMPACT_int as covariates
- Extension: Gene × Superpopulation interaction term

**H2. Multinomial logistic regression**
- P(phenotype category) ~ predictors — treats all 5 phenotypes as unordered
- Compare to OLR using AIC — if proportional odds assumption fails, use multinomial

**H3. Mixed effects logistic regression for gap**
- P(Unspecified) ~ Superpopulation + (1|Gene) + (1|Sample)
- Random effect for Gene accounts for gene-level baseline gap rates
- Random effect for Sample accounts for individual-level clustering

**H4. Survival/time-to-event analogy — gap accumulation**
- Frame as: across increasing allele frequency bins, when does evidence coverage "fail"?
- Plot: cumulative % Unspecified vs MAX_AF decile
- Do rare alleles (low MAX_AF) drive the Unspecified category, or do common alleles also lack evidence?

**H5. Random forest feature importance**
- Outcome: evidence_state (3-class)
- Predictors: Gene, Superpopulation, Copy, MAX_AF, IMPACT_int, Consequence_broad, Type_broad
- Random forest variable importance: which features most predict whether a variant is Observed vs Unspecified?

**H6. Clustering of gene × population profiles**
- Hierarchical clustering on the evidence_comp matrix (rows = gene×pop, cols = pct_observed, pct_imputed, pct_unspecified, mean_cpic_obs)
- Which gene × pop combinations cluster together? 
- Use for: identifying structurally similar gaps that could be addressed together

---

### GROUP I — COPY NUMBER VARIATION

**I1. CNV distribution by gene**
- Copy = 0 (deletion), 1 (normal), 2 (duplication), 3–8 (multiplication)
- Count: 64,495 Copy=0, 92,096 Copy=1, 3,875 Copy=2, 863 Copy≥3
- Per gene: which genes have the most CNV carriers?

**I2. CNV × superpopulation**
- CYP2D6 gene duplications are more common in certain populations (e.g. Oceanian, some AFR)
- Chi-squared: Copy category × Superpopulation per gene

**I3. CNV × CPIC score**
- Expected: Copy=0 → lower AS; Copy≥2 → higher AS
- Box plot: CPIC_Score by Copy number category per gene
- Flag Copy=0 with AS>0 (paradoxical — may indicate compound heterozygosity or CNV calling error)

**I4. CNV carriers and Unspecified status**
- Are diplotypes involving copy number variants more likely to be Unspecified?
- Cross-tab: Copy category × evidence_state

---

### GROUP J — NOVEL METRICS (Publishable contributions)

**J1. Evidence Debt Index**
- `EDI = n_unspecified × median(MAX_AF among unspecified rows)`
- Weights gap size by how common the uncharacterised variants are
- Ranks gene × pop combinations by absolute clinical burden, not just proportion

**J2. Imputation Reliability Score (IRS)**
- `IRS = (1 - CV_sentinel) × boundary_proximity_score × log10(n_observed)/3`
- Ranges 0–1: 1 = reliable imputation, 0 = unreliable
- Quantifies confidence in sentinel imputation per cell

**J3. Population Equity Deviation (PED)**
- Expected % Unspecified = overall % Unspecified if gaps were random
- `PED = actual_pct_unspecified - expected_pct_unspecified`
- Positive PED = this population is underserved relative to expectation
- Direct, quantified measure of evidence equity failure

**J4. Clinical Risk Score of Imputation**
- For each imputed row, score = `1 - boundary_proximity_normalised`
- Aggregate by gene: mean Clinical Risk Score
- High score = the gene's imputed values are dangerously close to phenotype thresholds

---

## VISUALISATION CATALOGUE

| Plot | Type | New? | What it shows |
|---|---|---|---|
| Evidence state heatmap (gene × pop) | Tile | ✅ existing | Composition overview |
| CPIC score certainty heatmap | Tile + opacity | ✅ existing | Score + confidence |
| Clinical gap map | Tile | ✅ existing | % Unspecified |
| Observed vs Imputed violin | Violin | ✅ existing | Score distributions |
| Score density by state + pop | Density | ✅ existing | Distribution overlap |
| Alluvial flow | Alluvial | ✅ existing | Gene→State→Phenotype |
| MAR forest plot | Forest | ✅ existing | Missingness predictors |
| Sentinel calibration | Point+error | ✅ existing | Sentinel values |
| OLR coefficients | Forest | ✅ existing | Phenotype predictors |
| Gap index lollipop | Lollipop | ✅ existing | Gap ranking |
| **Activity score spike plot** | Bar+line | 🆕 new | Discrete AS values + phenotype zones |
| **Phenotype boundary risk map** | Density+rect | 🆕 new | Where imputed sentinels fall vs thresholds |
| **Radar chart by gene** | Spider | 🆕 new | Population coverage equity per gene |
| **Evidence debt waterfall** | Waterfall | 🆕 new | Cumulative gap by priority |
| **Population equity deviation** | Diverging bar | 🆕 new | Which pops are underserved |
| **IRS heatmap** | Tile | 🆕 new | Imputation reliability per cell |
| **2×2 gap priority matrix** | Scatter | 🆕 new | Gap size vs imputation quality |
| **Individual PGx profile heatmap** | Tile (sample×gene) | 🆕 new | Per-person multi-gene phenotype |
| **Consequence type × CPIC score** | Violin | 🆕 new | VEP consequence vs activity |
| **CNV × CPIC score** | Box | 🆕 new | Copy number vs activity |
| **Population AF heatmap** | Tile | 🆕 new | AFR/AMR/EAS/EUR/SAS_AF per variant |
| **Coverage QC plot** | Histogram | 🆕 new | Sequencing depth distribution |
| **Ternary composition** | Ternary | ✅ existing | 3-state simplex |
| **Cohen's d displacement** | Bar | ✅ existing | Imputation bias per gene |

---

## RECOMMENDED PRIORITY ORDER

### Tier 1 — High impact, feasible now
1. 4-tier framework (split indeterminate from Unspecified) — major conceptual upgrade
2. Phenotype boundary proximity analysis — clinically critical
3. Activity score spike plot — statistically correct replacement for density
4. Population equity deviation chart — publishable equity metric
5. CNV × evidence state analysis — uses Copy column you haven't exploited

### Tier 2 — Medium effort, high value
6. Sub-population level gap analysis (Population code, not just superpopulation)
7. PUBMED citation density ~ evidence state
8. Per-sample variant burden and multi-gene PGx profiles
9. Imputation error simulation (held-out validation of sentinel)
10. Random forest feature importance for evidence state prediction

### Tier 3 — Exploratory / supplementary
11. SIFT/PolyPhen vs CPIC score (small n, report as supplementary)
12. gnomAD vs 1000G allele frequency concordance
13. Ti/Tv ratio per gene
14. Clustering of gene × population evidence profiles
15. ClinVar × VEP IMPACT cross-tabulation

---

## KEY COLUMNS YOU ARE NOT CURRENTLY USING

| Column | Analyses it enables |
|---|---|
| Copy | CNV analysis (Groups I, B5), AS validation |
| Coverage | Sequencing quality filter, QC plots |
| Type | Ti/Tv ratio, indel vs SNP stratification |
| Effect | Splice defect analysis, amino acid effects |
| dbSNP | Novel variant identification (no rsID = novel) |
| Population code | Sub-population gap analysis, within-superpop heterogeneity |
| AFR_AF / AMR_AF / EAS_AF / EUR_AF / SAS_AF | Population differentiation (FST-proxy), allele enrichment |
| MAX_AF_POPS | Which population has highest AF — equity weighting |
| PUBMED | Literature coverage ~ evidence state |
| PHENO | ClinVar phenotype cross-tab |
| HGVSc | Transcript-level variant annotation |
| Consequence | VEP consequence × CPIC phenotype |
| IMPACT | Already used in code but not yet in visualisations |
| BIOTYPE | lncRNA variants (22 rows) — worth flagging |
