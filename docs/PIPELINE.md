# Pipeline — stage-by-stage

Every script, in execution order, with its real inputs and outputs.
Paths in the original scripts are absolute (`/mnt/d/pgx_proj/...`, WSL style).
Set `PROJECT_DIR` at the top of each shell script, or export it, before running.

---

## Stage 1 — Data acquisition · `01_data_acquisition/`

| # | Script | Input | Output | Notes |
|---|---|---|---|---|
| 00 | `00_setup_env.sh` | — | conda env `pgx_proj` | python 3.11, pandas, numpy, samtools, bcftools, GNU parallel, plotly, seaborn, jupyter; then `pip install aldy` |
| 01 | `01_setup_reference.sh` | EBI FTP | `Reference/BAM_Reference_Genome/GRCh38_full_analysis_set_plus_decoy_hla.fa(+.fai)`, `urls.txt` | ~3.2 GB. Also parses `1000G_2504_high_coverage.sequence.index` into the CRAM URL list |
| 02 | `02_setup_vep_cache.sh` | Ensembl | `Reference/VEP_Cache/homo_sapiens/` | runs `INSTALL.pl -a c -s homo_sapiens -y GRCh38 --CONVERT` inside the VEP container; ~25 GB |
| 03 | `03_download_metadata.sh` | IGSR API | `Metadata/1000G_Master_Metadata.tsv` | sample → sex, population code, superpopulation code |
| 04a | `04a_download_bams_genes1_6.sh` | `urls.txt` | `Data/BAM/<GENE>/<sample>.bam(.bai)` | first six genes (DPYD, UGT1A1, TPMT, CYP2C19, NUDT15, CYP2D6) |
| 04b | `04b_download_bams_genes7_12.sh` | `urls.txt` | same | remaining six (CYP2C9, SLCO1B1, CYP2B6, CYP3A5, CYP4F2, NAT2). **Coordinates = Aldy's internal gene coordinates ± 3000 bp** — this padding matters; slices cut to the bare gene body make Aldy fail on copy-number regions |
| 05 | `05_download_vcfs_12genes.sh` | 1000G phased panel | `Data/VCF/<GENE>/<GENE>_1000G.vcf` | `bcftools view -r` against `20220422_3202_phased_SNV_INDEL_SV`; uses `http://` deliberately — `https://` drops connections on long ranged reads |
| 06 | `06_validate_downloads.sh` | the BAMs | pass/fail log | `samtools quickcheck` + read count per file |

**Runtime:** days, dominated by 2,504 samples × 12 genes of ranged CRAM reads.

---

## Stage 2 — Genotyping & annotation · `02_genotyping_annotation/`

| # | Script | Input | Output |
|---|---|---|---|
| 01a/b | `01a_run_aldy_genes1_6.sh`, `01b_run_aldy_genes7_12.sh` | per-gene BAMs | `Results/Aldy/<GENE>/<sample>_<GENE>.tsv` |
| 02 | `02_combine_aldy_calls.py` | all Aldy TSVs | `Results/Aldy/Combined_result/Master_Aldy_Dataset_12genes_final.tsv` |
| 03 | `03_merge_demographics.py` | master Aldy + `1000G_Master_Metadata.tsv` | `Results/Demographics/Final_Dataset_with_Demographics_12_genes_final.tsv` |
| 04 | `04_run_vep.sh` | per-gene VCFs | `Results/VEP/<GENE>/<GENE>_Full_Annotation.tsv` |
| 05 | `05_merge_vep_annotations.py` | demographics TSV + all VEP TSVs | **`Results/Final/Final_Annotated_Dataset_all_info_vep_12genes.tsv`** |
| 05b | `05b_merge_vep_minimal.py` | same | `Final_Annotated_Dataset_12genes.tsv` — a reduced-column variant, kept for reference |

The Aldy call:

```bash
aldy genotype -p illumina -g "$GENE" --genome hg38 \
     -n "$CN_REGION" --param novel=True -o "$OUT" "$BAM"
```

The VEP call:

```bash
docker run --rm \
  -v "$VEP_CACHE_DIR:/opt/vep/.vep" -v "$VCF_BASE_DIR:/analysis" \
  -v "$REF_DIR:/reference"          -v "$VEP_OUT_BASE:/output" \
  ensemblorg/ensembl-vep:latest vep \
  -i "/analysis/$GENE/${GENE}_1000G.vcf" -o "/output/$GENE/${GENE}_Full_Annotation.tsv" \
  --format vcf --fasta "/reference/GRCh38_full_analysis_set_plus_decoy_hla.fa" \
  --species homo_sapiens --assembly GRCh38 \
  --offline --cache --tab --force_overwrite --everything --pick
```

`--everything` is what produces SIFT, PolyPhen, the per-population allele
frequencies and the gnomAD columns; `--pick` collapses to one consequence per
variant, which is why `SYMBOL`/`Consequence`/`IMPACT` are ~54 % missing (Aldy
reports allele-level rows that have no single matching VEP consequence line).

**Output of stage 2 is the pivot point of the whole project:**
161,330 rows × 44 columns. Column-level missingness is documented in
`docs/COLUMNS.txt`; the full profile and the rationale for every downstream
decision is in `docs/Dataset_Analysis_Map.md`.

---

## Stage 3 — Imputation & CPIC enrichment · `03_imputation_enrichment/`

### 3a · PolyPhen / SIFT imputation (R)

`01_polyphen_decision_tree.R` derives the rule hierarchy; `02_polyphen_imputation.R`
applies it.

- **Problem:** `SIFT` and `PolyPhen` are 98.6 % missing at the row level — only
  2,268 rows carry a score. Dropping them loses the only functional-prediction
  signal in the dataset.
- **Method:** a rule-based hierarchy over `IMPACT`, `SIFT`, `CLIN_SIG`, allele
  frequency and `Consequence`, which adds two new columns and **leaves the
  original `PolyPhen` column untouched**:
  - `PolyPhen_score` — numeric score parsed out of `probably_damaging(0.965)`
  - `PolyPhen_class` — `probably_damaging | possibly_damaging | benign | unknown`
- **In:** `Final_Annotated_Dataset_all_info_vep_12genes.tsv`
- **Out:** `12_Gene_polyphen_added.tsv` → renamed downstream to
  `output_imputed_col_sep.tsv` (the `_col_sep` variant separates compound VEP
  columns so pandas reads them cleanly)

### 3b · Three-tier CPIC enrichment (Python)

`03_cpic_enrichment.ipynb` — the analytical heart of the project.

`CPIC_Score` is missing for 100,016 of 161,330 rows (62 %), and `CPIC_Feature` is
`"Unspecified"` for ~39,000. That is not noise: it means CPIC has never
characterised that diplotype, so no prescribing guidance exists for a real
patient carrying it.

| Tier | Method | Effect |
|---|---|---|
| 1 | **Deterministic lookup.** `"Unspecified"` → `NaN`, then fill from the CPIC diplotype→phenotype/score table | missing scores 100,016 → 59,964 |
| 2 | **Bi-directional statistical bridge.** Two conditional-probability maps built from Tier-1-known rows: Gene+Feature → probable Score, and Gene+Score → probable Feature | missing scores 59,964 → 44,829 |
| 3 | **Random Forest ensemble** for rows missing *both* fields ("double NaNs"), trained on the variant-level features after dropping identifier/noise columns | remaining gap closed |

- **In:** `output_imputed_col_sep.tsv`, `data/reference/clinpgx/*.tsv`
- **Out:** `Enriched.csv`
- `00_combine_clinpgx_tables.ipynb` merges the 12 per-gene ClinPGx Level 1A
  annotation exports into one lookup table first.

> **Note on the notebook's first cell:** it imports `from streamlit import title`,
> a leftover from an abandoned dashboard. It is unused — delete the line rather
> than installing streamlit.

---

## Stage 4 — Statistical testing · `04_statistical_analysis/`

`01_stat_pipeline_umap.ipynb`, reading `Enriched.csv`.

| Test | Question | Result |
|---|---|---|
| **Chi-Square of independence** — `CPIC_Feature` × `Superpopulation code` | Is *which* phenotype you get linked to ancestry? | *p* = 1.16 × 10⁻¹⁹⁰. Standardised residuals are plotted as a bubble chart to show *which* cells drive the signal |
| **Kruskal-Wallis** — `CPIC_Score` by superpopulation | Is phenotype *severity* linked to ancestry? | *p* = 1.11 × 10⁻¹⁶⁸ |
| **Random Forest classifier** | Can demographics + basic variant features substitute for genotyping? | 66 % accuracy ceiling; 21–23 % precision on rapid/ultrarapid despite aggressive class weighting |
| **UMAP** over raw biological features (`PolyPhen_score`, `SIFT_score`, `AF`, …) | Does ancestry cluster metabolic risk? | No. Within-superpopulation scatter across the whole landscape; tight single-phenotype clusters containing mixed ancestries |

`00_dataset_summary.R` regenerates the machine-readable dataset profile used in
the report.

**This is where the submitted project's argument closes.** The three results in
sequence say: the ancestry signal is real → it cannot be exploited by a model →
therefore only direct sequencing is safe.

---

## Stage 5 — Visualisation · `05_visualisation/`

R scripts, run against `Enriched.csv` / the imputed TSV. Figures land in
`results/figures/`.

| Script | Figure |
|---|---|
| `01_gene_panel.R` | the 12-gene panel overview |
| `02_alluvial.R`, `03_alluvial_normalised.R` | gene → CPIC feature → superpopulation flows; the normalised version removes the gene-size imbalance (CYP2D6 is 41,305 rows, TPMT 310) |
| `04_bubble_and_stacked.R` | standardised Chi-Square residuals; stacked phenotype composition |
| `05_correlation_matrix.R` | mixed-type association matrix (Cramér's V / η² / Spearman as appropriate) |
| `06_cpic_analysis.R`, `07_cpic_analysis_extended.R` | CPIC score distributions, heatmaps, evidence-gap views |
| `08–10_alluvial_*.R` | variant-flow plots before/after the PolyPhen decision tree |

---

## Stage 6 — Economic analysis (extended work) · `06_economic_analysis/`

Not part of the submitted presentation. This asks the follow-on question: if
universal pre-emptive screening is biologically necessary, is it affordable?

### 6a · Python HEOR break-even model
`python_heor/01_breakeven_heor_model.ipynb`

A scenario engine over a 300,000-patient rollout and over the 161,330-record
cohort, with three parameter sets (Base / Conservative-high-barrier /
Optimistic-streamlined). Parameters are anchored to the U-PGx **PREPARE** trial
and published HEOR literature, cited inline in the notebook.

Three outputs, which together make the argument:

1. **Break-even (payer perspective)** — cumulative test cost vs. realised ADR
   avoidance, with the break-even patient count marked.
2. **Sensitivity stress test** — net-savings curves for all three scenarios on
   one axis, showing the programme is economically resilient to assumption changes.
3. **Macroeconomic / societal view** — the payer runs a deficit at the cohort
   size where society is already net-positive. This is the market-failure framing:
   the entity that pays for the test is not the entity that captures the savings.

`results/figures/20–22_*.png`

### 6b · R pharmacoeconomic microsimulation
`r_microsimulation/` — three files, in order of development:

| File | What it is |
|---|---|
| `01_microsimulation_6gene_prototype.Rmd` | hand-rolled individual lifetime simulation, oncology 6-gene. Phases 1–6B: patient profiles → parameter matrices → phenocopy engine → lifetime loop → cohort ICER table → PSA → CE plane / CEAC |
| `02_microsimulation_6gene_incidence.Rmd` | adds realistic disease incidence: sex-conditional, age-scaled, mutually exclusive primary cancers anchored to GLOBOCAN 2022 (Germany) |
| `03_microsimulation_12gene_hesim.Rmd` | **the current model.** Refactored onto `hesim`: a 6-state discrete-time state-transition model with the C++ engine, four strategies (Untested / SingleGene / Panel12 / WGS), and PSA via `define_rng()` / `eval_rng()` instead of manual mutation |

Shared structure of `03`:

| Phase | Content |
|---|---|
| 1 | Build patient profiles from the real dataset — one row per individual (n ≈ 2,504), phenotype and allele per gene, sex, superpopulation, age. **Input: `Final_Annotated_Dataset_all_info_vep_12genes.tsv`** |
| 1B | Assign disease incidence (GLOBOCAN DE 2022) |
| 2 | Evidence-based parameter matrices: ADR probabilities per drug × phenotype; EQ-5D utility weights; costs in EUR 2026 anchored to German DRG / GKV and PREPARE |
| 3 | `hesim_data()` construction — strategy, patient and state index tables |
| 4 | Transition-probability engine |
| 5 | Build the DTSTM and run |
| 6 | Probabilistic sensitivity analysis |
| 7 | CE plane, CEAC, NMB → `results/figures/10–14_*.png` |

The Rmd header documents *why* a DTSTM rather than hesim's native iCTSTM: the
clinical evidence is parameterised as annual transition probabilities, patient
heterogeneity enters via a phenotype × drug lookup rather than an exponential
hazard, and SingleGene reactive testing needs a one-shot upfront cost that is
cleanest as a patient-table covariate.

Gene → primary drug mappings (ClinPGx Level 1A) are listed in the header of
`03_microsimulation_12gene_hesim.Rmd`.

---

## Known caveats

1. **Hard-coded absolute paths.** Most scripts contain `/mnt/d/pgx_proj/...` or
   `D:\...`. They were written to run in place. Set `PROJECT_DIR` and fix the
   Python/R load paths before running on another machine — this is the single
   biggest barrier to someone else reproducing the work.
2. **Three dead columns.** `Code` and `Status` are 100 % missing, `SolutionID` is
   constant = 1. Drop them.
3. **`EUR,AFR` superpopulation.** 44 rows carry an ambiguous two-value
   superpopulation code and are removed at the top of every analysis notebook.
4. **`Copy` semantics.** `Copy` is the per-allele copy number from Aldy, not the
   diplotype's total, and ranges 0–8. 863 rows have Copy ≥ 3 (duplication
   carriers) — these drive the rare high activity scores (AS = 4.0 / 4.5).
5. **Duplicate-version files.** The original project directory carried several
   near-identical copies of the hesim Rmd and the stats scripts. Only the latest
   of each was brought into this repository.
