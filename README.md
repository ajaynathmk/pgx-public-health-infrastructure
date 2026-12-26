# Precision Medicine as Public Health Infrastructure

**A statistical, biological and health-economic case study for individualized pharmacogenomic testing**

Ajaynath Meethal Kandy · Nishant Thalwal
M.Sc. Life Science Informatics, Deggendorf Institute of Technology (TH Deggendorf)
Supervisor: Prof. Dr. Javier Valdes

---

## What this project asks

Can medicine be precise when dosing decisions are made from population averages?

We build a reproducible pipeline from raw 1000 Genomes sequence data to a full
health-economic evaluation, and answer three questions in sequence:

1. **Is metabolizer phenotype statistically linked to genetic ancestry?**
   Yes — Chi-Square *p* = 1.16 × 10⁻¹⁹⁰, Kruskal-Wallis *p* = 1.11 × 10⁻¹⁶⁸.
2. **Can a machine-learning "software shortcut" replace physical genotyping?**
   No — a Random Forest plateaus at 66 % accuracy, with precision collapsing to
   21–23 % for the clinically critical rapid/ultrarapid classes.
3. **Is ancestry a safe proxy for an individual's metabolic risk?**
   No — UMAP over the raw variant features shows individuals from one
   superpopulation scattered across the entire landscape, and single-phenotype
   clusters containing mixed ancestries.

The conclusion — population-level dosing rules are statistically real but
individually unsafe — is then stress-tested economically: **is universal
pre-emptive PGx screening actually affordable?** (See stage 6.)

## Data at a glance

| | |
|---|---|
| Source | 1000 Genomes Project, high-coverage 2,504-sample panel (GRCh38) |
| Gene panel | 12 CPIC Level 1A pharmacogenes |
| | `DPYD` `UGT1A1` `TPMT` `NUDT15` `CYP2D6` `CYP2C19` `CYP2C9` `CYP2B6` `CYP3A5` `SLCO1B1` `CYP4F2` `NAT2` |
| Final dataset | 161,330 variant-level records × 44 columns |
| Populations | 5 superpopulations (AFR, AMR, EAS, EUR, SAS), 26 sub-populations |
| Genotyping | Aldy 4.x star-allele calling |
| Annotation | Ensembl VEP (offline cache, `--everything --pick`) |
| Key gap | `CPIC_Score` is missing for **62 %** of records — the core finding, not a data-quality problem |

---

## The flow, start to end

```
                                RAW PUBLIC DATA
   1000 Genomes CRAM/BAM ──┐   1000 Genomes VCF ──┐   IGSR metadata ──┐
                           │                      │                   │
┌──────────────────────────▼──────────────────────▼───────────────────▼──────────┐
│ STAGE 1 — DATA ACQUISITION                              01_data_acquisition/    │
│ conda env · GRCh38 reference · VEP cache · per-gene BAM slices · per-gene VCFs  │
└──────────────────────────┬──────────────────────┬───────────────────────────────┘
                           │                      │
              ┌────────────▼───────────┐  ┌───────▼─────────────┐
              │ Aldy star-allele calls │  │ VEP functional      │   STAGE 2
              │ (diplotype, CPIC_Score)│  │ annotation          │   02_genotyping_
              └────────────┬───────────┘  └───────┬─────────────┘   annotation/
                           │   + demographics     │
                           └──────────┬───────────┘
                                      ▼
                  Final_Annotated_Dataset_all_info_vep_12genes.tsv
                            161,330 × 44   ← the pipeline's pivot point
                                      │
┌─────────────────────────────────────▼──────────────────────────────────────────┐
│ STAGE 3 — IMPUTATION & CPIC ENRICHMENT              03_imputation_enrichment/   │
│  3a  PolyPhen/SIFT rule-based imputation (R)  → output_imputed_col_sep.tsv      │
│  3b  Three-tier CPIC enrichment (Python):                                       │
│        Tier 1  deterministic CPIC lookup                                        │
│        Tier 2  bi-directional conditional-probability bridge                    │
│        Tier 3  Random Forest ensemble for the remaining "double NaNs"           │
│                                               → Enriched.csv                    │
└─────────────────────────────────────┬──────────────────────────────────────────┘
                                      │
        ┌─────────────────────────────┼─────────────────────────────┐
        ▼                             ▼                             ▼
┌───────────────────┐   ┌─────────────────────────┐   ┌─────────────────────────┐
│ STAGE 4           │   │ STAGE 5                 │   │ STAGE 6                 │
│ STATISTICAL       │   │ VISUALISATION           │   │ ECONOMIC ANALYSIS       │
│ TESTING           │   │ (R / ggplot2)           │   │                         │
│ · Chi-Square      │   │ · gene panel            │   │ 6a Python HEOR          │
│ · Kruskal-Wallis  │   │ · alluvial flows        │   │    break-even model     │
│ · Random Forest   │   │ · bubble / stacked      │   │ 6b R microsimulation    │
│ · UMAP            │   │ · correlation matrix    │   │    (hesim CTSTM/DTSTM)  │
└───────────────────┘   └─────────────────────────┘   └─────────────────────────┘
        │                             │                             │
        └─────────────────────────────┴──────────────┬──────────────┘
                                                     ▼
                          Report · Presentation · CE planes · CEAC · NMB
```

**Where it starts:** `01_data_acquisition/00_setup_env.sh` — nothing but a machine
with conda, Docker and ~1 TB of free disk.

**Where the submitted project ends:** stage 4, at the UMAP plot. Everything through
stage 5 is what was presented to Prof. Valdes (`docs/Presentation.pdf`,
`docs/Project_Report.docx`, `notebooks/submitted_analysis_notebook.ipynb`).

**Where the repository ends:** stage 6 — the extended work. The presented project
argued *that* universal screening is biologically necessary; the economic analysis
asks whether it is *payable*, using the same 161,330-record cohort as the patient
population for a lifetime microsimulation.

> **Work in progress:** the R microsimulation (stage 6b, `hesim`) is not finished.
> Its code is included for transparency, and no results from it should be cited.

---

## Repository layout

```
├── 01_data_acquisition/        Shell — download and prepare all public inputs
├── 02_genotyping_annotation/   Shell + Python — Aldy, VEP, merges
├── 03_imputation_enrichment/   R + Jupyter — PolyPhen imputation, 3-tier CPIC enrichment
├── 04_statistical_analysis/    Jupyter — Chi-Square, Kruskal-Wallis, Random Forest, UMAP
├── 05_visualisation/           R — ggplot2 / ggalluvial figure scripts
├── 06_economic_analysis/
│   ├── python_heor/            Break-even & sensitivity model (payer vs. society)
│   └── r_microsimulation/      hesim state-transition models (unfinished)
├── notebooks/                  The single merged notebook as submitted
├── data/
│   ├── reference/clinpgx/      CPIC/ClinPGx Level 1A gene–drug annotations (versioned)
│   ├── samples/                200-individual sample of the final dataset (3.7 MB)
│   └── processed/              (gitignored — regenerated by stages 1–3)
├── docs/                       Report, presentation, speaking script, methodology notes
├── results/
│   ├── figures/                Key published figures
│   └── tables/                 Summary tables
├── environment.yml             Conda environment (pipeline + analysis)
├── requirements.txt            Python packages (pip route)
├── install_r_packages.R        R dependencies
└── data/README.md              How to obtain / regenerate every dataset
```

---

## Requirements

### System

| Requirement | Why |
|---|---|
| Linux or WSL2 | the shell pipeline assumes a POSIX shell; it was developed on WSL2 |
| Docker | Ensembl VEP runs from `ensemblorg/ensembl-vep:latest` |
| ~1 TB free disk | GRCh38 reference (~3.2 GB) + VEP cache (~25 GB) + 2,504 × 12 BAM slices |
| conda / micromamba | environment creation |
| Fast, stable network | thousands of ranged downloads from the EBI FTP mirror |

### Command-line tools

`samtools` · `bcftools` · `tabix` · `wget` · `curl` · `GNU parallel` · `aldy` (4.x) · Docker

### Python (3.10–3.11)

`pandas` `numpy` `scipy` `scikit-learn` `matplotlib` `seaborn` `umap-learn` `rpy2` `jupyter`

### R (≥ 4.2)

`tidyverse` `data.table` `purrr` `ggplot2` `ggalluvial` `ggcorrplot` `ggpubr` `ggrepel`
`patchwork` `scales` `viridis` `broom` `gt` `MASS` `hesim` `DiagrammeR` `DiagrammeRsvg` `rsvg`

### Install

```bash
# Option A — conda (recommended: gives you samtools/bcftools too)
conda env create -f environment.yml
conda activate pgx

# Option B — pip, if the CLI tools are already on your PATH
pip install -r requirements.txt

# R packages
Rscript install_r_packages.R
```

---

## Quickstart (without re-running the 1 TB pipeline)

Stages 1–2 take days and require the full download. To explore the analysis directly:

```bash
jupyter lab
# then open, in order:
#   03_imputation_enrichment/03_cpic_enrichment.ipynb
#   04_statistical_analysis/01_stat_pipeline_umap.ipynb
#   06_economic_analysis/python_heor/01_breakeven_heor_model.ipynb
```

Point the input path at `data/samples/final_annotated_dataset_SAMPLE_200individuals.tsv`
for a fast run, or at the full dataset (see `data/README.md`) to reproduce the
published numbers. The economic models in `06_economic_analysis/` need the full
cohort to reproduce the reported ICERs.

---

## Detailed stage-by-stage walkthrough

See **[docs/PIPELINE.md](docs/PIPELINE.md)** — exact inputs, outputs, commands and
runtimes for every script, plus the two known caveats about path hard-coding and
the `Copy` column.

## Data availability

No large data file is tracked in this repository. `data/README.md` explains how to
regenerate every intermediate, and where the final annotated dataset is archived.

## Citation

See `CITATION.cff`.

## License

Code is released under the MIT License (`LICENSE`). The underlying 1000 Genomes
data are open access; CPIC/ClinPGx annotations are redistributed under their own
terms — see `data/reference/clinpgx/`.
