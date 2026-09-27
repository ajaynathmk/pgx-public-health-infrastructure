# Data

**Nothing large is tracked in this repository.** This file explains what exists,
how big it is, and how to get or regenerate each piece.

## What *is* committed

| Path | Size | What |
|---|---|---|
| `reference/clinpgx/*.tsv` | ~20 KB | CPIC / ClinPGx Level 1A clinical annotation exports, one per gene. Small, hand-curated, and hard to re-fetch at a fixed version — so they are versioned here. |
| `samples/final_annotated_dataset_SAMPLE_200individuals.tsv` | 3.7 MB | A stratified sample of the final dataset: 200 individuals (40 per superpopulation, seed 42), all 12 genes, all 44 columns, 12,658 rows. Enough to run stages 3b–4 end to end and get the right shape of every plot. |
| `../docs/COLUMNS.txt` | 4 KB | Every column of the final dataset with dtype and missingness. |

## What is *not* committed, and why

| Data | Approx. size | Why not |
|---|---|---|
| GRCh38 reference genome + index | 3.2 GB | Public; `01_data_acquisition/01_setup_reference.sh` fetches it |
| Ensembl VEP offline cache | ~25 GB | Public; `02_setup_vep_cache.sh` builds it |
| Per-gene BAM slices (2,504 × 12) | several hundred GB | Derived; regenerate with `04a`/`04b` |
| Per-gene VCFs | ~GB | Derived; regenerate with `05` |
| Aldy per-sample calls (~1,800 files) | ~200 MB | Derived; regenerate with `02_genotyping_annotation/01a`,`01b` |
| `Master_Aldy_Dataset_12genes_final.tsv` | ~15 MB | Intermediate |
| `Final_Dataset_with_Demographics_12_genes_final.tsv` | ~22 MB | Intermediate |
| **`Final_Annotated_Dataset_all_info_vep_12genes.tsv`** | **53 MB** | The canonical output of stage 2 — see below |
| `output_imputed_col_sep.tsv` | ~29 MB | Stage 3a output |
| `Enriched.csv` | ~25 MB | Stage 3b output — the analysis input |

### On the 53 MB final dataset

It is tempting to commit it, since it is the one file everything downstream
depends on. It is deliberately left out:

- GitHub warns above 50 MB and hard-blocks at 100 MB per file. At 53 MB it
  would clear the block but sit right on the warning line, and a single future
  re-run that adds columns pushes it over.
- Git stores every version of a binary-ish file in full. Two or three updates
  and the clone is 200 MB for a repository whose code is under 1 MB.
- Git LFS moves the problem rather than solving it: the free tier is 1 GB of
  storage and 1 GB of bandwidth per month, which is roughly nineteen clones.

The committed 200-individual sample gives a reader a runnable repository, and
the full file belongs in a data archive with a DOI rather than in git.

**To publish the full dataset:** upload it to [Zenodo](https://zenodo.org)
(free, accepts up to 50 GB per record, issues a DOI, and links to a GitHub
release automatically). Then record it here:

```
Full annotated dataset (161,330 × 44):
  DOI:  10.5281/zenodo.XXXXXXX
  File: Final_Annotated_Dataset_all_info_vep_12genes.tsv  (53 MB)
```

and add the DOI badge to the top of `README.md`. Zenodo also makes the dataset
citable independently of the code, which is the right shape for a thesis
appendix.

## Regenerating everything from scratch

```bash
# Stage 1 — acquisition (days; ~1 TB of disk)
bash 01_data_acquisition/00_setup_env.sh
bash 01_data_acquisition/01_setup_reference.sh
bash 01_data_acquisition/02_setup_vep_cache.sh
bash 01_data_acquisition/03_download_metadata.sh
bash 01_data_acquisition/04a_download_bams_genes1_6.sh
bash 01_data_acquisition/04b_download_bams_genes7_12.sh
bash 01_data_acquisition/05_download_vcfs_12genes.sh
bash 01_data_acquisition/06_validate_downloads.sh

# Stage 2 — genotyping & annotation (days)
bash   02_genotyping_annotation/01a_run_aldy_genes1_6.sh
bash   02_genotyping_annotation/01b_run_aldy_genes7_12.sh
python 02_genotyping_annotation/02_combine_aldy_calls.py
python 02_genotyping_annotation/03_merge_demographics.py
bash   02_genotyping_annotation/04_run_vep.sh
python 02_genotyping_annotation/05_merge_vep_annotations.py

# Stage 3 — imputation & enrichment (minutes)
Rscript 03_imputation_enrichment/02_polyphen_imputation.R
jupyter nbconvert --execute 03_imputation_enrichment/03_cpic_enrichment.ipynb
```

Every script currently carries absolute paths from the machine it was developed
on (`/mnt/d/pgx_proj/...`). Set `PROJECT_DIR` in the shell scripts and adjust the
`read_csv` / `read_tsv` paths in the Python and R files before running.

## Sources

| Source | URL |
|---|---|
| 1000 Genomes high-coverage panel | `ftp://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/` |
| Phased SNV/INDEL/SV panel | `.../working/20220422_3202_phased_SNV_INDEL_SV/` |
| GRCh38 reference | `.../technical/reference/GRCh38_reference_genome/` |
| IGSR sample metadata | `https://www.internationalgenome.org/api/beta/sample/_search/igsr_samples.tsv` |
| CPIC guidelines | `https://cpicpgx.org` |
| ClinPGx / PharmGKB annotations | `https://www.clinpgx.org` |
| Ensembl VEP | `https://www.ensembl.org/info/docs/tools/vep/` |
| Aldy | `https://github.com/0xTCG/aldy` |
