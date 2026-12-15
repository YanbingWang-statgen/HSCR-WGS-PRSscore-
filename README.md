# HSCR-WGS-PRSscore

Code, summary-level weights, and anonymized polygenic risk score (PRS) outputs for the manuscript:

> **Pathway-informed polygenic risk score framework integrating rare and common variants improves genetic risk prediction for Hirschsprung Disease**

## Summary of Weights

### 1. Common-Variant PRS (`weights/S8_combined_weights.tsv`)

The 11-SNP common-variant PRS uses the published combined log-odds effect weights from Zhong et al. (*eBioMedicine* 2025;115:105680, doi:10.1016/j.ebiom.2025.105680, Supplementary Table 8, "11 SNP Combined"). Effect alleles are aligned automatically to the counted allele in PLINK `.raw` genotype files via `scripts/scoring.R` and `generate_prs_scores.R`.

Formula:

```r
common_PRS.SLC = ((G - 2 * allele_frequency) %*% aligned_beta) / 2
```

Missing common-variant genotypes are imputed to the allele frequency before centering.

### 2. Rare-Variant Pathway PRS (`weights/Table1_training_results.tsv`)

Rare-variant pathway weights were estimated in the independent targeted-sequencing training cohort (150 HSCR cases, 288 controls) via logistic regression adjusting for `PC1`, `PC2`, and the S8 common-variant PRS (`scripts/training.R`):

- `RET` (`RET_prs.SLC`): `0.669123843729635` (OR = 1.953, 95% CI: 1.290 to 3.008)
- `EDNRB` (`EDNRB_prs.SLC`): `0.701024248864961` (OR = 2.016, 95% CI: 0.932 to 4.500)
- `TF` (`transcription_factor_prs.SLC`): `2.25674828160186` (OR = 9.552, 95% CI: 1.358 to 94.208)
- `NRG1` (`NRG1_prs.SLC`): `0.439009962058479` (OR = 1.551, 95% CI: 0.886 to 2.727)

Within each discovery analysis set (`all`, n = 1,033; `long_only`, n = 590), pathway PRS values are computed as:

```r
pathway_prs = ((pathway_allele_count - mean_pathway_allele_count) * beta) / 2
```

Summed rare scores:

- `rarePRS.SLC = RET_prs.SLC + EDNRB_prs.SLC`
- `rarePRS.SLC3 = RET_prs.SLC + EDNRB_prs.SLC + transcription_factor_prs.SLC`
- `rarePRS.SLC4 = RET_prs.SLC + EDNRB_prs.SLC + transcription_factor_prs.SLC + NRG1_prs.SLC`

## Repository Structure

```text
.
├── generate_prs_scores.R                   # Regenerates common, rare pathway, and combined PRS tables
├── weights/
│   ├── S8_combined_weights.tsv             # Published 11-SNP common-variant weights (Zhong et al. 2025, Suppl Table 8)
│   └── Table1_training_results.tsv         # Summary-level training cohort pathway weights (Table 1)
├── results/                                # Anonymized S8 PRS outputs for the discovery cohort (n = 1,033)
│   ├── all.common_prs_scores.tsv
│   ├── all.rare_variant_prs_scores.tsv
│   ├── all.prs_scores.tsv
│   ├── long_only.common_prs_scores.tsv
│   ├── long_only.rare_variant_prs_scores.tsv
│   ├── long_only.prs_scores.tsv
│   ├── prs_score_parameters.tsv
│   ├── prs_score_summary.tsv
│   └── prs_score_manifest.tsv
├── scripts/
│   ├── scoring.R                           # Allele-aligned S8 beta helper and trained pathway weight loader
│   ├── training.R                          # Training cohort pathway logistic regressions and separation checks
│   ├── separation.py                       # Linear-program separation check called by training.R
│   ├── discovery.R                         # Discovery cohort pathway effects, AIC/BIC, Figure 2A & 2D
│   ├── curves.R                            # Held-out CV ROC and precision-recall curves (Figures 2B & 2C)
│   ├── plot_S1_S2.R                        # Supplementary Figures S1 (PRS histograms) and S2 (fixed-ratio CV ROC/PRC)
│   ├── supplements.sh                      # Batch runner for all sensitivity analyses
│   └── verify.R                            # End-to-end numerical and multiplicity audit script
└── analyses/
    ├── primary_cv/
    │   ├── run_cv.R                        # Primary 5-fold x 10-repeat CV (global, dedicated L-HSCR/TCA, pooled burden)
    │   ├── add_paired_p_values.R           # Paired stratified bootstrap p-values and Holm adjustment
    │   └── ridge_four_pathways/
    │       └── run_ridge_cv.R              # Nested ridge-penalized 4-pathway logistic regression CV
    ├── training_transfer/
    │   └── run_transfer.R                  # Fixed training-to-discovery weight transfer evaluation
    ├── gene_ablation/
    │   └── run_gene_cv.R                   # Single-gene ablation and pathway-level sensitivity CV
    ├── variant_masks/
    │   ├── run_mask_cv.R                   # Functional variant mask sensitivity CV (CADD >= 20, pLoF, etc.)
    │   └── cadd25_extension/
    │       └── run_cadd25_cv.R             # Extended CADD >= 25 mask sensitivity CV
    └── clinical_sensitivity/
        ├── run_clinical_cv.R               # Clinical subgroup and syndromic exclusion sensitivity CV
        └── sex_adjusted_global/
            └── run_sex_global_cv.R         # Sex-adjusted global CV sensitivity analysis
```

## Privacy and Data Access

Individual-level whole-genome sequencing genotypes (`.raw`), clinical phenotype files (`.ped`), and sample-level intermediate `.rds` objects are not included in this repository due to participant privacy restrictions.

All individual-level score tables in `results/` use randomly generated 9-digit numeric identifiers in `Sample_ID`. Original sample identifiers, `FID`, and `city` fields are excluded. When rerunning `generate_prs_scores.R` on private data, pass `--anonymize` before sharing generated outputs publicly.

## Requirements

Tested with **R 4.5.2** and Python 3 (with `scipy` for `scripts/separation.py`).

Required R packages:
- `data.table`
- `pROC`
- `PRROC`
- `ggplot2`
- `gridExtra`
- `glmnet`

## Reproduction Workflow

Run the following commands from a working directory containing the private genotype/phenotype inputs alongside this repository:

```bash
# 1. Re-estimate training cohort rare pathway weights (Table 1)
Rscript --vanilla scripts/training.R

# 2. Regenerate anonymized discovery cohort PRS tables (results/*.tsv)
Rscript --vanilla generate_prs_scores.R --data-dir=. --anonymize

# 3. Primary 5-fold x 10-repeat cross-validation and paired bootstrap tests
Rscript --vanilla analyses/primary_cv/run_cv.R
Rscript --vanilla analyses/primary_cv/add_paired_p_values.R

# 4. Fixed training-to-discovery weight transfer and discovery figures
Rscript --vanilla analyses/training_transfer/run_transfer.R
Rscript --vanilla scripts/discovery.R
Rscript --vanilla scripts/curves.R
Rscript --vanilla scripts/plot_S1_S2.R figures

# 5. Sensitivity analyses (single-gene ablations, CADD/pLoF masks, clinical/sex, nested ridge)
sh scripts/supplements.sh

# 6. End-to-end numerical and multiplicity verification
Rscript --vanilla scripts/verify.R
```
