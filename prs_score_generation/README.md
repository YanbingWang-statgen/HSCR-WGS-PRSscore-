# PRS Score Generation

This folder contains the cleaned score-generation script and its generated PRS
score outputs. The script reads the WGS replication inputs from the project root
and writes TSV outputs to `results/`.

Run from the project root:

```bash
Rscript newPRSresults.2025Aug/prs_score_generation/generate_prs_scores.R
```

## Sample Sets

- `all`: all 1,033 replication samples: controls, Short, and Long.
- `long_only`: controls plus Long samples only; samples with `Pheno == "Short"` are excluded.

## Sample Identifiers

The TSV files currently included in `results/` use generated random 9-digit
numbers in the `Sample_ID` column. Original sample IDs, `FID`, and `city` values
are not included in these shared output files.

The script itself reads the private phenotype/genotype inputs and uses original
sample IDs internally for merging. If you rerun the script on private raw data,
check or anonymize the generated outputs before sharing them publicly.

## Output Files

All output files are in `results/`.

- `all.common_prs_scores.tsv`: common PRS for all samples.
- `all.rare_variant_prs_scores.tsv`: rare pathway PRS and summed rare PRS for all samples.
- `all.prs_scores.tsv`: common, rare, and combined PRS columns for all samples.
- `long_only.common_prs_scores.tsv`: common PRS for controls plus Long samples.
- `long_only.rare_variant_prs_scores.tsv`: rare pathway PRS and summed rare PRS for controls plus Long samples.
- `long_only.prs_scores.tsv`: common, rare, and combined PRS columns for controls plus Long samples.
- `prs_score_parameters.tsv`: beta values, matched common variants, rare pathway variant columns, sample counts, mean burdens, and missing genotype counts.
- `prs_score_summary.tsv`: per-phenotype summary statistics for generated score columns.
- `prs_score_manifest.tsv`: file manifest with row counts and descriptions.

## Score Definitions

Common PRS uses the 11 SNP meta-analysis file `full.meta.11snps.txt`, including
the added `4:96509169_C` genotype file. It preserves the original script's
formula:

```r
common_PRS.SLC = ((G - 2 * allele_frequency) %*% beta) / 2
```

Missing common genotypes are imputed as allele frequency before centering, to
match the original scripts.

Rare pathway PRS values are burden scores centered within each analysis sample
set:

```r
pathway_prs = ((pathway_allele_count - mean_pathway_allele_count) * beta) / 2
```

The rare pathway beta values are:

- `EDNRB_prs.SLC`: 0.7112
- `RET_prs.SLC`: 0.6689
- `transcription_factor_prs.SLC`: 2.2581
- `NRG1_prs.SLC`: 0.4316

Summed rare scores:

- `rarePRS.SLC = RET_prs.SLC + EDNRB_prs.SLC`
- `rarePRS.SLC3 = RET_prs.SLC + EDNRB_prs.SLC + transcription_factor_prs.SLC`
- `rarePRS.SLC4 = RET_prs.SLC + EDNRB_prs.SLC + transcription_factor_prs.SLC + NRG1_prs.SLC`

Combined PRS columns in `*.prs_scores.tsv` include common plus each rare-score
definition. `combinePRS_original_script` matches the combined score used by the
corresponding original script: `rarePRS.SLC3 + common_PRS.SLC` for `all`, and
`rarePRS.SLC + common_PRS.SLC` for `long_only`.
