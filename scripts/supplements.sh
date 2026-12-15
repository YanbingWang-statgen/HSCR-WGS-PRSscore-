#!/bin/sh
# Run within repository root after the 1000-replicate primary analysis finishes.
set -u
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
while [ ! -s analyses/primary_cv/paired_model_differences.tsv ]; do sleep 5; done
run_job(){
  label="$1"
  shift
  Rscript --vanilla "$@" > "logs/$label.log" 2>&1
  rc=$?
  echo "$rc" > "logs/$label.exit"
  return "$rc"
}
run_job sex analyses/clinical_sensitivity/sex_adjusted_global/run_sex_global_cv.R 4999 4 full &
sexpid=$!
(run_job mask analyses/variant_masks/run_mask_cv.R 1000 2 full && run_job cadd25 analyses/variant_masks/cadd25_extension/run_cadd25_cv.R 1000 2) &
maskpid=$!
(run_job genes analyses/gene_ablation/run_gene_cv.R 1000 2 full && run_job clinical analyses/clinical_sensitivity/run_clinical_cv.R 1000 2 full) &
genespid=$!
run_job ridge analyses/primary_cv/ridge_four_pathways/run_ridge_cv.R 1000 4 &
ridgepid=$!
status=0
for job in "$sexpid" "$maskpid" "$genespid" "$ridgepid"; do
  wait "$job" || status=1
done
exit "$status"
