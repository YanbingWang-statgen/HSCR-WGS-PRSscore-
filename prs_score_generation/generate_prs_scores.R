#!/usr/bin/env Rscript

# Generate common and rare variant PRS scores for the WGS replication data.
# This script preserves the score definitions used in prs_rep_2024Jan15.R and
# prs_rep_2024Jan15.long.R, while using relative paths and explicit outputs.

suppressPackageStartupMessages({
  library(data.table)
})

get_script_dir <- function() {
  file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(file_arg) > 0) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg[1]))))
  }
  normalizePath(getwd())
}

find_project_dir <- function(start_dir) {
  required_files <- c("pheno1033_prs.saige.tca.ped", "comvar.SLC.raw", "full.meta.11snps.txt")
  current_dir <- normalizePath(start_dir, mustWork = TRUE)

  for (i in seq_len(8)) {
    if (all(file.exists(file.path(current_dir, required_files)))) {
      return(current_dir)
    }

    parent_dir <- dirname(current_dir)
    if (identical(parent_dir, current_dir)) {
      break
    }
    current_dir <- parent_dir
  }

  stop("Could not locate project root containing: ",
       paste(required_files, collapse = ", "), call. = FALSE)
}

script_dir <- get_script_dir()
project_dir <- find_project_dir(script_dir)
out_dir <- file.path(script_dir, "results")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

raw_metadata_cols <- c("FID", "IID", "PAT", "MAT", "SEX", "PHENOTYPE")
sample_cols <- c("Sample_ID", "FID", "Pheno", "SL", "S", "L", "PC1", "PC2")

read_project_file <- function(rel_path, ...) {
  path <- file.path(project_dir, rel_path)
  if (!file.exists(path)) {
    stop("Missing input file: ", rel_path, call. = FALSE)
  }
  fread(path, ...)
}

get_variant_cols <- function(dt) {
  setdiff(names(dt), raw_metadata_cols)
}

write_tsv <- function(dt, filename) {
  path <- file.path(out_dir, filename)
  fwrite(dt, path, sep = "\t", quote = FALSE, na = "NA")
  path
}

make_common_prs <- function() {
  common_10 <- read_project_file("comvar.SLC.raw")
  common_new <- read_project_file("common.var.new/4_96509169/rs6532569.raw")
  meta <- read_project_file("full.meta.11snps.txt")

  common_10 <- common_10[, c("FID", "IID", get_variant_cols(common_10)), with = FALSE]
  common_new <- common_new[, c("FID", "IID", get_variant_cols(common_new)), with = FALSE]
  common <- merge(common_10, common_new, by = c("FID", "IID"), all = FALSE, sort = FALSE)

  variant_cols <- setdiff(names(common), c("FID", "IID"))
  marker <- vapply(strsplit(variant_cols, "_", fixed = TRUE), `[`, character(1), 1)
  effect_allele <- vapply(strsplit(variant_cols, "_", fixed = TRUE), `[`, character(1), 2)
  meta_matched <- meta[match(marker, meta$MarkerName)]

  if (anyNA(meta_matched$MarkerName)) {
    missing_markers <- marker[is.na(meta_matched$MarkerName)]
    stop("Common variant beta missing for: ", paste(missing_markers, collapse = ", "),
         call. = FALSE)
  }

  gene <- as.matrix(common[, variant_cols, with = FALSE])
  maf <- colSums(gene, na.rm = TRUE) / (nrow(gene) * 2)
  missing_n <- colSums(is.na(gene))

  # Reproduce the original scripts: missing common genotypes are replaced by
  # allele frequency, then genotypes are centered by 2 * allele frequency.
  for (i in seq_len(ncol(gene))) {
    gene[is.na(gene[, i]), i] <- maf[i]
  }

  centered_gene <- sweep(gene, 2, maf * 2, FUN = "-")
  beta <- as.numeric(meta_matched$Effect)
  common_prs <- as.numeric((centered_gene %*% beta) / 2)

  score_dt <- data.table(
    IID = common$IID,
    common_PRS.SLC = common_prs
  )

  parameter_dt <- data.table(
    score_type = "common",
    analysis_subset = "all_samples_for_common_prs",
    pathway = NA_character_,
    score_column = "common_PRS.SLC",
    genotype_column = variant_cols,
    marker = meta_matched$MarkerName,
    effect_allele_from_raw = effect_allele,
    beta = beta,
    allele1 = meta_matched$Allele1,
    allele2 = meta_matched$Allele2,
    allele_frequency = as.numeric(maf),
    mean_burden = NA_real_,
    n_samples = nrow(common),
    n_variants = length(variant_cols),
    missing_genotype_n = as.integer(missing_n)
  )

  list(scores = score_dt, parameters = parameter_dt)
}

read_raw_genotypes <- function(rel_path, drop_variants = character(),
                               deletion_samples = character()) {
  dt <- read_project_file(rel_path)

  drop_present <- intersect(drop_variants, names(dt))
  if (length(drop_present) > 0) {
    dt[, (drop_present) := NULL]
  }

  if (length(deletion_samples) > 0) {
    dt[, deletion := as.integer(IID %in% deletion_samples)]
  }

  if (anyDuplicated(dt$IID)) {
    stop("Duplicated IID values in ", rel_path, call. = FALSE)
  }

  dt[, c("IID", get_variant_cols(dt)), with = FALSE]
}

merge_pathway_genotypes <- function(file_specs) {
  genotype_tables <- lapply(file_specs, function(spec) {
    do.call(read_raw_genotypes, spec)
  })

  genotype_cols <- unlist(lapply(genotype_tables, function(dt) setdiff(names(dt), "IID")))
  if (anyDuplicated(genotype_cols)) {
    duplicated_cols <- unique(genotype_cols[duplicated(genotype_cols)])
    stop("Duplicated genotype columns across pathway files: ",
         paste(duplicated_cols, collapse = ", "), call. = FALSE)
  }

  Reduce(function(x, y) merge(x, y, by = "IID", all = FALSE, sort = FALSE),
         genotype_tables)
}

make_pathway_prs <- function(analysis_dt, analysis_subset, pathway_name, spec) {
  genotypes <- merge_pathway_genotypes(spec$files)
  match_idx <- match(analysis_dt$Sample_ID, genotypes$IID)
  if (anyNA(match_idx)) {
    missing_ids <- analysis_dt$Sample_ID[is.na(match_idx)]
    stop("Missing ", pathway_name, " genotypes for sample(s): ",
         paste(head(missing_ids, 10), collapse = ", "), call. = FALSE)
  }

  genotypes <- genotypes[match_idx]
  genotype_cols <- setdiff(names(genotypes), "IID")
  gene <- as.matrix(genotypes[, genotype_cols, with = FALSE])
  burden <- rowSums(gene, na.rm = TRUE)
  mean_burden <- sum(burden) / length(burden)
  score <- as.numeric(((burden - mean_burden) * spec$beta) / 2)

  score_dt <- data.table(Sample_ID = analysis_dt$Sample_ID)
  score_dt[, (spec$score_col) := score]

  parameter_dt <- data.table(
    score_type = "rare",
    analysis_subset = analysis_subset,
    pathway = pathway_name,
    score_column = spec$score_col,
    genotype_column = genotype_cols,
    marker = genotype_cols,
    effect_allele_from_raw = NA_character_,
    beta = spec$beta,
    allele1 = NA_character_,
    allele2 = NA_character_,
    allele_frequency = NA_real_,
    mean_burden = mean_burden,
    n_samples = nrow(analysis_dt),
    n_variants = length(genotype_cols),
    missing_genotype_n = as.integer(colSums(is.na(gene)))
  )

  list(scores = score_dt, parameters = parameter_dt)
}

nrg1_drop_variants <- c(
  "8:31497973_T", "8:31498065_C", "8:31498087_T", "8:31498223_G",
  "8:32406254_T", "8:32453481_A", "8:32463162_A", "8:32474392_C",
  "8:32505316_T", "8:32505451_C", "8:32505513_A", "8:32599543_T"
)

pathway_specs <- list(
  EDNRB = list(
    score_col = "EDNRB_prs.SLC",
    beta = 0.7112,
    files = list(
      list(rel_path = "EDN3.SLC.raw"),
      list(rel_path = "EDNRB.SLC.raw", deletion_samples = c("HK136C", "C745C", "C531C"))
    )
  ),
  RET = list(
    score_col = "RET_prs.SLC",
    beta = 0.6689,
    files = list(
      list(rel_path = "GDNF.SLC.raw"),
      list(rel_path = "GFRA1.SLC.raw"),
      list(rel_path = "RET.SLC.raw"),
      list(rel_path = "NRTN.SLC.raw")
    )
  ),
  transcription_factor = list(
    score_col = "transcription_factor_prs.SLC",
    beta = 2.2581,
    files = list(
      list(rel_path = "ZEB2.SLC.raw"),
      list(rel_path = "SOX10.SLC.raw")
    )
  ),
  NRG1 = list(
    score_col = "NRG1_prs.SLC",
    beta = 0.4316,
    files = list(
      list(rel_path = "NRG1.SLC.raw", drop_variants = nrg1_drop_variants),
      list(rel_path = "NRG3.SLC.raw"),
      list(rel_path = "ERBB2.SLC.raw"),
      list(rel_path = "ERBB3.SLC.raw"),
      list(rel_path = "ERBB4.SLC.raw")
    )
  )
)

build_analysis_scores <- function(analysis_dt, analysis_subset) {
  pathway_results <- lapply(names(pathway_specs), function(pathway_name) {
    make_pathway_prs(analysis_dt, analysis_subset, pathway_name, pathway_specs[[pathway_name]])
  })
  names(pathway_results) <- names(pathway_specs)

  rare_scores <- Reduce(
    function(x, y) merge(x, y, by = "Sample_ID", all = FALSE, sort = FALSE),
    lapply(pathway_results, `[[`, "scores")
  )

  rare_scores[, rarePRS.SLC := RET_prs.SLC + EDNRB_prs.SLC]
  rare_scores[, rarePRS.SLC3 := RET_prs.SLC + EDNRB_prs.SLC + transcription_factor_prs.SLC]
  rare_scores[, rarePRS.SLC4 := RET_prs.SLC + EDNRB_prs.SLC + transcription_factor_prs.SLC + NRG1_prs.SLC]

  base_cols <- intersect(sample_cols, names(analysis_dt))
  common_out <- copy(analysis_dt[, c(base_cols, "common_PRS.SLC"), with = FALSE])
  common_out[, analysis_subset := analysis_subset]
  setcolorder(common_out, c("analysis_subset", base_cols, "common_PRS.SLC"))

  rare_out <- merge(
    analysis_dt[, base_cols, with = FALSE],
    rare_scores,
    by = "Sample_ID",
    all = FALSE,
    sort = FALSE
  )
  rare_out[, analysis_subset := analysis_subset]
  setcolorder(rare_out, c("analysis_subset", base_cols, setdiff(names(rare_out), c("analysis_subset", base_cols))))

  combined_out <- merge(
    common_out,
    rare_scores,
    by = "Sample_ID",
    all = FALSE,
    sort = FALSE
  )
  combined_out[, common_plus_RET_prs := common_PRS.SLC + RET_prs.SLC]
  combined_out[, common_plus_RET_EDNRB_prs := common_PRS.SLC + rarePRS.SLC]
  combined_out[, common_plus_RET_EDNRB_TF_prs := common_PRS.SLC + rarePRS.SLC3]
  combined_out[, common_plus_RET_EDNRB_TF_NRG1_prs := common_PRS.SLC + rarePRS.SLC4]
  if (identical(analysis_subset, "long_only")) {
    combined_out[, combinePRS_original_script := common_plus_RET_EDNRB_prs]
  } else {
    combined_out[, combinePRS_original_script := common_plus_RET_EDNRB_TF_prs]
  }
  setcolorder(
    combined_out,
    c("analysis_subset", base_cols, setdiff(names(combined_out), c("analysis_subset", base_cols)))
  )

  parameter_dt <- rbindlist(lapply(pathway_results, `[[`, "parameters"), use.names = TRUE)

  list(common = common_out, rare = rare_out, combined = combined_out, parameters = parameter_dt)
}

summarize_scores <- function(dt, score_cols) {
  rbindlist(lapply(score_cols, function(score_col) {
    dt[, .(
      n = sum(!is.na(get(score_col))),
      mean = mean(get(score_col), na.rm = TRUE),
      sd = sd(get(score_col), na.rm = TRUE),
      min = min(get(score_col), na.rm = TRUE),
      max = max(get(score_col), na.rm = TRUE)
    ), by = .(analysis_subset, Pheno)][, score := score_col]
  }), use.names = TRUE)
}

common_result <- make_common_prs()
pheno <- read_project_file("pheno1033_prs.saige.tca.ped")
pheno_common <- merge(
  pheno,
  common_result$scores,
  by.x = "Sample_ID",
  by.y = "IID",
  all = FALSE,
  sort = FALSE
)

all_scores <- build_analysis_scores(pheno_common, "all")
long_scores <- build_analysis_scores(pheno_common[Pheno != "Short"], "long_only")

output_paths <- c(
  write_tsv(all_scores$common, "all.common_prs_scores.tsv"),
  write_tsv(all_scores$rare, "all.rare_variant_prs_scores.tsv"),
  write_tsv(all_scores$combined, "all.prs_scores.tsv"),
  write_tsv(long_scores$common, "long_only.common_prs_scores.tsv"),
  write_tsv(long_scores$rare, "long_only.rare_variant_prs_scores.tsv"),
  write_tsv(long_scores$combined, "long_only.prs_scores.tsv")
)

parameter_dt <- rbindlist(
  list(common_result$parameters, all_scores$parameters, long_scores$parameters),
  use.names = TRUE,
  fill = TRUE
)
output_paths <- c(output_paths, write_tsv(parameter_dt, "prs_score_parameters.tsv"))

all_combined <- rbindlist(list(all_scores$combined, long_scores$combined), fill = TRUE)
score_cols <- c(
  "common_PRS.SLC", "EDNRB_prs.SLC", "RET_prs.SLC", "transcription_factor_prs.SLC", "NRG1_prs.SLC",
  "rarePRS.SLC", "rarePRS.SLC3", "rarePRS.SLC4",
  "common_plus_RET_prs", "common_plus_RET_EDNRB_prs",
  "common_plus_RET_EDNRB_TF_prs", "common_plus_RET_EDNRB_TF_NRG1_prs",
  "combinePRS_original_script"
)
summary_dt <- summarize_scores(all_combined, score_cols)
setcolorder(summary_dt, c("analysis_subset", "Pheno", "score", "n", "mean", "sd", "min", "max"))
output_paths <- c(output_paths, write_tsv(summary_dt, "prs_score_summary.tsv"))

manifest_dt <- data.table(
  file = basename(output_paths),
  path = normalizePath(output_paths, mustWork = FALSE),
  n_rows = vapply(output_paths, function(path) nrow(fread(path, select = 1)), integer(1)),
  description = c(
    "Common PRS scores for all replication samples.",
    "Rare pathway and summed rare PRS scores for all replication samples.",
    "Common, rare, and combined PRS scores for all replication samples.",
    "Common PRS scores for controls and Long samples only.",
    "Rare pathway and summed rare PRS scores for controls and Long samples only.",
    "Common, rare, and combined PRS scores for controls and Long samples only.",
    "Common-variant and rare-pathway score parameters used to compute PRS values.",
    "Per-phenotype summary statistics for generated PRS columns."
  )
)
manifest_path <- write_tsv(manifest_dt, "prs_score_manifest.tsv")

cat("Generated PRS score files in:\n")
cat(normalizePath(out_dir), "\n\n")
print(manifest_dt[, .(file, n_rows, description)])
