#!/usr/bin/env Rscript

# Generate common-variant and rare-variant pathway PRS scores for the HSCR WGS
# discovery cohort using the published 11-SNP combined weights from Zhong et al.
# (eBioMedicine 2025;115:105680, Supplementary Table 8) and the re-estimated
# rare-variant pathway weights from the independent training cohort.
#
# Usage:
#   Rscript generate_prs_scores.R [--data-dir=PATH] [--out-dir=PATH]
#     [--weights-file=PATH] [--training-weights-file=PATH]
#     [--ednrB-deletion-file=PATH] [--anonymize] [--seed=20261214]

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

parse_cli_args <- function(args) {
  opts <- list(
    data_dir = NULL,
    out_dir = NULL,
    weights_file = NULL,
    training_weights_file = NULL,
    ednrb_deletion_file = NULL,
    anonymize = FALSE,
    seed = 20261214L
  )
  for (arg in args) {
    if (identical(arg, "--anonymize")) {
      opts$anonymize <- TRUE
    } else if (startsWith(arg, "--data-dir=")) {
      opts$data_dir <- sub("^--data-dir=", "", arg)
    } else if (startsWith(arg, "--out-dir=")) {
      opts$out_dir <- sub("^--out-dir=", "", arg)
    } else if (startsWith(arg, "--weights-file=")) {
      opts$weights_file <- sub("^--weights-file=", "", arg)
    } else if (startsWith(arg, "--training-weights-file=")) {
      opts$training_weights_file <- sub("^--training-weights-file=", "", arg)
    } else if (startsWith(arg, "--ednrB-deletion-file=")) {
      opts$ednrb_deletion_file <- sub("^--ednrB-deletion-file=", "", arg)
    } else if (startsWith(arg, "--seed=")) {
      opts$seed <- as.integer(sub("^--seed=", "", arg))
    } else {
      stop("Unknown argument: ", arg, call. = FALSE)
    }
  }
  opts
}

find_project_dir <- function(start_dir) {
  required_files <- c("pheno1033_prs.saige.tca.ped", "comvar.SLC.raw")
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

  stop(
    "Could not locate data directory containing: ",
    paste(required_files, collapse = ", "),
    ". Pass --data-dir=PATH explicitly.",
    call. = FALSE
  )
}

script_dir <- get_script_dir()
opts <- parse_cli_args(commandArgs(trailingOnly = TRUE))

project_dir <- if (!is.null(opts$data_dir)) {
  normalizePath(opts$data_dir, mustWork = TRUE)
} else {
  find_project_dir(script_dir)
}

weights_file <- if (!is.null(opts$weights_file)) {
  opts$weights_file
} else {
  file.path(script_dir, "weights", "S8_combined_weights.tsv")
}

training_weights_file <- if (!is.null(opts$training_weights_file)) {
  opts$training_weights_file
} else {
  file.path(script_dir, "weights", "Table1_training_results.tsv")
}

out_dir <- if (!is.null(opts$out_dir)) {
  opts$out_dir
} else {
  file.path(script_dir, "results")
}
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

raw_metadata_cols <- c("FID", "IID", "PAT", "MAT", "SEX", "PHENOTYPE")
sample_cols_full <- c("Sample_ID", "FID", "Pheno", "SL", "S", "L", "PC1", "PC2")
sample_cols_anon <- c("Sample_ID", "Pheno", "SL", "S", "L", "PC1", "PC2")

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

load_trained_rare_weights <- function(path) {
  if (file.exists(path)) {
    tbl <- fread(path)
    stopifnot(all(c("pathway", "beta") %in% names(tbl)))
    w <- setNames(as.numeric(tbl$beta), tbl$pathway)
    stopifnot(all(c("RET", "EDNRB", "TF", "NRG1") %in% names(w)))
    return(w[c("RET", "EDNRB", "TF", "NRG1")])
  }
  c(
    RET = 0.669123843729635,
    EDNRB = 0.701024248864961,
    TF = 2.25674828160186,
    NRG1 = 0.439009962058479
  )
}

resolve_ednrb_deletion_samples <- function(project_dir, deletion_file) {
  if (!is.null(deletion_file)) {
    if (!file.exists(deletion_file)) {
      stop("EDNRB deletion sample file not found: ", deletion_file, call. = FALSE)
    }
    ids <- trimws(readLines(deletion_file, warn = FALSE))
    return(ids[nzchar(ids)])
  }
  default_txt <- file.path(project_dir, "ednrB_deletion_samples.txt")
  if (file.exists(default_txt)) {
    ids <- trimws(readLines(default_txt, warn = FALSE))
    return(ids[nzchar(ids)])
  }
  burdens_path <- file.path(project_dir, "analyses/gene_ablation", "gene_burdens.tsv")
  if (file.exists(burdens_path)) {
    gb <- fread(burdens_path, select = c("Sample_ID", "EDNRB_deletion"))
    return(as.character(gb[EDNRB_deletion > 0, Sample_ID]))
  }
  warning(
    "No EDNRB structural deletion sample list provided (--ednrB-deletion-file or analyses/gene_ablation/gene_burdens.tsv). ",
    "EDNRB deletion indicator will be set to 0 for all samples.",
    call. = FALSE
  )
  character()
}

make_common_prs <- function(pheno_ids) {
  common_10 <- read_project_file("comvar.SLC.raw")
  common_new <- read_project_file("common.var.new/4_96509169/rs6532569.raw")
  if (!file.exists(weights_file)) {
    stop("Missing S8 weights file: ", weights_file, call. = FALSE)
  }
  s8 <- fread(weights_file)

  common_10 <- common_10[, c("IID", get_variant_cols(common_10)), with = FALSE]
  common_new <- common_new[, c("IID", get_variant_cols(common_new)), with = FALSE]
  common <- merge(common_10, common_new, by = "IID", all = FALSE, sort = FALSE)
  match_idx <- match(pheno_ids, common$IID)
  if (anyNA(match_idx)) {
    stop("Missing common-variant genotypes for phenotype sample(s).", call. = FALSE)
  }
  common <- common[match_idx]

  variant_cols <- setdiff(names(common), "IID")
  marker <- sub("_.*$", "", variant_cols)
  counted_allele <- sub("^.*_", "", variant_cols)
  s8_matched <- s8[match(marker, s8$MarkerName)]

  if (anyNA(s8_matched$MarkerName)) {
    missing_markers <- marker[is.na(s8_matched$MarkerName)]
    stop("S8 weight missing for marker(s): ", paste(missing_markers, collapse = ", "),
         call. = FALSE)
  }
  if (!all(counted_allele == s8_matched$effect_allele | counted_allele == s8_matched$other_allele)) {
    stop("Counted PLINK allele does not match effect_allele or other_allele in S8 weights.", call. = FALSE)
  }

  # Align published effect-allele beta to the allele counted in the PLINK .raw file
  aligned_beta <- ifelse(
    counted_allele == s8_matched$effect_allele,
    as.numeric(s8_matched$beta),
    -as.numeric(s8_matched$beta)
  )

  gene <- as.matrix(common[, variant_cols, with = FALSE])
  maf <- colSums(gene, na.rm = TRUE) / (nrow(gene) * 2)
  missing_n <- colSums(is.na(gene))

  for (i in seq_len(ncol(gene))) {
    gene[is.na(gene[, i]), i] <- maf[i]
  }

  centered_gene <- sweep(gene, 2, maf * 2, FUN = "-")
  common_prs <- as.numeric((centered_gene %*% aligned_beta) / 2)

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
    marker = s8_matched$MarkerName,
    rsid = s8_matched$rsid,
    effect_allele_from_raw = counted_allele,
    published_effect_allele = s8_matched$effect_allele,
    published_other_allele = s8_matched$other_allele,
    published_beta = as.numeric(s8_matched$beta),
    aligned_beta = aligned_beta,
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
    dt[, deletion := as.integer(as.character(IID) %in% deletion_samples)]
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
    stop("Missing ", pathway_name, " genotypes for one or more samples.", call. = FALSE)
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
    rsid = NA_character_,
    effect_allele_from_raw = NA_character_,
    published_effect_allele = NA_character_,
    published_other_allele = NA_character_,
    published_beta = spec$beta,
    aligned_beta = spec$beta,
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

rare_w <- load_trained_rare_weights(training_weights_file)
ednrb_del_ids <- resolve_ednrb_deletion_samples(project_dir, opts$ednrb_deletion_file)

pathway_specs <- list(
  EDNRB = list(
    score_col = "EDNRB_prs.SLC",
    beta = unname(rare_w["EDNRB"]),
    files = list(
      list(rel_path = "EDN3.SLC.raw"),
      list(rel_path = "EDNRB.SLC.raw", deletion_samples = ednrb_del_ids)
    )
  ),
  RET = list(
    score_col = "RET_prs.SLC",
    beta = unname(rare_w["RET"]),
    files = list(
      list(rel_path = "GDNF.SLC.raw"),
      list(rel_path = "GFRA1.SLC.raw"),
      list(rel_path = "RET.SLC.raw"),
      list(rel_path = "NRTN.SLC.raw")
    )
  ),
  transcription_factor = list(
    score_col = "transcription_factor_prs.SLC",
    beta = unname(rare_w["TF"]),
    files = list(
      list(rel_path = "ZEB2.SLC.raw"),
      list(rel_path = "SOX10.SLC.raw")
    )
  ),
  NRG1 = list(
    score_col = "NRG1_prs.SLC",
    beta = unname(rare_w["NRG1"]),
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

  base_cols <- intersect(sample_cols_full, names(analysis_dt))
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

anonymize_table <- function(dt, id_map) {
  out <- copy(dt)
  out[, Sample_ID := id_map[as.character(Sample_ID)]]
  drop_cols <- intersect(c("FID", "city"), names(out))
  if (length(drop_cols) > 0) {
    out[, (drop_cols) := NULL]
  }
  out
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

pheno <- read_project_file("pheno1033_prs.saige.tca.ped")
common_result <- make_common_prs(pheno$Sample_ID)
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

if (isTRUE(opts$anonymize)) {
  set.seed(opts$seed)
  uniq_ids <- unique(as.character(pheno_common$Sample_ID))
  rand_ids <- sprintf("%09d", sample.int(899999999L, length(uniq_ids), replace = FALSE) + 100000000L)
  id_map <- setNames(rand_ids, uniq_ids)

  all_scores$common <- anonymize_table(all_scores$common, id_map)
  all_scores$rare <- anonymize_table(all_scores$rare, id_map)
  all_scores$combined <- anonymize_table(all_scores$combined, id_map)
  long_scores$common <- anonymize_table(long_scores$common, id_map)
  long_scores$rare <- anonymize_table(long_scores$rare, id_map)
  long_scores$combined <- anonymize_table(long_scores$combined, id_map)
}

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
  path = file.path("results", basename(output_paths)),
  n_rows = vapply(output_paths, function(path) nrow(fread(path, select = 1)), integer(1)),
  description = c(
    "Common PRS scores (11-SNP S8 weights) for all discovery cohort samples.",
    "Rare pathway and summed rare PRS scores for all discovery cohort samples.",
    "Common, rare, and combined PRS scores for all discovery cohort samples.",
    "Common PRS scores (11-SNP S8 weights) for controls and L-HSCR/TCA samples only.",
    "Rare pathway and summed rare PRS scores for controls and L-HSCR/TCA samples only.",
    "Common, rare, and combined PRS scores for controls and L-HSCR/TCA samples only.",
    "Common-variant S8 weights and rare-pathway parameters used to compute PRS values.",
    "Per-phenotype summary statistics for generated PRS columns."
  )
)
write_tsv(manifest_dt, "prs_score_manifest.tsv")

cat("Generated PRS score files in:", out_dir, "\n")
cat("Anonymized output:", isTRUE(opts$anonymize), "\n\n")
print(manifest_dt[, .(file, n_rows, description)])
