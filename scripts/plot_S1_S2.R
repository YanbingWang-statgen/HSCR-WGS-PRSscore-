#!/usr/bin/env Rscript

# Generate revised Supplementary Figures S1 and S2 from the audited R1 S8
# cross-validation state (analyses/primary_cv/analysis_state.rds) and discovery
# cohort genotype/phenotype inputs.
#
# Run from the repository root (where private inputs and analysis_state.rds reside):
#   Rscript scripts/plot_S1_S2.R [output_dir]

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(gridExtra)
  library(grid)
  library(pROC)
  library(PRROC)
})

args <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args) >= 1L && nzchar(args[1])) args[1] else "figures"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

source("scripts/scoring.R")
st <- readRDS("analyses/primary_cv/analysis_state.rds")
folds <- st$folds
weights <- st$weights
beta <- st$beta

# Load discovery cohort (n = 1,033) in the same sample order as run_cv.R
ph <- fread("pheno1033_prs.saige.tca.ped")
setorder(ph, Sample_ID)
ar <- fread("all1033wgs.prs.csv")
ar <- ar[match(ph$Sample_ID, Sample_ID)]
y <- as.integer(ph$SL - 1)
strata <- ifelse(ph$Pheno == "0", "Control", as.character(ph$Pheno))
group_lbl <- factor(
  ifelse(strata == "Control", "Control", ifelse(strata == "Long", "L-HSCR/TCA", "S-HSCR")),
  levels = c("Control", "L-HSCR/TCA", "S-HSCR")
)

vc <- function(d) setdiff(names(d), c("FID", "IID", "PAT", "MAT", "SEX", "PHENOTYPE"))
a <- fread("comvar.SLC.raw")
b <- fread("common.var.new/4_96509169/rs6532569.raw")
a <- merge(a[, c("IID", vc(a)), with = FALSE], b[, c("IID", vc(b)), with = FALSE], by = "IID")
a <- a[match(ph$Sample_ID, IID)]
v <- vc(a)
g <- as.matrix(a[, ..v])

cols <- c(RET = "RET_prs.SLC", EDNRB = "EDNRB_prs.SLC", TF = "other_prs.SLC", NRG1 = "NRG1_prs.SLC")
burden <- sapply(names(cols), function(path) {
  s <- ar[[cols[path]]]
  round((s - min(s)) * 2 / historical_scales[path])
})

# ==============================================================================
# 1. REVISED FIGURE S1: Histograms of S8 Common PRS & 4-Pathway Rare PRS
# ==============================================================================
pg_all <- colMeans(g, na.rm = TRUE) / 2
gg_all <- g
for (j in seq_len(ncol(gg_all))) gg_all[is.na(gg_all[, j]), j] <- pg_all[j]
common_all <- drop(sweep(gg_all, 2, 2 * pg_all, "-") %*% beta / 2)

rare_mat_all <- sweep(sweep(burden, 2, colMeans(burden), "-"), 2, weights / 2, "*")
rare_all <- rowSums(rare_mat_all)

df_s1 <- data.frame(group = group_lbl, common = common_all, rare = rare_all)
means_common <- aggregate(common ~ group, df_s1, mean)
means_rare <- aggregate(rare ~ group, df_s1, mean)

pal <- c("Control" = "#F8766D", "L-HSCR/TCA" = "#00BA38", "S-HSCR" = "#619CFF")

base_theme <- theme_minimal(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "#EBEBEB", linewidth = 0.4),
    legend.position = "top",
    legend.title = element_blank(),
    legend.text = element_text(size = 11),
    plot.title = element_text(face = "bold", size = 13, hjust = 0),
    axis.title = element_text(size = 11),
    axis.text = element_text(size = 10),
    plot.margin = margin(10, 14, 10, 14)
  )

p_s1a <- ggplot(df_s1, aes(x = common, color = group, fill = group)) +
  geom_histogram(bins = 35, position = "identity", alpha = 0.22, linewidth = 0.6) +
  geom_vline(
    data = means_common,
    aes(xintercept = common, color = group),
    linetype = "dashed",
    linewidth = 0.8,
    show.legend = FALSE
  ) +
  scale_color_manual(values = pal) +
  scale_fill_manual(values = pal) +
  labs(title = "A. Common variant PRS (11-SNP S8 weights)", x = "Common PRS", y = "Count") +
  base_theme

p_s1b <- ggplot(df_s1, aes(x = rare, color = group, fill = group)) +
  geom_histogram(bins = 35, position = "identity", alpha = 0.22, linewidth = 0.6) +
  geom_vline(
    data = means_rare,
    aes(xintercept = rare, color = group),
    linetype = "dashed",
    linewidth = 0.8,
    show.legend = FALSE
  ) +
  scale_color_manual(values = pal) +
  scale_fill_manual(values = pal) +
  labs(title = "B. Rare variant PRS (4-pathway weighted sum)", x = "Rare PRS", y = "Count") +
  base_theme

s1_path <- file.path(out_dir, "FigureS1_revised.png")
png(s1_path, width = 2700, height = 2250, res = 300, bg = "white")
grid.arrange(p_s1a, p_s1b, ncol = 1)
dev.off()
cat("Saved:", s1_path, "\n")

# ==============================================================================
# 2. REVISED FIGURE S2: 5-fold x 10-repeat CV ROC & PRC for Fixed-Ratio Models
# ==============================================================================
N <- length(y)
rep_n <- ncol(folds)
K <- max(folds)
long_idx <- which(strata != "Short")

combos <- list(
  "Common + RET" = c("RET"),
  "Common + RET + EDNRB" = c("RET", "EDNRB"),
  "Common + RET + EDNRB + TF" = c("RET", "EDNRB", "TF"),
  "Common + RET + EDNRB + TF + NRG1" = c("RET", "EDNRB", "TF", "NRG1")
)
cnames <- names(combos)
pred_arr <- array(NA_real_, c(N, rep_n, length(cnames)), dimnames = list(NULL, NULL, cnames))

for (rr in seq_len(rep_n)) {
  for (ff in seq_len(K)) {
    tr <- which(folds[, rr] != ff)
    te <- which(folds[, rr] == ff)
    pg <- colMeans(g[tr, , drop = FALSE], na.rm = TRUE) / 2
    gg <- g
    for (j in seq_len(ncol(gg))) gg[is.na(gg[, j]), j] <- pg[j]
    common <- drop(sweep(gg, 2, 2 * pg, "-") %*% beta / 2)
    bmeans <- colMeans(burden[tr, , drop = FALSE])
    sc <- sweep(sweep(burden, 2, bmeans, "-"), 2, weights / 2, "*")
    for (cn in cnames) {
      sum_rare <- rowSums(sc[, combos[[cn]], drop = FALSE])
      df_tr <- data.frame(
        y = y[tr], common = common[tr], sum_rare = sum_rare[tr],
        PC1 = ph$PC1[tr], PC2 = ph$PC2[tr]
      )
      df_te <- data.frame(
        common = common[te], sum_rare = sum_rare[te],
        PC1 = ph$PC1[te], PC2 = ph$PC2[te]
      )
      fit <- glm(y ~ common + sum_rare + PC1 + PC2, data = df_tr, family = binomial())
      pred_arr[te, rr, cn] <- predict(fit, newdata = df_te, type = "response")
    }
  }
}

calc_summary <- function(idx) {
  yy <- y[idx]
  out <- data.frame(model = cnames, AUROC = NA_real_, AUPRC = NA_real_, stringsAsFactors = FALSE)
  roc_dfs <- list()
  prc_dfs <- list()
  for (i in seq_along(cnames)) {
    cn <- cnames[i]
    aurocs <- numeric(rep_n)
    auprcs <- numeric(rep_n)
    for (rr in seq_len(rep_n)) {
      sc_r <- pred_arr[idx, rr, cn]
      aurocs[rr] <- as.numeric(pROC::auc(pROC::roc(yy, sc_r, levels = c(0, 1), direction = "<", quiet = TRUE)))
      auprcs[rr] <- PRROC::pr.curve(scores.class0 = sc_r[yy == 1], scores.class1 = sc_r[yy == 0])$auc.integral
    }
    out$AUROC[i] <- mean(aurocs)
    out$AUPRC[i] <- mean(auprcs)

    avg_p <- rowMeans(pred_arr[idx, , cn])
    rc <- pROC::roc(yy, avg_p, levels = c(0, 1), direction = "<", quiet = TRUE)
    roc_dfs[[i]] <- data.frame(fpr = rev(1 - rc$specificities), tpr = rev(rc$sensitivities), model = cn)
    pr <- PRROC::pr.curve(scores.class0 = avg_p[yy == 1], scores.class1 = avg_p[yy == 0], curve = TRUE)
    prc_dfs[[i]] <- data.frame(recall = pr$curve[, 1], precision = pr$curve[, 2], model = cn)
  }
  list(summary = out, roc = do.call(rbind, roc_dfs), prc = do.call(rbind, prc_dfs), prev = mean(yy))
}

res_all <- calc_summary(seq_len(N))
res_long <- calc_summary(long_idx)

cat("\n=== S2 CV SUMMARY: ALL HSCR (n=540 vs 493) ===\n")
print(res_all$summary)
cat("\n=== S2 CV SUMMARY: L-HSCR/TCA (n=97 vs 493) ===\n")
print(res_long$summary)

pal_s2 <- c(
  "Common + RET" = "#2B5C8F",
  "Common + RET + EDNRB" = "#E69F00",
  "Common + RET + EDNRB + TF" = "#009E73",
  "Common + RET + EDNRB + TF + NRG1" = "#D55E00"
)

make_roc_plot <- function(res, title_txt) {
  lbls <- setNames(sprintf("%s (AUROC = %.3f)", res$summary$model, res$summary$AUROC), res$summary$model)
  ggplot(res$roc, aes(x = fpr, y = tpr, color = model)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dotted", color = "grey55", linewidth = 0.5) +
    geom_line(linewidth = 0.85, alpha = 0.9) +
    scale_color_manual(values = pal_s2, labels = lbls) +
    coord_equal(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
    labs(title = title_txt, x = "False Positive Rate", y = "True Positive Rate") +
    theme_bw(base_size = 11) +
    theme(
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold", size = 11.5, hjust = 0.5),
      legend.position = c(0.98, 0.04),
      legend.justification = c(1, 0),
      legend.title = element_blank(),
      legend.background = element_rect(fill = alpha("white", 0.85), color = NA),
      legend.text = element_text(size = 8.2),
      legend.key.height = unit(0.42, "cm")
    )
}

make_prc_plot <- function(res, title_txt, leg_pos = c(0.98, 0.96), leg_just = c(1, 1)) {
  lbls <- setNames(sprintf("%s (AUPRC = %.3f)", res$summary$model, res$summary$AUPRC), res$summary$model)
  ggplot(res$prc, aes(x = recall, y = precision, color = model)) +
    geom_hline(yintercept = res$prev, linetype = "dotted", color = "grey55", linewidth = 0.5) +
    geom_line(linewidth = 0.85, alpha = 0.9) +
    scale_color_manual(values = pal_s2, labels = lbls) +
    coord_equal(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
    labs(title = title_txt, x = "Recall", y = "Precision") +
    theme_bw(base_size = 11) +
    theme(
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold", size = 11.5, hjust = 0.5),
      legend.position = leg_pos,
      legend.justification = leg_just,
      legend.title = element_blank(),
      legend.background = element_rect(fill = alpha("white", 0.85), color = NA),
      legend.text = element_text(size = 8.2),
      legend.key.height = unit(0.42, "cm")
    )
}

p_all_roc <- make_roc_plot(res_all, "A. All HSCR vs. Controls (ROC)")
p_all_prc <- make_prc_plot(res_all, "A. All HSCR vs. Controls (Precision-Recall)", leg_pos = c(0.03, 0.04), leg_just = c(0, 0))
p_lng_roc <- make_roc_plot(res_long, "B. L-HSCR/TCA vs. Controls (ROC)")
p_lng_prc <- make_prc_plot(res_long, "B. L-HSCR/TCA vs. Controls (Precision-Recall)")

s2_path <- file.path(out_dir, "FigureS2_revised.png")
png(s2_path, width = 3000, height = 2700, res = 300, bg = "white")
grid.arrange(p_all_roc, p_all_prc, p_lng_roc, p_lng_prc, ncol = 2)
dev.off()
cat("Saved:", s2_path, "\n")
