# =============================================================================
# 11_bench_prot.R  --  protein benchmark with known truth (PXD000279)
# -----------------------------------------------------------------------------
# PXD000279 (Cox et al. 2014, the MaxLFQ paper) mixes a constant HeLa (human)
# background with E. coli lysate spiked at a 3:1 ratio between conditions
# H and L (3 runs each). So the truth is known by design:
#   E. coli protein groups = truly changed  (true positives)
#   human protein groups   = unchanged      (true negatives)
# This is an independent check on top of the IL-10 data (06_compare_real.R),
# which has no known truth.
#
# Reuses the SAME cleanup/filter/threshold rules as 04_prot_prep.R /
# 05_prot_de.R (drop Reverse/contaminant/site-only, >= 2/3 valid values per
# group, padj < 0.05, BH, same explicit factor levels), just applied to
# the H vs L contrast instead of KO vs WT. MSstats is skipped (WARN) since
# no evidence.txt (peptide-level data) is available for this dataset.
#
# This script uses MaxQuant LFQ values without extra normalization. The
# effect of normalization (none / median of all proteins / median of human
# proteins only) is tested in 14_report_fixes.R, section D.
#
# Input (already placed locally):
#   data/raw/bench_prot/proteinGroups.txt
#   data/raw/bench_prot/experimentalDesign.txt  -- Name, Fraction, Experiment
#     (Experiment is H1/H2/H3/L1/L2/L3; proteinGroups.txt already has
#     per-experiment "LFQ intensity H1" etc. columns, so experimentalDesign.txt
#     is only used to confirm/derive the H vs L group assignment, not to
#     rename columns)
#
# Output:
#   results/bench/protein_bench_metrics.csv
#   results/bench/protein_bench_{method}.csv
#
# Run: Rscript scripts/11_bench_prot.R
# =============================================================================

## ---- settings ---------------------------------------------------------
set.seed(1)

bench_dir           <- "data/raw/bench_prot"
protein_groups_path <- file.path(bench_dir, "proteinGroups.txt")
design_path         <- file.path(bench_dir, "experimentalDesign.txt")
out_dir             <- "results/bench"
group_levels         <- c("L", "H")  # explicit factor levels: L first, H second (log2FC = H - L)
min_valid_per_group  <- 2
padj_cutoff          <- 0.05

suppressPackageStartupMessages({
  library(data.table)
  library(limma)
  library(DEqMS)
  library(matrixStats)
  library(pROC)
})

if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

if (!file.exists(protein_groups_path) || !file.exists(design_path)) {
  stop(sprintf("WARN: expected %s and %s. Place PXD000279 MaxQuant output in %s.",
               protein_groups_path, design_path, bench_dir))
}

## ---- derive H vs L group assignment from experimentalDesign.txt --------------
design_raw <- fread(design_path)
stopifnot("Experiment" %in% names(design_raw))
experiments <- unique(design_raw$Experiment)
cat("Experiments found in experimentalDesign.txt:", paste(experiments, collapse = ", "), "\n")

# Experiment labels are like H1, H2, H3, L1, L2, L3 -- one sample column per
# experiment in proteinGroups.txt ("LFQ intensity H1", etc.), already
# matching MaxQuant's own per-experiment LFQ summarization. The group is
# simply the letter before the number (taken from experimentalDesign.txt).
sample_ids <- sort(experiments)
groups_from_label <- sub("[0-9]+$", "", sample_ids)  # "H1" -> "H"
if (!all(groups_from_label %in% group_levels)) {
  stop(sprintf("WARN: could not parse H/L group from Experiment labels: %s", paste(sample_ids, collapse = ", ")))
}
design_dt <- data.table(sample_id = sample_ids, group = groups_from_label)
cat("Derived design:\n"); print(design_dt)
stopifnot(sum(design_dt$group == "H") == 3, sum(design_dt$group == "L") == 3)

group <- factor(design_dt$group, levels = group_levels)

## ---- load and clean (same rule as 04_prot_prep.R) -----------------------------
pg <- fread(protein_groups_path)
n_before <- nrow(pg)
# Older MaxQuant versions call the contaminant column "Contaminant".
flag_cols <- intersect(c("Reverse", "Contaminant", "Potential contaminant", "Only identified by site"), names(pg))
cat(sprintf("Flag columns found: %s\n", paste(flag_cols, collapse = ", ")))
drop_mask <- Reduce(`|`, lapply(flag_cols, function(cn) pg[[cn]] == "+"))
pg <- pg[!drop_mask]
cat(sprintf("Dropped %d / %d rows flagged Reverse/contaminant/site-only\n", sum(drop_mask), n_before))

## ---- LFQ columns for H1/H2/H3/L1/L2/L3 ----------------------------------------
lfq_target_cols <- paste0("LFQ intensity ", design_dt$sample_id)
missing_lfq <- setdiff(lfq_target_cols, names(pg))
if (length(missing_lfq) > 0) {
  stop(sprintf("WARN: proteinGroups.txt is missing expected LFQ columns: %s",
               paste(missing_lfq, collapse = ", ")))
}
lfq_mat <- as.matrix(pg[, ..lfq_target_cols]); colnames(lfq_mat) <- design_dt$sample_id
storage.mode(lfq_mat) <- "numeric"
lfq_mat[lfq_mat == 0] <- NA  # 0 = not quantified
log2_lfq <- log2(lfq_mat)

# Keep an un-centered copy. The analysis below uses MaxQuant LFQ as given;
# a version centered on human proteins (centered_mat) is also built further
# down, and the full normalization comparison is in 14_report_fixes.R.
log2_lfq_raw <- log2_lfq

## ---- ground truth from Fasta.headers species tag ------------------------------
# E. coli protein groups = true DE (spiked at different amounts between H
# and L); human protein groups = true negatives (constant background).
# Mixed-species groups (both a human and an E. coli header in the same
# protein group) are ambiguous for truth and are dropped, as are groups
# matching neither species (other contaminants, e.g. bovine/porcine trypsin).
fasta_col <- if ("Fasta headers" %in% names(pg)) "Fasta headers" else "Fasta.headers"
is_human <- grepl("OS=Homo sapiens", pg[[fasta_col]])
is_ecoli <- grepl("OS=Escherichia coli", pg[[fasta_col]])
is_mixed <- is_human & is_ecoli
is_neither <- !is_human & !is_ecoli
cat(sprintf("Species assignment: %d human (true negative), %d E. coli (true positive), %d mixed-species dropped, %d neither-species dropped\n",
            sum(is_human & !is_mixed), sum(is_ecoli & !is_mixed), sum(is_mixed), sum(is_neither)))

species_keep <- (is_human | is_ecoli) & !is_mixed
pg <- pg[species_keep]
log2_lfq <- log2_lfq[species_keep, , drop = FALSE]
is_spike_truth <- is_ecoli[species_keep]  # TRUE = E. coli = truly changed

first_id <- function(x) sub(";.*", "", x)
protein_id <- first_id(if ("Majority protein IDs" %in% names(pg)) pg[["Majority protein IDs"]] else pg[["Protein IDs"]])

## ---- shared filter (same rule as 04_prot_prep.R: >= 2/3 valid per group) ------
n_valid_h <- rowSums(!is.na(log2_lfq[, design_dt$sample_id[design_dt$group == "H"], drop = FALSE]))
n_valid_l <- rowSums(!is.na(log2_lfq[, design_dt$sample_id[design_dt$group == "L"], drop = FALSE]))
keep <- n_valid_h >= min_valid_per_group & n_valid_l >= min_valid_per_group
log2_mat <- log2_lfq[keep, , drop = FALSE]
truth <- is_spike_truth[keep]
protein_id_kept <- protein_id[keep]
rownames(log2_mat) <- protein_id_kept
cat(sprintf("Shared filter (>= %d/3 valid per group) kept %d / %d protein groups (%d true E. coli positives, %d human negatives)\n",
            min_valid_per_group, sum(keep), length(keep), sum(truth), sum(!truth)))

# Human-only median centering: shift each sample so the median of the
# (unchanged) human proteins is 0. Not used for the metrics below.
human_kept <- !truth
centered_mat <- log2_mat
center_offsets <- apply(centered_mat[human_kept, , drop = FALSE], 2, median, na.rm = TRUE)
centered_mat <- sweep(centered_mat, 2, center_offsets, "-")

# Column name differs depending on how the file was read.
peptide_col <- if ("Razor + unique peptides" %in% names(pg)) "Razor + unique peptides" else "Razor...unique.peptides"
peptide_counts <- pg[[peptide_col]][keep]

design <- model.matrix(~group)

## ---- same method wrappers as 05_prot_de.R -------------------------------------
run_limma <- function(mat, design) {
  fit <- eBayes(lmFit(mat, design))
  tt <- topTable(fit, coef = 2, number = Inf, sort.by = "none")
  list(fit = fit, tbl = data.table(feature_id = rownames(mat), log2FC = tt$logFC, stat = tt$t,
                                    pvalue = tt$P.Value, padj = tt$adj.P.Val))
}
run_deqms <- function(fit_limma, peptide_counts) {
  if (all(is.na(peptide_counts))) return(NULL)
  fit <- fit_limma; fit$count <- peptide_counts
  fit <- tryCatch(spectraCounteBayes(fit), error = function(e) { cat(sprintf("WARN: spectraCounteBayes failed: %s\n", conditionMessage(e))); NULL })
  if (is.null(fit)) return(NULL)
  res <- outputResult(fit, coef_col = 2)
  # NOTE: outputResult() re-sorts rows (e.g. by peptide count), so feature_id
  # is taken from rownames(res), not assumed to match the input row order.
  data.table(feature_id = rownames(res), log2FC = res$logFC, stat = res$t,
             pvalue = res$sca.P.Value, padj = res$sca.adj.pval)
}
run_welch <- function(mat, group) {
  is_h <- group == "H"; is_l <- group == "L"
  res <- apply(mat, 1, function(x) {
    xh <- x[is_h][!is.na(x[is_h])]; xl <- x[is_l][!is.na(x[is_l])]
    if (length(xh) < 2 || length(xl) < 2) return(c(log2FC = NA_real_, stat = NA_real_, pvalue = NA_real_))
    tt <- tryCatch(t.test(xh, xl, var.equal = FALSE), error = function(e) NULL)
    if (is.null(tt)) return(c(log2FC = NA_real_, stat = NA_real_, pvalue = NA_real_))
    c(log2FC = mean(xh) - mean(xl), stat = unname(tt$statistic), pvalue = tt$p.value)
  })
  res <- t(res)
  data.table(feature_id = rownames(mat), log2FC = res[, "log2FC"], stat = res[, "stat"],
             pvalue = res[, "pvalue"], padj = p.adjust(res[, "pvalue"], method = "BH"))
}

limma_out <- run_limma(log2_mat, design)
limma_tbl <- limma_out$tbl
deqms_tbl <- run_deqms(limma_out$fit, peptide_counts)
welch_tbl <- run_welch(log2_mat, group)

cat("WARN: MSstats skipped for this benchmark -- no evidence.txt (peptide-level data) available for PXD000279 in this local copy.\n")

method_tbls <- Filter(Negate(is.null), list(limma = limma_tbl, DEqMS = deqms_tbl, Welch_t = welch_tbl))

## ---- metrics vs known truth (matched by feature_id, not row position) --------
truth_lookup <- setNames(truth, protein_id_kept)

# Sensitivity, precision, observed FDR at padj < 0.05, plus ROC AUC from
# pROC (score = -log10 p, so smaller p = more confident call).
compute_metrics <- function(tbl) {
  truth_vec <- unname(truth_lookup[tbl$feature_id])
  stopifnot(!anyNA(truth_vec))
  called <- !is.na(tbl$padj) & tbl$padj < padj_cutoff
  tp <- sum(called & truth_vec); fp <- sum(called & !truth_vec)
  fn <- sum(!called & truth_vec)
  sensitivity <- if ((tp + fn) > 0) tp / (tp + fn) else NA_real_
  precision <- if (sum(called) > 0) tp / sum(called) else NA_real_
  observed_fdr <- if (sum(called) > 0) fp / sum(called) else 0
  auc <- tryCatch({
    roc_obj <- pROC::roc(response = truth_vec, predictor = -log10(pmax(tbl$pvalue, 1e-300)), quiet = TRUE)
    as.numeric(pROC::auc(roc_obj))
  }, error = function(e) NA_real_)
  data.table(n_called = sum(called), n_true = sum(truth_vec), tp = tp, fp = fp, fn = fn,
             sensitivity = sensitivity, precision = precision, observed_fdr = observed_fdr, auc = auc)
}

metrics_dt <- rbindlist(lapply(names(method_tbls), function(m) {
  cbind(method = m, compute_metrics(method_tbls[[m]]))
}))
fwrite(metrics_dt, file.path(out_dir, "protein_bench_metrics.csv"))
for (m in names(method_tbls)) fwrite(method_tbls[[m]], file.path(out_dir, sprintf("protein_bench_%s.csv", m)))

cat("\n==== PXD000279 protein benchmark metrics (known E. coli spike-in truth, H vs L) ====\n")
print(metrics_dt)

## ---- self-checks ----------------------------------------------------------
cat("\n==== 11_bench_prot.R self-checks ====\n")
cat(sprintf("%s: ground truth has both spiked (E. coli) and background (human) proteins (n true = %d, n false = %d)\n",
            if (sum(truth) > 0 && sum(!truth) > 0) "PASS" else "WARN", sum(truth), sum(!truth)))
cat(sprintf("PASS: ran %d method(s) (limma, DEqMS, Welch) on identical filtered matrix/design\n", length(method_tbls)))
cat("WARN: MSstats skipped (no evidence.txt for this dataset)\n")
cat(sprintf("PASS: wrote benchmark metrics to %s\n", file.path(out_dir, "protein_bench_metrics.csv")))
