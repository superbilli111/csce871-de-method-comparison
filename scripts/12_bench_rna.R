# =============================================================================
# 12_bench_rna.R  --  RNA benchmark on the 48-replicate yeast study (Schurch)
# -----------------------------------------------------------------------------
# Dataset: Schurch et al. (2016) yeast wild type vs snf2 knockout RNA-seq
# (schurch16_se.rds: 7126 genes x 86 samples, 44 knockout / 42 wildtype).
# This file already looks like the QC'd/clean set the authors distribute
# (86 of the original ~96 libraries), so we do NOT drop any further
# replicates here.
#
# There is no independently known truth (unlike the E. coli spike-in in
# 11_bench_prot.R). Instead, a high-confidence REFERENCE is built from all
# 86 samples: genes with padj < 0.05 in BOTH DESeq2 and edgeR-QL. Each
# method is then run on small random subsamples (n = 3, 5, 10 per group,
# 10 subsamples each) and its calls are scored against that reference.
# This shows how well small-n calls agree with the well-powered answer.
#
# NOTE: 14_report_fixes.R (section E) repeats this with a STRICTER
# reference (also |log2FC| >= 1, plus an explicit "true null" set), which
# is the version used in the report.
#
# Same rules as 02_rna_prep.R / 03_rna_de.R: filterByExpr shared filter
# (applied fresh inside each subsample), padj < 0.05, BH, and explicit
# factor levels.
#
# Input (already placed locally):
#   data/raw/bench_rna/schurch16_se.rds -- SummarizedExperiment,
#     assay "counts" (7126 genes x 86 samples), colData$condition is
#     "knockout"/"wildtype"
#
# Output:
#   results/bench/rna_bench_consensus.csv   -- full-data consensus reference
#   results/bench/rna_bench_detail.csv      -- per method/n/replicate metrics
#   results/bench/rna_bench_metrics.csv     -- summarized (mean/SD over replicates)
#
# Run: Rscript scripts/12_bench_rna.R
# =============================================================================

## ---- settings ---------------------------------------------------------
set.seed(1)

se_path      <- "data/raw/bench_rna/schurch16_se.rds"
out_dir      <- "results/bench"
group_levels <- c("wildtype", "knockout")  # explicit factor levels; log2FC = knockout - wildtype
n_per_group_grid <- c(3, 5, 10)            # subsample sizes per group
n_replicates <- 10                         # random subsamples per size
padj_cutoff  <- 0.05
consensus_padj_cutoff <- 0.05

suppressPackageStartupMessages({
  library(data.table)
  library(DESeq2)
  library(edgeR)
  library(limma)
  library(SummarizedExperiment)
  library(pROC)
})

if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

if (!file.exists(se_path)) {
  stop(sprintf("WARN: %s not found. Place the Schurch et al. yeast SummarizedExperiment RDS there.", se_path))
}

## ---- load -----------------------------------------------------------------
se <- readRDS(se_path)
counts_mat_full <- assay(se, "counts")   # genes x 86 samples
condition <- colData(se)$condition       # "wildtype" / "knockout" per sample
stopifnot(all(condition %in% group_levels))

n_wt_full <- sum(condition == "wildtype")
n_ko_full <- sum(condition == "knockout")
cat(sprintf("Loaded Schurch et al. dataset: %d genes x %d samples (%d wildtype, %d knockout)\n",
            nrow(counts_mat_full), ncol(counts_mat_full), n_wt_full, n_ko_full))
cat("NOTE: schurch16_se.rds (86 samples) already looks like the authors' QC'd/clean set (of the original ~96 libraries) -- not dropping any further replicates here.\n")

# DESeq2 and edgeR need integer counts.
is_integer_like <- all(counts_mat_full == round(counts_mat_full))
if (!is_integer_like) stop("WARN: Schurch bench counts are not all integers -- check input.")

wt_ids <- colnames(counts_mat_full)[condition == "wildtype"]
ko_ids <- colnames(counts_mat_full)[condition == "knockout"]

## ---- build full-data consensus reference: DESeq2 AND edgeR-QL agree ----------
group_full <- factor(condition, levels = group_levels)
keep_full <- filterByExpr(counts_mat_full, group = group_full)
counts_filtered_full <- counts_mat_full[keep_full, , drop = FALSE]
cat(sprintf("Full-data shared filter (filterByExpr): kept %d / %d genes\n", sum(keep_full), nrow(counts_mat_full)))

design_full <- model.matrix(~group_full)

# DESeq2 on all 86 samples.
dds_full <- DESeqDataSetFromMatrix(counts_filtered_full, DataFrame(group = group_full), design = ~group)
dds_full <- DESeq(dds_full)
res_deseq2_full <- results(dds_full, contrast = c("group", "knockout", "wildtype"), independentFiltering = FALSE)

# edgeR quasi-likelihood on all 86 samples.
dge_full <- DGEList(counts = counts_filtered_full, group = group_full)
dge_full <- normLibSizes(dge_full)
dge_full <- estimateDisp(dge_full, design_full)
fit_full <- glmQLFit(dge_full, design_full)
qlf_full <- glmQLFTest(fit_full, coef = 2)
tt_full <- topTags(qlf_full, n = Inf, sort.by = "none")$table

# Reference "true DE" set = significant in BOTH methods.
deseq2_sig_full <- rownames(res_deseq2_full)[!is.na(res_deseq2_full$padj) & res_deseq2_full$padj < consensus_padj_cutoff]
edger_sig_full <- rownames(tt_full)[!is.na(tt_full$FDR) & tt_full$FDR < consensus_padj_cutoff]
consensus_sig <- intersect(deseq2_sig_full, edger_sig_full)

# match() lines up each method's rows with the filtered gene order.
consensus_dt <- data.table(
  feature_id = rownames(counts_filtered_full),
  padj_deseq2_full = res_deseq2_full$padj[match(rownames(counts_filtered_full), rownames(res_deseq2_full))],
  padj_edger_full = tt_full$FDR[match(rownames(counts_filtered_full), rownames(tt_full))],
  consensus_sig = rownames(counts_filtered_full) %in% consensus_sig
)
fwrite(consensus_dt, file.path(out_dir, "rna_bench_consensus.csv"))
cat(sprintf("Full-data consensus reference (DESeq2 AND edgeR-QL both padj < %.2f, n=%d+%d): %d / %d genes called DE (DESeq2 alone: %d, edgeR alone: %d)\n",
            consensus_padj_cutoff, n_wt_full, n_ko_full, length(consensus_sig), nrow(consensus_dt),
            length(deseq2_sig_full), length(edger_sig_full)))

shared_features_full <- rownames(counts_filtered_full)  # universe used for the consensus itself

## ---- same method wrappers as 03_rna_de.R (minimal re-implementation) ----------
# Each returns feature_id, pvalue, padj for one subsample.
run_deseq2 <- function(mat, group) {
  dds <- DESeqDataSetFromMatrix(mat, DataFrame(group = group), design = ~group)
  dds <- suppressMessages(DESeq(dds, quiet = TRUE))
  res <- results(dds, contrast = c("group", "knockout", "wildtype"), independentFiltering = FALSE)
  data.table(feature_id = rownames(res), pvalue = res$pvalue, padj = res$padj)
}
run_edger_ql <- function(mat, group, design) {
  dge <- DGEList(counts = mat, group = group)
  dge <- normLibSizes(dge)
  dge <- estimateDisp(dge, design)
  fit <- glmQLFit(dge, design)
  qlf <- glmQLFTest(fit, coef = 2)
  tt <- topTags(qlf, n = Inf, sort.by = "none")$table
  data.table(feature_id = rownames(tt), pvalue = tt$PValue, padj = tt$FDR)
}
run_voom <- function(mat, group, design) {
  dge <- DGEList(counts = mat, group = group)
  dge <- normLibSizes(dge)
  v <- suppressWarnings(voom(dge, design))
  fit <- eBayes(lmFit(v, design))
  tt <- topTable(fit, coef = 2, number = Inf, sort.by = "none")
  data.table(feature_id = rownames(tt), pvalue = tt$P.Value, padj = tt$adj.P.Val)
}
run_welch <- function(mat, group) {
  dge <- DGEList(counts = mat); dge <- normLibSizes(dge)
  log_cpm <- cpm(dge, log = TRUE, prior.count = 1)
  is_ko <- group == "knockout"; is_wt <- group == "wildtype"
  res <- apply(log_cpm, 1, function(x) {
    tt <- tryCatch(t.test(x[is_ko], x[is_wt], var.equal = FALSE), error = function(e) NULL)
    if (is.null(tt)) return(NA_real_)
    tt$p.value
  })
  data.table(feature_id = rownames(log_cpm), pvalue = res, padj = p.adjust(res, method = "BH"))
}

## ---- metrics (matched by feature_id, not row position) ------------------------
# Every gene not in the reference DE set counts as "not DE" here.
compute_metrics <- function(tbl, truth_lookup) {
  truth_vec <- unname(truth_lookup[tbl$feature_id])
  truth_vec[is.na(truth_vec)] <- FALSE  # genes dropped from the full-data consensus universe entirely count as not-true
  called <- !is.na(tbl$padj) & tbl$padj < padj_cutoff
  tp <- sum(called & truth_vec); fp <- sum(called & !truth_vec); fn <- sum(!called & truth_vec)
  sensitivity <- if ((tp + fn) > 0) tp / (tp + fn) else NA_real_
  precision <- if (sum(called) > 0) tp / sum(called) else NA_real_
  observed_fdr <- if (sum(called) > 0) fp / sum(called) else 0
  auc <- tryCatch({
    roc_obj <- pROC::roc(response = truth_vec, predictor = -log10(pmax(tbl$pvalue, 1e-300)), quiet = TRUE)
    as.numeric(pROC::auc(roc_obj))
  }, error = function(e) NA_real_)
  data.table(n_called = sum(called), tp = tp, fp = fp, fn = fn,
             sensitivity = sensitivity, precision = precision, observed_fdr = observed_fdr, auc = auc)
}

truth_lookup <- setNames(consensus_dt$consensus_sig, consensus_dt$feature_id)

## ---- subsample loop: n = 3, 5, 10 per group, 10 replicates, fixed seed --------
detail_list <- list()
for (n in n_per_group_grid) {
  if (n > min(length(wt_ids), length(ko_ids))) {
    cat(sprintf("WARN: n=%d exceeds available replicates (wildtype=%d, knockout=%d), skipping\n", n, length(wt_ids), length(ko_ids)))
    next
  }
  for (rep_i in seq_len(n_replicates)) {
    # Pick n wild-type and n knockout samples at random (reproducible seed).
    seed <- 1000 * n + rep_i
    set.seed(seed)
    sub_wt <- sample(wt_ids, n)
    sub_ko <- sample(ko_ids, n)
    sub_samples <- c(sub_wt, sub_ko)
    sub_group <- factor(c(rep("wildtype", n), rep("knockout", n)), levels = group_levels)
    sub_design <- model.matrix(~sub_group)

    mat <- counts_mat_full[, sub_samples, drop = FALSE]
    # The shared filter is applied fresh inside each subsample: all 4 methods
    # get the same genes within a replicate, but the gene set may differ
    # between replicates and sample sizes, as it would in a real study.
    keep <- filterByExpr(mat, group = sub_group)
    mat_f <- mat[keep, , drop = FALSE]

    # Run all 4 methods; a failure gives NULL and is skipped below.
    methods_out <- list(
      DESeq2 = tryCatch(run_deseq2(mat_f, sub_group), error = function(e) NULL),
      edgeR_QL = tryCatch(run_edger_ql(mat_f, sub_group, sub_design), error = function(e) NULL),
      limma_voom = tryCatch(run_voom(mat_f, sub_group, sub_design), error = function(e) NULL),
      Welch_t = tryCatch(run_welch(mat_f, sub_group), error = function(e) NULL)
    )
    for (m in names(methods_out)) {
      tbl <- methods_out[[m]]
      if (is.null(tbl)) next
      met <- compute_metrics(tbl, truth_lookup)
      detail_list[[length(detail_list) + 1]] <- cbind(method = m, n_per_group = n, replicate = rep_i, seed = seed, met)
    }
  }
  cat(sprintf("Completed n=%d (%d replicates)\n", n, n_replicates))
}

detail_dt <- rbindlist(detail_list, fill = TRUE)
fwrite(detail_dt, file.path(out_dir, "rna_bench_detail.csv"))

# Mean and SD over the 10 subsamples, per method and sample size.
summary_dt <- detail_dt[, .(
  sensitivity_mean = mean(sensitivity, na.rm = TRUE), sensitivity_sd = sd(sensitivity, na.rm = TRUE),
  precision_mean = mean(precision, na.rm = TRUE), precision_sd = sd(precision, na.rm = TRUE),
  observed_fdr_mean = mean(observed_fdr, na.rm = TRUE), observed_fdr_sd = sd(observed_fdr, na.rm = TRUE),
  auc_mean = mean(auc, na.rm = TRUE), auc_sd = sd(auc, na.rm = TRUE)
), by = .(method, n_per_group)]
fwrite(summary_dt, file.path(out_dir, "rna_bench_metrics.csv"))

cat("\n==== Schurch yeast RNA benchmark: small-n vs full-data (DESeq2 AND edgeR) consensus ====\n")
print(summary_dt)

## ---- print next to the simulation's numbers (07_sim_rna.R) for comparison ----
sim_summary_path <- "results/sim/rna_sim_summary.csv"
if (file.exists(sim_summary_path)) {
  sim_summary <- fread(sim_summary_path)
  cat("\n==== Side by side: simulation (synthetic truth) vs benchmark (real yeast, consensus truth) ====\n")
  combined <- rbindlist(list(
    cbind(source = "simulation", sim_summary[, .(method, n_per_group, sensitivity_mean, precision_mean, observed_fdr_mean, auc_mean)]),
    cbind(source = "bench_schurch", summary_dt[, .(method, n_per_group, sensitivity_mean, precision_mean, observed_fdr_mean, auc_mean)])
  ))
  setorder(combined, method, n_per_group, source)
  print(combined)
  fwrite(combined, file.path(out_dir, "rna_sim_vs_bench_comparison.csv"))
} else {
  cat("NOTE: results/sim/rna_sim_summary.csv not found -- run 07_sim_rna.R to see the side-by-side comparison.\n")
}

## ---- self-checks ----------------------------------------------------------
cat("\n==== 12_bench_rna.R self-checks ====\n")
cat(sprintf("PASS: loaded %d wildtype / %d knockout samples (no further replicates dropped)\n", n_wt_full, n_ko_full))
cat(sprintf("PASS: built full-data consensus reference (DESeq2 AND edgeR-QL, padj < %.2f): %d / %d genes\n",
            consensus_padj_cutoff, length(consensus_sig), nrow(consensus_dt)))
cat(sprintf("PASS: ran %d method x sample-size x replicate combinations\n", nrow(detail_dt)))
cat(sprintf("PASS: wrote %s and %s\n", file.path(out_dir, "rna_bench_metrics.csv"), file.path(out_dir, "rna_bench_detail.csv")))
cat("NOTE: this benchmark scores against a full-data CONSENSUS (DESeq2 AND edgeR-QL agreement on all 86 samples), not independently verified ground truth (unlike 11_bench_prot.R's E. coli spike-in truth).\n")
