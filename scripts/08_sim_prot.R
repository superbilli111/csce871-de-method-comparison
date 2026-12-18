# =============================================================================
# 08_sim_prot.R  --  proteomics simulation with known truth
# -----------------------------------------------------------------------------
# Same idea as 07_sim_rna.R, for log2 protein intensities:
#   - per-protein mean and SD are estimated from the 3 real WT samples
#   - the SD depends on peptide count (fewer peptides -> noisier protein),
#     fitted as a straight line on the log-log scale
#   - missing values depend on intensity (low-abundance proteins are missing
#     more often), fitted with a logistic regression on the real data
#   - 10% of proteins truly change by |log2FC| 0.5 to 2
#   - n = 3, 5, 10 per group, 30 replicates, plus a null-only run
#
# Methods: limma, DEqMS and Welch (same logic as 05_prot_de.R).
# MSstats is NOT simulated: it needs peptide-level data, and simulating
# realistic peptide-level data was out of scope for this project. This is
# listed as a limitation in the report.
#
# Outputs: results/sim/protein_sim_{results,summary,null_check}.csv,
#          figures/protein_sim_<metric>.pdf
#
# Run: Rscript scripts/08_sim_prot.R
# =============================================================================

## ---- settings ---------------------------------------------------------
filtered_path <- "data/processed/protein_lfq_filtered.csv"
samples_path  <- "data/metadata/samples.csv"
sim_dir       <- "results/sim"
fig_dir       <- "figures"

sample_sizes <- c(3, 5, 10)
n_replicates <- 30
pct_de       <- 0.10
lfc_range    <- c(0.5, 2)
padj_cutoff  <- 0.05
nominal_fdrs <- c(0.01, 0.05, 0.10)
group_levels <- c("WT", "KO")
include_msstats_sim <- FALSE  # MSstats simulation not implemented (see header)

suppressPackageStartupMessages({
  library(data.table)
  library(limma)
  library(DEqMS)
  library(ggplot2)
})

if (!dir.exists(sim_dir)) dir.create(sim_dir, recursive = TRUE)

if (!file.exists(filtered_path)) {
  stop(sprintf("WARN: %s not found. Run 04_prot_prep.R first.", filtered_path))
}

## ---- estimate parameters from real WT samples --------------------------------
filtered_dt <- fread(filtered_path)
samples <- fread(samples_path)
samples <- samples[group %in% group_levels]
wt_ids <- samples$sample_id[samples$group == "WT"]
stopifnot(all(wt_ids %in% names(filtered_dt)))

wt_log2 <- as.matrix(filtered_dt[, ..wt_ids])
rownames(wt_log2) <- filtered_dt$feature_id
peptide_counts_real <- filtered_dt$razor_unique_peptides

protein_mean <- rowMeans(wt_log2, na.rm = TRUE)
protein_sd <- apply(wt_log2, 1, sd, na.rm = TRUE)
# Proteins with < 2 WT values have no SD; use the median SD for them.
protein_sd[!is.finite(protein_sd) | protein_sd <= 0] <- median(protein_sd, na.rm = TRUE)

n_proteins <- length(protein_mean)

## ---- fit variance ~ peptide count relationship --------------------------------
# log(SD) = a + b * log(peptide count); b is expected to be negative.
valid_pep <- !is.na(peptide_counts_real) & peptide_counts_real > 0 & is.finite(protein_sd)
if (sum(valid_pep) > 10) {
  fit_var <- lm(log(protein_sd[valid_pep]) ~ log(peptide_counts_real[valid_pep]))
  cat("Fitted variance ~ peptide count relationship (log-log):\n"); print(coef(fit_var))
} else {
  cat("WARN: not enough valid peptide-count data to fit variance relationship; using real per-protein SD directly.\n")
  fit_var <- NULL
}

## ---- fit intensity-dependent missingness (logistic) ---------------------------
# Every protein x sample cell is one observation: missing (1) or not (0).
# For missing cells the protein's WT mean stands in for the unknown intensity.
missing_mask_real <- is.na(as.matrix(filtered_dt[, samples$sample_id, with = FALSE]))
intensity_all <- as.vector(as.matrix(filtered_dt[, samples$sample_id, with = FALSE]))
missing_all <- as.vector(missing_mask_real)
valid_fit <- is.finite(intensity_all) | missing_all
fit_data <- data.frame(intensity = ifelse(is.na(intensity_all), protein_mean[rep(seq_len(n_proteins), length(samples$sample_id))], intensity_all),
                        missing = as.integer(missing_all))
missing_logit_fit <- tryCatch(
  glm(missing ~ intensity, data = fit_data, family = binomial()),
  error = function(e) { cat(sprintf("WARN: logistic missingness fit failed: %s\n", conditionMessage(e))); NULL }
)
overall_missing_rate <- mean(missing_all)
cat(sprintf("Overall real missing rate: %.3f\n", overall_missing_rate))

# Draw peptide counts for simulated proteins from the real distribution.
sample_peptide_counts <- function(n) {
  pool <- peptide_counts_real[!is.na(peptide_counts_real) & peptide_counts_real > 0]
  if (length(pool) == 0) return(rep(3, n))
  sample(pool, n, replace = TRUE)
}

# Predicted SD for a given peptide count (from the log-log fit above).
sim_sd_from_peptides <- function(pep_counts) {
  if (is.null(fit_var)) return(sample(protein_sd, length(pep_counts), replace = TRUE))
  exp(predict(fit_var, newdata = data.frame(peptide_counts_real = pep_counts)))
}

# TRUE = this value goes missing; low intensities are more likely to.
simulate_missing <- function(intensity_vec) {
  if (is.null(missing_logit_fit)) {
    return(rbinom(length(intensity_vec), 1, overall_missing_rate) == 1)
  }
  p_missing <- predict(missing_logit_fit, newdata = data.frame(intensity = intensity_vec), type = "response")
  rbinom(length(intensity_vec), 1, p_missing) == 1
}

## ---- simulate one dataset -----------------------------------------------------
simulate_dataset <- function(n_per_group, seed, pct_de_setting = pct_de) {
  set.seed(seed)
  n_total <- 2 * n_per_group
  group <- factor(rep(group_levels, each = n_per_group), levels = group_levels)

  # Choose the truly changed proteins and their true log2 fold changes.
  n_de <- round(n_proteins * pct_de_setting)
  de_idx <- sample(seq_len(n_proteins), n_de)
  log2fc_true <- rep(0, n_proteins)
  mags <- runif(n_de, lfc_range[1], lfc_range[2])
  signs <- sample(c(-1, 1), n_de, replace = TRUE)
  log2fc_true[de_idx] <- mags * signs

  pep_counts <- sample_peptide_counts(n_proteins)
  sds <- sim_sd_from_peptides(pep_counts)

  # True mean per protein x sample; KO samples of DE proteins are shifted.
  mean_mat <- matrix(protein_mean, nrow = n_proteins, ncol = n_total)
  ko_cols <- which(group == "KO")
  mean_mat[de_idx, ko_cols] <- mean_mat[de_idx, ko_cols] + log2fc_true[de_idx]

  # Add normal noise with each protein's SD, then blank out missing values.
  noise <- matrix(rnorm(n_proteins * n_total, mean = 0, sd = rep(sds, n_total)), nrow = n_proteins)
  intensity_mat <- mean_mat + noise

  missing_mat <- matrix(simulate_missing(as.vector(intensity_mat)), nrow = n_proteins, ncol = n_total)
  intensity_mat[missing_mat] <- NA

  rownames(intensity_mat) <- rownames(wt_log2)
  colnames(intensity_mat) <- paste0(group, "_", seq_len(n_total))

  list(log2_mat = intensity_mat, group = group, truth_de = de_idx, log2fc_true = log2fc_true,
       peptide_counts = pep_counts)
}

## ---- wrapper functions (same logic as 05_prot_de.R) ---------------------------
run_limma <- function(log2_mat, group, peptide_counts) {
  design <- model.matrix(~group)
  fit <- lmFit(log2_mat, design)
  fit <- eBayes(fit)
  tt <- topTable(fit, coef = 2, number = Inf, sort.by = "none")
  # The fit is also returned so DEqMS can build on it.
  list(table = data.table(feature_id = rownames(tt), pvalue = tt$P.Value, padj = tt$adj.P.Val), fit = fit)
}

run_deqms <- function(log2_mat, group, peptide_counts) {
  base <- run_limma(log2_mat, group, peptide_counts)
  fit <- base$fit
  fit$count <- peptide_counts
  fit2 <- tryCatch(spectraCounteBayes(fit), error = function(e) NULL)
  if (is.null(fit2)) return(NULL)
  res <- outputResult(fit2, coef_col = 2)
  data.table(feature_id = rownames(res), pvalue = res$sca.P.Value, padj = res$sca.adj.pval)
}

run_welch <- function(log2_mat, group, peptide_counts) {
  is_ko <- group == "KO"; is_wt <- group == "WT"
  res <- apply(log2_mat, 1, function(x) {
    xk <- x[is_ko][!is.na(x[is_ko])]; xw <- x[is_wt][!is.na(x[is_wt])]
    if (length(xk) < 2 || length(xw) < 2) return(NA_real_)
    tt <- tryCatch(t.test(xk, xw, var.equal = FALSE), error = function(e) NULL)
    if (is.null(tt)) return(NA_real_)
    tt$p.value
  })
  padj <- p.adjust(res, method = "BH")
  data.table(feature_id = rownames(log2_mat), pvalue = res, padj = padj)
}

# Each entry takes a simulated dataset `d` and returns feature_id/pvalue/padj.
methods <- list(limma = function(d) run_limma(d$log2_mat, d$group, d$peptide_counts)$table,
                DEqMS = function(d) run_deqms(d$log2_mat, d$group, d$peptide_counts),
                Welch_t = function(d) run_welch(d$log2_mat, d$group, d$peptide_counts))

if (include_msstats_sim) {
  cat("NOTE: MSstats protein simulation requested but not implemented (needs a peptide-level simulation). Skipping MSstats.\n")
}

## ---- metrics (shared logic with 07_sim_rna.R, reimplemented) ------------------
# See compute_metrics() in 07_sim_rna.R for a line-by-line explanation.
zoo_mean <- function(x) (head(x, -1) + tail(x, -1)) / 2

compute_metrics <- function(result_dt, truth_de_idx, feature_ids) {
  if (is.null(result_dt)) return(NULL)
  # NOTE: truth is keyed by feature_id (not row position), because DEqMS's
  # outputResult() re-sorts its output table -- a positional truth vector
  # would silently misalign with the p-values for DEqMS specifically.
  truth_lookup <- setNames(rep(FALSE, length(feature_ids)), feature_ids)
  truth_lookup[feature_ids[truth_de_idx]] <- TRUE
  truth <- unname(truth_lookup[result_dt$feature_id])
  stopifnot(!anyNA(truth))

  # Confusion counts at padj < 0.05.
  called <- !is.na(result_dt$padj) & result_dt$padj < padj_cutoff
  tp <- sum(called & truth); fp <- sum(called & !truth); n_called <- sum(called)
  sensitivity <- tp / sum(truth)
  precision <- if (n_called > 0) tp / n_called else NA_real_
  observed_fdr <- if (n_called > 0) fp / n_called else 0

  # Rank-sum (Mann-Whitney) AUC.
  pvals <- result_dt$pvalue; pvals[is.na(pvals)] <- 1
  ranks <- rank(-pvals)
  n_pos <- sum(truth); n_neg <- length(truth) - n_pos
  auc <- if (n_pos > 0 && n_neg > 0) (sum(ranks[truth]) - n_pos * (n_pos + 1) / 2) / (n_pos * n_neg) else NA_real_

  # Partial AUC over false positive rate <= 0.1.
  partial_auc <- NA_real_
  tryCatch({
    thresholds <- sort(unique(pvals))
    tpr_fpr <- t(sapply(thresholds, function(th) {
      call <- pvals <= th
      c(fpr = sum(call & !truth) / n_neg, tpr = sum(call & truth) / n_pos)
    }))
    tpr_fpr <- tpr_fpr[order(tpr_fpr[, "fpr"]), , drop = FALSE]
    keep <- tpr_fpr[, "fpr"] <= 0.1
    if (sum(keep) >= 2) partial_auc <<- sum(diff(tpr_fpr[keep, "fpr"]) * zoo_mean(tpr_fpr[keep, "tpr"]))
  }, error = function(e) {})

  # Observed FDR when calling at each nominal FDR level.
  calib <- sapply(nominal_fdrs, function(nf) {
    call <- !is.na(result_dt$padj) & result_dt$padj < nf
    if (sum(call) == 0) return(0)
    sum(call & !truth) / sum(call)
  })
  names(calib) <- paste0("obs_fdr_at_", nominal_fdrs)

  c(sensitivity = sensitivity, precision = precision, observed_fdr = observed_fdr,
    auc = auc, partial_auc = partial_auc, n_called = n_called, calib)
}

## ---- run simulation grid ---------------------------------------------------
all_results <- list()
null_check <- list()

for (n_per_group in sample_sizes) {
  cat(sprintf("\n== Simulating n = %d per group ==\n", n_per_group))
  for (rep_i in seq_len(n_replicates)) {
    seed <- 2000 * n_per_group + rep_i  # different seed range from 07_sim_rna.R
    sim <- simulate_dataset(n_per_group, seed)
    for (method_name in names(methods)) {
      res <- tryCatch(methods[[method_name]](sim), error = function(e) { cat(sprintf("WARN: %s failed at n=%d rep=%d: %s\n", method_name, n_per_group, rep_i, conditionMessage(e))); NULL })
      m <- compute_metrics(res, sim$truth_de, rownames(wt_log2))
      if (is.null(m)) next
      all_results[[length(all_results) + 1]] <- as.list(c(method = method_name, n_per_group = n_per_group, replicate = rep_i, seed = seed, m))
    }
  }

  # Null-only dataset: every significant call is a false positive.
  sim_null <- simulate_dataset(n_per_group, seed = 998000 + n_per_group, pct_de_setting = 0)
  for (method_name in names(methods)) {
    res <- tryCatch(methods[[method_name]](sim_null), error = function(e) NULL)
    if (is.null(res)) next
    called <- !is.na(res$padj) & res$padj < padj_cutoff
    null_check[[length(null_check) + 1]] <- data.table(method = method_name, n_per_group = n_per_group,
                                                          fp_rate = sum(called) / length(called))
  }
}

# Convert the character columns produced by c() back to numbers.
results_dt <- rbindlist(all_results)
numeric_cols <- c("n_per_group", "replicate", "seed", "sensitivity", "precision", "observed_fdr",
                   "auc", "partial_auc", "n_called", paste0("obs_fdr_at_", nominal_fdrs))
for (col in numeric_cols) results_dt[[col]] <- as.numeric(results_dt[[col]])
fwrite(results_dt, file.path(sim_dir, "protein_sim_results.csv"))

null_dt <- rbindlist(null_check)
fwrite(null_dt, file.path(sim_dir, "protein_sim_null_check.csv"))

# Mean and SD of every metric over the 30 replicates.
summary_dt <- results_dt[, .(
  sensitivity_mean = mean(sensitivity, na.rm = TRUE), sensitivity_sd = sd(sensitivity, na.rm = TRUE),
  precision_mean = mean(precision, na.rm = TRUE), precision_sd = sd(precision, na.rm = TRUE),
  observed_fdr_mean = mean(observed_fdr, na.rm = TRUE), observed_fdr_sd = sd(observed_fdr, na.rm = TRUE),
  auc_mean = mean(auc, na.rm = TRUE), auc_sd = sd(auc, na.rm = TRUE),
  partial_auc_mean = mean(partial_auc, na.rm = TRUE), partial_auc_sd = sd(partial_auc, na.rm = TRUE)
), by = .(method, n_per_group)]
fwrite(summary_dt, file.path(sim_dir, "protein_sim_summary.csv"))

# One plot per metric: mean +/- SD vs sample size, one line per method.
for (metric in c("sensitivity", "precision", "observed_fdr", "auc")) {
  mean_col <- paste0(metric, "_mean"); sd_col <- paste0(metric, "_sd")
  p <- ggplot(summary_dt, aes(x = n_per_group, y = .data[[mean_col]], color = method)) +
    geom_line() + geom_point() +
    geom_errorbar(aes(ymin = .data[[mean_col]] - .data[[sd_col]], ymax = .data[[mean_col]] + .data[[sd_col]]), width = 0.3) +
    theme_bw() +
    labs(title = sprintf("Protein simulation: %s vs sample size", metric), x = "n per group", y = metric)
  ggsave(file.path(fig_dir, sprintf("protein_sim_%s.pdf", metric)), p, width = 6, height = 5)
}

## ---- self-checks ----------------------------------------------------------
cat("\n==== 08_sim_prot.R self-checks ====\n")
for (i in seq_len(nrow(null_dt))) {
  row <- null_dt[i]
  cat(sprintf("%s: %s at n=%d null-only false positive rate = %.3f (expect <= ~0.05)\n",
              if (row$fp_rate <= 0.07) "PASS" else "WARN", row$method, row$n_per_group, row$fp_rate))
}
cat(sprintf("PASS: wrote %d simulation result rows to %s\n", nrow(results_dt), file.path(sim_dir, "protein_sim_results.csv")))
cat("LIMITATION: MSstats is not included in the protein simulation (feature-level peptide simulation not implemented).\n")
