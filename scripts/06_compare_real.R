# =============================================================================
# 06_compare_real.R  --  compare the DE methods on the real IL-10 data
# -----------------------------------------------------------------------------
# The IL-10 study has no known "true" list of changed genes, so everything
# here describes how the methods DIFFER; none of it measures accuracy.
# Accuracy is measured on data with known truth: the simulations (07, 08)
# and the external benchmarks (11, 12, 14).
#
# What is computed (for RNA and protein separately)
#   - hit counts: number of features with padj < 0.05 per method
#   - overlap of significant sets: UpSet plot + pairwise Jaccard index
#   - Spearman correlation of each method's test statistic (do the methods
#     rank genes the same way?)
#   - rank and padj of known colitis marker genes
#   - RNA vs protein log2FC agreement (group level only)
#   - rough comparison with the hit counts reported by Li et al. 2025
#
# Run: Rscript scripts/06_compare_real.R
# =============================================================================

## ---- settings ---------------------------------------------------------
set.seed(1)

de_dir <- "results/de"
fig_dir <- "figures"
markers_path <- "data/metadata/colitis_markers.csv"
padj_cutoff <- 0.05

suppressPackageStartupMessages({
  library(data.table)
  library(UpSetR)
  library(ggplot2)
})

if (!dir.exists(fig_dir)) dir.create(fig_dir, recursive = TRUE)

rna_methods <- c("DESeq2", "edgeR_QL", "limma_voom", "Welch_t")
prot_methods <- c("limma", "DEqMS", "Welch_t", "MSstats")

# Read results/de/<omics>_<method>.csv for each method that exists.
load_tables <- function(omics, methods) {
  tbls <- list()
  for (m in methods) {
    path <- file.path(de_dir, sprintf("%s_%s.csv", omics, m))
    if (file.exists(path)) {
      tbls[[m]] <- fread(path)
    } else {
      cat(sprintf("WARN: %s not found, skipping %s in real-data comparison\n", path, m))
    }
  }
  tbls
}

rna_tbls <- load_tables("rna", rna_methods)
prot_tbls <- load_tables("protein", prot_methods)

## ---- hit counts ------------------------------------------------------------
# One row per method: how many features pass padj < 0.05.
hit_counts <- function(tbls) {
  rbindlist(lapply(names(tbls), function(m) {
    tbl <- tbls[[m]]
    data.table(method = m, n_sig = sum(tbl$padj < padj_cutoff, na.rm = TRUE))
  }))
}
rna_hits <- hit_counts(rna_tbls)
prot_hits <- hit_counts(prot_tbls)
cat("RNA hit counts (descriptive only, not an accuracy measure):\n"); print(rna_hits)
cat("Protein hit counts (descriptive only, not an accuracy measure):\n"); print(prot_hits)
fwrite(rna_hits, file.path(de_dir, "..", "de", "rna_hit_counts.csv"))      # = results/de/
fwrite(prot_hits, file.path(de_dir, "..", "de", "protein_hit_counts.csv"))

## ---- overlap: UpSet + Jaccard ------------------------------------------------
# List of significant feature IDs, one vector per method.
sig_sets <- function(tbls) {
  lapply(tbls, function(tbl) tbl$feature_id[!is.na(tbl$padj) & tbl$padj < padj_cutoff])
}

# Jaccard index = |A and B| / |A or B|: 1 = identical sets, 0 = no overlap.
# Undefined (NA) when both sets are empty.
jaccard <- function(a, b) {
  if (length(a) == 0 && length(b) == 0) return(NA_real_)
  length(intersect(a, b)) / length(union(a, b))
}

# Draws the UpSet plot and returns a table of Jaccard values for every
# pair of methods (combn lists all pairs).
make_upset_and_jaccard <- function(tbls, omics_label) {
  sets <- sig_sets(tbls)
  if (length(sets) < 2 || all(lengths(sets) == 0)) {
    cat(sprintf("WARN: not enough significant hits to build UpSet plot for %s\n", omics_label))
    return(NULL)
  }
  pdf(file.path(fig_dir, sprintf("%s_upset.pdf", omics_label)), width = 7, height = 5)
  print(tryCatch(upset(fromList(sets), order.by = "freq"),
                 error = function(e) { cat(sprintf("WARN: UpSetR failed: %s\n", conditionMessage(e))); NULL }))
  dev.off()

  pairs <- combn(names(sets), 2, simplify = FALSE)
  jac_dt <- rbindlist(lapply(pairs, function(p) {
    data.table(method_a = p[1], method_b = p[2], jaccard = jaccard(sets[[p[1]]], sets[[p[2]]]))
  }))
  jac_dt
}

rna_jaccard <- make_upset_and_jaccard(rna_tbls, "rna")
prot_jaccard <- make_upset_and_jaccard(prot_tbls, "protein")
if (!is.null(rna_jaccard)) fwrite(rna_jaccard, file.path(de_dir, "rna_jaccard_gene_level.csv"))
if (!is.null(prot_jaccard)) fwrite(prot_jaccard, file.path(de_dir, "protein_jaccard_gene_level.csv"))

## ---- spearman correlation of signed statistics -------------------------------
# Joins the "stat" column of every method on feature_id (only features
# present in all methods), then correlates the ranks.
# NOTE: edgeR's saved stat is an unsigned F statistic; 14_report_fixes.R
# repeats this with sign(log2FC) * -log10(p) for every method, and those
# are the values used in the report.
signed_stat_cor <- function(tbls) {
  methods <- names(tbls)
  if (length(methods) < 2) return(NULL)
  merged <- Reduce(function(x, y) merge(x, y, by = "feature_id", all = FALSE),
                    lapply(methods, function(m) {
                      d <- tbls[[m]][, .(feature_id, stat)]
                      setnames(d, "stat", m)
                      d
                    }))
  cor_mat <- cor(merged[, -1, with = FALSE], method = "spearman", use = "pairwise.complete.obs")
  cor_mat
}
rna_cor <- signed_stat_cor(rna_tbls)
prot_cor <- signed_stat_cor(prot_tbls)
cat("RNA Spearman correlation of signed statistics:\n"); print(rna_cor)
cat("Protein Spearman correlation of signed statistics:\n"); print(prot_cor)
if (!is.null(rna_cor)) write.csv(rna_cor, file.path(de_dir, "rna_signed_stat_cor.csv"))
if (!is.null(prot_cor)) write.csv(prot_cor, file.path(de_dir, "protein_signed_stat_cor.csv"))

## ---- known colitis markers ---------------------------------------------------
# For every method, rank all features by p-value (1 = most significant) and
# report where each marker gene from colitis_markers.csv lands.
if (!file.exists(markers_path)) {
  cat(sprintf("WARN: %s not found. Create it with columns: gene_symbol, description. Do NOT use Il10 itself.\n", markers_path))
} else {
  markers <- fread(markers_path)
  marker_report <- rbindlist(lapply(c(names(rna_tbls), names(prot_tbls)), function(m) {
    tbl <- if (m %in% names(rna_tbls)) rna_tbls[[m]] else prot_tbls[[m]]
    omics <- if (m %in% names(rna_tbls)) "rna" else "protein"
    tbl_ranked <- tbl[order(pvalue)]
    tbl_ranked$rank <- seq_len(nrow(tbl_ranked))
    hit <- tbl_ranked[gene_symbol %in% markers$gene_symbol]
    if (nrow(hit) == 0) return(NULL)
    data.table(method = m, omics = omics, gene_symbol = hit$gene_symbol,
               rank = hit$rank, padj = hit$padj, log2FC = hit$log2FC)
  }))
  fwrite(marker_report, file.path(de_dir, "colitis_marker_report.csv"))
  cat("Colitis marker rank/padj per method written to results/de/colitis_marker_report.csv\n")
}

## ---- RNA vs protein consistency (not truth) ----------------------------------
# NOTE: samples.csv marks pairing_verified = FALSE -- the source paper
# confirms the same cohort but not an explicit per-mouse RNA<->protein
# pairing. We therefore only do GROUP-LEVEL comparisons (KO group vs WT
# group summary statistics per gene), never a per-mouse/per-replicate
# matched comparison.
if (length(rna_tbls) > 0 && length(prot_tbls) > 0) {
  samples_check <- fread("data/metadata/samples.csv")
  if ("pairing_verified" %in% names(samples_check) && any(!samples_check$pairing_verified)) {
    cat("NOTE: per-mouse RNA<->protein pairing is NOT verified (pairing_verified = FALSE in samples.csv). Only group-level log2FC/padj comparisons are made below, not per-mouse matched comparisons.\n")
  }
  # The first table in each list is used: DESeq2 for RNA, limma for protein.
  rna_ref <- rna_tbls[[1]]  # use first available RNA method's log2FC/padj for matching by symbol
  prot_ref <- prot_tbls[[1]]
  # Genes measured in both layers are matched by gene symbol.
  merged <- merge(rna_ref[, .(gene_symbol, log2FC_rna = log2FC, padj_rna = padj)],
                   prot_ref[, .(gene_symbol, log2FC_protein = log2FC, padj_protein = padj)],
                   by = "gene_symbol")
  merged <- merged[!is.na(gene_symbol) & gene_symbol != ""]
  rp_cor <- suppressWarnings(cor(merged$log2FC_rna, merged$log2FC_protein, method = "spearman", use = "pairwise.complete.obs"))
  # Of the genes significant in BOTH layers, what fraction change in the same direction?
  both_sig <- merged[!is.na(padj_rna) & !is.na(padj_protein) & padj_rna < padj_cutoff & padj_protein < padj_cutoff]
  sign_agree <- if (nrow(both_sig) > 0) mean(sign(both_sig$log2FC_rna) == sign(both_sig$log2FC_protein)) else NA_real_
  cat(sprintf("RNA vs protein (group-level consistency, not truth): Spearman rho = %.3f, n genes both significant = %d, sign agreement = %.1f%%\n",
              rp_cor, nrow(both_sig), 100 * sign_agree))
  fwrite(merged, file.path(de_dir, "rna_vs_protein_logfc.csv"))
}

## ---- sanity check vs paper-reported hit counts --------------------------------
# Li et al. 2025 (Scientific Data, DOI 10.1038/s41597-025-05212-4) reports
# 635 DEGs (RNA) and 1,071 DEPs (protein) for this same IL10-KO vs WT colon
# cohort. Our pipeline uses different filtering/methods/thresholds than the
# paper, so an exact match is not expected -- this is a rough sanity check,
# not a validation of "accuracy". WARN if our hit count is off by more than
# 5x in either direction.
paper_deg_count <- 635
paper_dep_count <- 1071
sanity_ratio_cutoff <- 5

cat("\n==== Sanity check vs paper-reported hit counts (Li et al. 2025, DOI 10.1038/s41597-025-05212-4) ====\n")
if ("DESeq2" %in% rna_hits$method) {
  our_deg <- rna_hits[method == "DESeq2", n_sig]
  ratio <- our_deg / paper_deg_count
  within_range <- ratio >= (1 / sanity_ratio_cutoff) && ratio <= sanity_ratio_cutoff
  cat(sprintf("%s: our DESeq2 hit count = %d vs paper's 635 DEGs (ratio = %.2fx)\n",
              if (within_range) "PASS" else "WARN", our_deg, ratio))
} else {
  cat("WARN: DESeq2 results not available, cannot compare to paper's 635 DEGs\n")
}

if (nrow(prot_hits) > 0) {
  for (m in prot_hits$method) {
    our_dep <- prot_hits[method == m, n_sig]
    ratio <- our_dep / paper_dep_count
    within_range <- ratio >= (1 / sanity_ratio_cutoff) && ratio <= sanity_ratio_cutoff
    cat(sprintf("%s: our %s hit count = %d vs paper's 1,071 DEPs (ratio = %.2fx)\n",
                if (within_range) "PASS" else "WARN", m, our_dep, ratio))
  }
} else {
  cat("WARN: no protein method results available, cannot compare to paper's 1,071 DEPs\n")
}

## ---- self-checks ----------------------------------------------------------
cat("\n==== 06_compare_real.R self-checks ====\n")
cat(sprintf("PASS: loaded %d RNA method tables, %d protein method tables\n",
            length(rna_tbls), length(prot_tbls)))
cat("NOTE: none of the above metrics should be reported as accuracy; see 07_sim_rna.R / 08_sim_prot.R for that.\n")
