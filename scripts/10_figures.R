# =============================================================================
# 10_figures.R  --  summary figures for the report
# -----------------------------------------------------------------------------
# Only reads CSVs written by earlier scripts; nothing is recomputed.
#   1. Simulation metrics vs sample size, RNA and protein side by side
#   2. Hit counts per method on the real IL-10 data
#   3. RNA vs protein log2FC scatter
#   4. Mean gene-level vs pathway-level Jaccard
#
# All files are written to figures/ with a "report_" prefix.
# (Any figure whose input CSV is missing is skipped with a warning.)
#
# Run: Rscript scripts/10_figures.R
# =============================================================================

## ---- settings ---------------------------------------------------------
sim_dir <- "results/sim"
de_dir  <- "results/de"
pathway_dir <- "results/pathways"
fig_dir <- "figures"

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(pheatmap)
})

if (!dir.exists(fig_dir)) dir.create(fig_dir, recursive = TRUE)

## ---- 1) simulation summary figures (already made per-metric in 07/08, this
## combines RNA + protein into side-by-side panels for the report) --------------
plot_combined_metric <- function(metric) {
  rna_path <- file.path(sim_dir, "rna_sim_summary.csv")
  prot_path <- file.path(sim_dir, "protein_sim_summary.csv")
  if (!file.exists(rna_path) || !file.exists(prot_path)) {
    cat(sprintf("WARN: simulation summary files not found, skipping combined %s figure\n", metric))
    return(invisible(NULL))
  }
  # Stack both tables with an "omics" label, then facet by it.
  rna <- fread(rna_path); rna$omics <- "RNA"
  prot <- fread(prot_path); prot$omics <- "Protein"
  combined <- rbindlist(list(rna, prot), fill = TRUE)
  mean_col <- paste0(metric, "_mean"); sd_col <- paste0(metric, "_sd")
  p <- ggplot(combined, aes(x = n_per_group, y = .data[[mean_col]], color = method)) +
    geom_line() + geom_point() +
    geom_errorbar(aes(ymin = .data[[mean_col]] - .data[[sd_col]], ymax = .data[[mean_col]] + .data[[sd_col]]), width = 0.3) +
    facet_wrap(~omics, scales = "free_x") +
    theme_bw() +
    labs(title = sprintf("Simulation: %s vs sample size (RNA and protein)", metric), x = "n per group", y = metric)
  ggsave(file.path(fig_dir, sprintf("report_sim_%s_combined.pdf", metric)), p, width = 9, height = 5)
}
for (metric in c("sensitivity", "precision", "observed_fdr", "auc")) plot_combined_metric(metric)

## ---- 2) real-data hit counts bar chart ---------------------------------------
plot_hits <- function(path, omics_label) {
  if (!file.exists(path)) return(invisible(NULL))
  dt <- fread(path)
  p <- ggplot(dt, aes(x = method, y = n_sig)) +
    geom_col() +
    theme_bw() +
    labs(title = sprintf("%s hit counts (descriptive, not accuracy)", omics_label), x = NULL, y = "# significant (padj < 0.05)")
  ggsave(file.path(fig_dir, sprintf("report_%s_hit_counts.pdf", tolower(omics_label))), p, width = 6, height = 4)
}
plot_hits(file.path(de_dir, "rna_hit_counts.csv"), "RNA")
plot_hits(file.path(de_dir, "protein_hit_counts.csv"), "Protein")

## ---- 3) RNA vs protein log2FC scatter -----------------------------------------
# One point per gene measured in both layers; red line = linear fit.
rp_path <- file.path(de_dir, "rna_vs_protein_logfc.csv")
if (file.exists(rp_path)) {
  rp <- fread(rp_path)
  p <- ggplot(rp, aes(log2FC_rna, log2FC_protein)) +
    geom_point(alpha = 0.4, size = 0.8) +
    geom_smooth(method = "lm", se = FALSE, color = "firebrick") +
    theme_bw() +
    labs(title = "RNA vs protein log2FC (consistency, not ground truth)",
         x = "RNA log2FC (KO - WT)", y = "Protein log2FC (KO - WT)")
  ggsave(file.path(fig_dir, "report_rna_vs_protein_logfc.pdf"), p, width = 6, height = 5)
}

## ---- 4) gene-level vs pathway-level Jaccard summary table/figure --------------
gvp_path <- file.path(pathway_dir, "gene_vs_pathway_jaccard.csv")
if (file.exists(gvp_path)) {
  gvp <- fread(gvp_path)
  p <- ggplot(gvp, aes(x = level, y = mean_jaccard)) +
    geom_col() +
    theme_bw() +
    labs(title = "Gene-level vs pathway-level agreement across methods", x = NULL, y = "Mean pairwise Jaccard")
  ggsave(file.path(fig_dir, "report_gene_vs_pathway_jaccard.pdf"), p, width = 5, height = 4)
}

## ---- self-checks ----------------------------------------------------------
cat("\n==== 10_figures.R self-checks ====\n")
report_figs <- list.files(fig_dir, pattern = "^report_", full.names = TRUE)
cat(sprintf("PASS: wrote %d report figure(s) to %s\n", length(report_figs), fig_dir))
if (length(report_figs) == 0) {
  cat("WARN: no report figures were produced -- check that upstream scripts (07-09) have been run.\n")
}
