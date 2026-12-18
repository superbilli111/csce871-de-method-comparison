# =============================================================================
# 03_rna_de.R  --  run the 4 RNA-seq differential expression (DE) methods
# -----------------------------------------------------------------------------
# Methods (all on the same filtered genes from 02_rna_prep.R):
#   1. DESeq2         negative binomial GLM, Wald test
#   2. edgeR QL       negative binomial GLM, quasi-likelihood F-test
#   3. limma-voom     linear model on log-CPM with precision weights
#   4. Welch t-test   on log2(CPM + 1), Benjamini-Hochberg (BH) correction
#
# To keep the comparison fair, every method uses the same genes, the same
# group order (log2FC = KO - WT), BH-adjusted p-values, and writes a table
# with the same columns:
#   feature_id, gene_symbol, log2FC, stat, pvalue, padj, method, omics
#
# Outputs
#   results/de/rna_<method>.csv                  one table per method
#   results/de/rna_<method>_with_strict_sig.csv  + sig_strict column
#                                                (padj < 0.05 and |log2FC| >= 1)
#   figures/rna_<method>_volcano.pdf, figures/rna_<method>_pvalue_hist.pdf
#
# Run: Rscript scripts/03_rna_de.R
# =============================================================================

## ---- settings ---------------------------------------------------------
set.seed(1)

filtered_counts_path <- "data/processed/rna_counts_filtered.csv"
txi_filtered_path    <- "data/processed/txi_deseq2_filtered.rds"
id_map_path          <- "data/processed/rna_id_map.csv"
samples_path         <- "data/metadata/samples.csv"
de_dir               <- "results/de"
fig_dir              <- "figures"

group_levels <- c("WT", "KO")  # WT first; log2FC = KO - WT
padj_cutoff  <- 0.05           # significance cutoff used everywhere
lfc_cutoff   <- 1              # |log2FC| >= 1 means at least a 2-fold change

suppressPackageStartupMessages({
  library(data.table)
  library(DESeq2)
  library(edgeR)
  library(limma)
  library(apeglm)
  library(ggplot2)
  library(ggrepel)
})

if (!dir.exists(de_dir)) dir.create(de_dir, recursive = TRUE)

## ---- load -----------------------------------------------------------------
counts_dt <- fread(filtered_counts_path)
id_map <- fread(id_map_path)
samples <- fread(samples_path)
samples <- samples[group %in% group_levels]

# Numeric count matrix: genes as rows, samples as columns.
feature_ids <- counts_dt$feature_id
counts_mat <- as.matrix(counts_dt[, -1, with = FALSE])
rownames(counts_mat) <- feature_ids

# Put columns in samples.csv order so they line up with `group` below.
rna_cols <- samples$rna_column
stopifnot(all(rna_cols %in% colnames(counts_mat)))
counts_mat <- counts_mat[, rna_cols, drop = FALSE]

# Design matrix for ~group: column 1 = intercept (WT), column 2 = KO effect.
group <- factor(samples$group, levels = group_levels)
design <- model.matrix(~group)

# Named vector used to add gene symbols to every result table.
symbol_lookup <- setNames(id_map$gene_symbol, id_map$feature_id)

## ---- same volcano plot function for every method --------------------------
# Same axes, colors and cutoffs for every method, so the plots can be
# compared side by side. Red points pass padj < 0.05 and |log2FC| >= 1.
plot_volcano <- function(de_table, method_name, out_path) {
  de_table$sig <- with(de_table, !is.na(padj) & padj < padj_cutoff & abs(log2FC) >= lfc_cutoff)
  p <- ggplot(de_table, aes(log2FC, -log10(pvalue), color = sig)) +
    geom_point(alpha = 0.5, size = 0.8) +
    scale_color_manual(values = c("FALSE" = "grey70", "TRUE" = "firebrick")) +
    geom_vline(xintercept = c(-lfc_cutoff, lfc_cutoff), linetype = "dashed") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
    coord_cartesian(xlim = c(-8, 8), ylim = c(0, 15)) +
    theme_bw() +
    labs(title = sprintf("RNA: %s", method_name), x = "log2FC (KO - WT)", y = "-log10(p)")
  ggsave(out_path, p, width = 6, height = 5)
}

## ---- shared result-table builder ------------------------------------------
# Every method's output is put into this one format.
make_table <- function(feature_id, log2FC, stat, pvalue, padj, method) {
  data.table(
    feature_id = feature_id,
    gene_symbol = unname(symbol_lookup[feature_id]),
    log2FC = log2FC,
    stat = stat,
    pvalue = pvalue,
    padj = padj,
    method = method,
    omics = "rna"
  )
}

# Checks a result table (right columns, same genes) and saves a p-value
# histogram. A healthy histogram is flat with a peak near 0; a pile-up near
# 1 suggests a badly calibrated test.
check_table <- function(tbl, method_name) {
  required_cols <- c("feature_id", "gene_symbol", "log2FC", "stat", "pvalue", "padj", "method", "omics")
  ok_cols <- all(required_cols %in% names(tbl))
  ok_features <- setequal(tbl$feature_id, rownames(counts_mat))
  cat(sprintf("%s: %s has all required columns\n", if (ok_cols) "PASS" else "WARN", method_name))
  cat(sprintf("%s: %s covers the same feature set as the shared filter\n",
              if (ok_features) "PASS" else "WARN", method_name))
  # p-value histogram check (diagnostic plot saved to figures/, same binning
  # and labels for every method so plots are directly comparable)
  hist_counts <- hist(tbl$pvalue, breaks = 20, plot = FALSE)$counts
  # "U-shaped" = last bin (p near 1) holds more than twice the average bin.
  u_shaped <- hist_counts[1] > 0 && hist_counts[length(hist_counts)] > mean(hist_counts) * 2
  cat(sprintf("%s: %s p-value histogram not obviously U-shaped/piled near 1\n",
              if (!u_shaped) "PASS" else "WARN", method_name))
  p_hist <- ggplot(tbl, aes(x = pvalue)) +
    geom_histogram(breaks = seq(0, 1, by = 0.05), fill = "steelblue", color = "white") +
    theme_bw() +
    labs(title = sprintf("RNA: %s p-value histogram", method_name), x = "p-value", y = "count")
  ggsave(file.path(fig_dir, sprintf("rna_%s_pvalue_hist.pdf", method_name)), p_hist, width = 5, height = 4)
}

## ================= 1) DESeq2 =================================================
# Uses the length-aware tximport object (countsFromAbundance = "no") saved
# by 02_rna_prep.R, restricted to the same shared filterByExpr() gene set
# as the other 3 methods -- NOT the lengthScaledTPM matrix, so DESeq2 gets
# the avgTxLength offsets it expects (tximport/DESeq2 vignette).
txi_filtered <- readRDS(txi_filtered_path)
stopifnot(identical(colnames(txi_filtered$counts), rna_cols))
dds <- DESeqDataSetFromTximport(txi_filtered, colData = DataFrame(group = group), design = ~group)
dds <- DESeq(dds)  # size factors, dispersions, GLM fit and Wald test
# independentFiltering = FALSE: DESeq2 would otherwise drop low-count genes
# from the BH correction, which would make its tested gene set differ from
# the other methods.
res_deseq2 <- results(dds, contrast = c("group", "KO", "WT"), independentFiltering = FALSE)
# Genes with a p-value but padj = NA were flagged by Cook's distance as
# being driven by a single outlier sample.
n_na_cooks <- sum(is.na(res_deseq2$padj) & !is.na(res_deseq2$pvalue))
cat(sprintf("DESeq2: %d genes have padj = NA due to Cook's outlier flagging (independentFiltering off)\n", n_na_cooks))

# lfcShrink for plotting/ranking ONLY; unshrunken log2FC goes in the table.
res_shrunk <- tryCatch(
  lfcShrink(dds, coef = paste0("group", group_levels[2]), type = "apeglm"),
  error = function(e) { cat(sprintf("WARN: lfcShrink failed: %s\n", conditionMessage(e))); NULL }
)

deseq2_tbl <- make_table(
  feature_id = rownames(res_deseq2),
  log2FC = res_deseq2$log2FoldChange,
  stat = res_deseq2$stat,
  pvalue = res_deseq2$pvalue,
  padj = res_deseq2$padj,
  method = "DESeq2"
)
fwrite(deseq2_tbl, file.path(de_dir, "rna_DESeq2.csv"))
plot_volcano(deseq2_tbl, "DESeq2", file.path(fig_dir, "rna_DESeq2_volcano.pdf"))
check_table(deseq2_tbl, "DESeq2")

## ================= 2) edgeR (quasi-likelihood) ===============================
dge <- DGEList(counts = counts_mat, group = group)
dge <- normLibSizes(dge)  # TMM
dge <- estimateDisp(dge, design)          # gene-wise dispersions, shrunk toward a trend
fit <- glmQLFit(dge, design)              # quasi-likelihood negative binomial GLM
qlf <- glmQLFTest(fit, coef = 2)  # group effect (KO vs WT given design ~group)
tt <- topTags(qlf, n = Inf, sort.by = "none")$table  # all genes, original order, BH FDR

edger_tbl <- make_table(
  feature_id = rownames(tt),
  log2FC = tt$logFC,
  stat = tt$F,          # NOTE: F is unsigned (always >= 0); see 14_report_fixes.R
  pvalue = tt$PValue,
  padj = tt$FDR,
  method = "edgeR_QL"
)
fwrite(edger_tbl, file.path(de_dir, "rna_edgeR_QL.csv"))
plot_volcano(edger_tbl, "edgeR (QL)", file.path(fig_dir, "rna_edgeR_QL_volcano.pdf"))
check_table(edger_tbl, "edgeR_QL")

## ================= 3) limma-voom ==============================================
dge_voom <- DGEList(counts = counts_mat, group = group)
dge_voom <- normLibSizes(dge_voom)  # TMM factors feed into voom
v <- voom(dge_voom, design)         # log-CPM + a precision weight per observation
fit_voom <- lmFit(v, design)        # weighted linear model per gene
fit_voom <- eBayes(fit_voom)        # moderated t: borrows variance info across genes
tt_voom <- topTable(fit_voom, coef = 2, number = Inf, sort.by = "none")

voom_tbl <- make_table(
  feature_id = rownames(tt_voom),
  log2FC = tt_voom$logFC,
  stat = tt_voom$t,
  pvalue = tt_voom$P.Value,
  padj = tt_voom$adj.P.Val,
  method = "limma_voom"
)
fwrite(voom_tbl, file.path(de_dir, "rna_limma_voom.csv"))
plot_volcano(voom_tbl, "limma-voom", file.path(fig_dir, "rna_limma_voom_volcano.pdf"))
check_table(voom_tbl, "limma_voom")

## ================= 4) log2(CPM+1) Welch t-test + BH ===========================
# The simplest baseline: an ordinary two-sample t-test per gene, using only
# that gene's own 6 values (no information shared across genes).
dge_cpm <- DGEList(counts = counts_mat, group = group)
dge_cpm <- normLibSizes(dge_cpm)  # TMM-normalized library sizes
log_cpm <- cpm(dge_cpm, log = TRUE, prior.count = 1)  # log2(CPM + prior)

is_ko <- group == "KO"
is_wt <- group == "WT"

# apply(..., 1, ...) runs the function on every row (gene). A gene with
# zero variance makes t.test() error, so it returns NA instead.
welch_res <- apply(log_cpm, 1, function(x) {
  tt <- tryCatch(t.test(x[is_ko], x[is_wt], var.equal = FALSE), error = function(e) NULL)
  if (is.null(tt)) return(c(log2FC = NA_real_, stat = NA_real_, pvalue = NA_real_))
  c(log2FC = mean(x[is_ko]) - mean(x[is_wt]),  # mean of logs, KO - WT
    stat = unname(tt$statistic),
    pvalue = tt$p.value)
})
welch_res <- t(welch_res)  # apply() returns genes as columns; flip to rows
welch_padj <- p.adjust(welch_res[, "pvalue"], method = "BH")

welch_tbl <- make_table(
  feature_id = rownames(log_cpm),
  log2FC = welch_res[, "log2FC"],
  stat = welch_res[, "stat"],
  pvalue = welch_res[, "pvalue"],
  padj = welch_padj,
  method = "Welch_t"
)
fwrite(welch_tbl, file.path(de_dir, "rna_Welch_t.csv"))
plot_volcano(welch_tbl, "log2CPM Welch t-test", file.path(fig_dir, "rna_Welch_t_volcano.pdf"))
check_table(welch_tbl, "Welch_t")
cat(sprintf("Welch t-test: %d genes significant at padj < %.2f (expect very few at n=3, not a bug)\n",
            sum(welch_padj < padj_cutoff, na.rm = TRUE), padj_cutoff))

## ---- direction check (Lcn2) -------------------------------------------------
# Lcn2 is a well-known colitis marker that should be UP in IL-10 KO mice.
# A negative log2FC here would mean the group labels are flipped somewhere.
cat("\n==== Direction check (Lcn2) ====\n")
all_tables <- list(DESeq2 = deseq2_tbl, edgeR_QL = edger_tbl, limma_voom = voom_tbl, Welch_t = welch_tbl)
for (m in names(all_tables)) {
  tbl <- all_tables[[m]]
  lcn2_row <- tbl[gene_symbol == "Lcn2"]
  if (nrow(lcn2_row) == 0) {
    cat(sprintf("WARN: Lcn2 not found in %s results (may have been filtered out)\n", m))
  } else {
    lfc <- lcn2_row$log2FC[1]
    cat(sprintf("%s: %s Lcn2 log2FC = %.2f (expect > 0 in KO)\n",
                if (!is.na(lfc) && lfc > 0) "PASS" else "WARN", m, lfc))
  }
}

## ---- reference table: padj < 0.05 & |log2FC| >= 1 --------------------------
# Adds a TRUE/FALSE column for the stricter cutoff and saves a second copy.
for (m in names(all_tables)) {
  tbl <- all_tables[[m]]
  tbl$sig_strict <- !is.na(tbl$padj) & tbl$padj < padj_cutoff & abs(tbl$log2FC) >= lfc_cutoff
  all_tables[[m]] <- tbl  # tbl$sig_strict <- ... copies the data.table, so
                          # write the modified copy back into the list
  fwrite(tbl, file.path(de_dir, sprintf("rna_%s_with_strict_sig.csv", m)))
}

## ---- self-checks ----------------------------------------------------------
cat("\n==== 03_rna_de.R self-checks ====\n")
for (m in names(all_tables)) {
  n_sig <- sum(all_tables[[m]]$padj < padj_cutoff, na.rm = TRUE)
  n_sig_strict <- sum(all_tables[[m]]$sig_strict, na.rm = TRUE)
  cat(sprintf("PASS: %s wrote %d rows, %d significant at padj < %.2f (%d also pass |log2FC| >= %.1f)\n",
              m, nrow(all_tables[[m]]), n_sig, padj_cutoff, n_sig_strict, lfc_cutoff))
}
cat(sprintf("PASS: all 4 RNA DE tables written to %s\n", de_dir))

## ---- hit-count sanity check vs paper's 635 DEGs (descriptive only) -----------
# Li et al. 2025 (Sci Data, DOI 10.1038/s41597-025-05212-4) reports 635 DEGs
# for this same IL10-KO vs WT colon cohort. Our pipeline, filters and
# thresholds differ from the paper's, so an exact match is not expected.
# This is only a rough sanity check: the number of hits says nothing about
# which method is most accurate (that is measured in 07, 11, 12 and 14).
paper_deg_count <- 635
our_deseq2_hits <- sum(deseq2_tbl$padj < padj_cutoff, na.rm = TRUE)
cat(sprintf("\n==== DESeq2 hit count vs paper (Li et al. 2025) ====\nOur DESeq2: %d genes significant at padj < %.2f\nPaper:      %d DEGs\nRatio:      %.2fx\n",
            our_deseq2_hits, padj_cutoff, paper_deg_count, our_deseq2_hits / paper_deg_count))
