# =============================================================================
# 02_rna_prep.R  --  RNA-seq quality check, gene IDs, and the shared filter
# -----------------------------------------------------------------------------
# Input comes from 02c_tximport.R (Salmon + tximport on GENCODE vM36
# transcripts, run on the UNL HCC Swan cluster). We could not use GEO's
# files because GSE264294 only deposits FPKM, not raw counts.
#
# Two count representations come out of 02c_tximport.R:
#   - data/processed/txi_deseq2.rds : tximport object (countsFromAbundance =
#     "no") with average transcript length offsets, used ONLY by DESeq2
#     (DESeqDataSetFromTximport) in 03_rna_de.R.
#   - data/raw/rna_counts.csv : lengthScaledTPM counts, used by edgeR,
#     limma-voom, and Welch (these do not need a length-offset model).
#
# The shared filterByExpr() filter is applied once to the lengthScaledTPM
# matrix, and the same kept gene set is then applied to the txi object, so
# DESeq2 sees exactly the same genes as the other 3 methods.
#
# Outputs
#   data/processed/rna_counts_filtered.csv   filtered counts (all methods)
#   data/processed/txi_deseq2_filtered.rds   filtered tximport object (DESeq2)
#   data/processed/rna_id_map.csv            Ensembl gene ID -> gene symbol
#   figures/rna_pca.pdf                      PCA of the 6 samples
#
# Run: Rscript scripts/02_rna_prep.R
# =============================================================================

## ---- settings ---------------------------------------------------------
set.seed(1)

lstpm_counts_path <- "data/raw/rna_counts.csv"
txi_path          <- "data/processed/txi_deseq2.rds"
id_symbol_path    <- "data/processed/rna_id_symbol.csv"
samples_path      <- "data/metadata/samples.csv"
filtered_out      <- "data/processed/rna_counts_filtered.csv"
txi_filtered_out  <- "data/processed/txi_deseq2_filtered.rds"
pca_fig_path      <- "figures/rna_pca.pdf"

# Explicit factor levels with WT first, so every method reports log2FC as
# KO minus WT (the same direction in every output table).
group_levels <- c("WT", "KO")

suppressPackageStartupMessages({
  library(data.table)
  library(edgeR)
  library(ggplot2)
})

## ---- load ---------------------------------------------------------------
if (!file.exists(lstpm_counts_path) || !file.exists(txi_path)) {
  stop(sprintf(
    "WARN: %s and/or %s not found. Run scripts/02c_tximport.R first.",
    lstpm_counts_path, txi_path
  ))
}
counts_dt <- fread(lstpm_counts_path)          # genes x samples (+ feature_id column)
txi <- readRDS(txi_path)                       # tximport list for DESeq2
id_symbol <- fread(id_symbol_path)  # gene_id, gene_name (from tx2gene.tsv, GENCODE vM36)
samples <- fread(samples_path)                 # one row per mouse (see data/metadata/)
samples <- samples[group %in% group_levels]

# Make sure every sample listed in samples.csv has a column in the counts.
rna_cols <- samples$rna_column
missing_cols <- setdiff(rna_cols, names(counts_dt))
if (length(missing_cols) > 0) {
  stop(sprintf("WARN: samples.csv references columns not in counts file: %s",
               paste(missing_cols, collapse = ", ")))
}

# Convert to a plain numeric matrix with gene IDs as row names, columns in
# the same order as samples.csv.
feature_ids <- counts_dt$feature_id
counts_mat <- as.matrix(counts_dt[, ..rna_cols])
rownames(counts_mat) <- feature_ids

## ---- lengthScaledTPM counts are not necessarily integers; round for filterByExpr/edgeR/Welch ----
# tximport's lengthScaledTPM output is the standard edgeR/limma input (see
# the tximport vignette), but its values can be fractional, so we round
# once here.
counts_mat <- round(counts_mat)
cat("PASS: lengthScaledTPM counts loaded and rounded to nearest integer for edgeR/limma/Welch\n")

## ---- gene symbol lookup from tx2gene (GENCODE vM36), not org.Mm.eg.db ------
# feature_id here is already an unversioned Ensembl gene ID (02c_tximport.R
# strips versions via ignoreTxVersion). We use tx2gene's own gene_name
# column directly instead of a second org.Mm.eg.db mapping, since it is
# guaranteed to match the exact GENCODE vM36 annotation used for
# quantification (avoids a second, possibly version-mismatched, mapping).
ens_ids <- feature_ids
symbol_lookup <- setNames(id_symbol$gene_name, id_symbol$gene_id)  # named vector: ID -> symbol
gene_symbol <- unname(symbol_lookup[ens_ids])                       # NA where no symbol exists

n_unmapped <- sum(is.na(gene_symbol))
cat(sprintf("Gene symbol mapping: %d/%d (%.1f%%) Ensembl IDs mapped to a symbol via tx2gene.tsv\n",
            sum(!is.na(gene_symbol)), length(gene_symbol),
            100 * sum(!is.na(gene_symbol)) / length(gene_symbol)))

id_map <- data.table(feature_id = ens_ids, gene_symbol = gene_symbol)
fwrite(id_map, "data/processed/rna_id_map.csv")

## ---- group factor ---------------------------------------------------------
group <- factor(samples$group, levels = group_levels)
# Safety check: matrix columns must be in the same order as the group labels.
stopifnot(identical(colnames(counts_mat), rna_cols))

## ---- shared filter: edgeR::filterByExpr, applied once --------------------
# filterByExpr keeps genes with enough reads in enough samples to be tested.
# Every RNA method uses this same gene set so the comparison is fair.
keep <- filterByExpr(counts_mat, group = group)
counts_filtered <- counts_mat[keep, , drop = FALSE]
cat(sprintf("filterByExpr: kept %d / %d genes\n", sum(keep), length(keep)))

filtered_dt <- data.table(feature_id = rownames(counts_filtered), counts_filtered)
fwrite(filtered_dt, filtered_out)

## ---- apply the SAME kept gene set to the txi object for DESeq2 ------------
# txi$counts/$abundance/$length are all gene x sample matrices keyed by the
# same (unversioned) gene IDs as rna_counts.csv, since both came from the
# same tximport(tx2gene=...) call family in 02c_tximport.R.
kept_genes <- rownames(counts_filtered)
stopifnot(all(kept_genes %in% rownames(txi$counts)))
txi_filtered <- list(
  abundance = txi$abundance[kept_genes, rna_cols, drop = FALSE],
  counts    = txi$counts[kept_genes, rna_cols, drop = FALSE],
  length    = txi$length[kept_genes, rna_cols, drop = FALSE],
  countsFromAbundance = txi$countsFromAbundance
)
saveRDS(txi_filtered, txi_filtered_out)

## ---- PCA self-check -------------------------------------------------------
# log-CPM normalizes for library size; prcomp needs samples as rows, so we
# transpose. scale. = TRUE gives every gene equal weight.
log_cpm <- cpm(counts_filtered, log = TRUE)
pca <- prcomp(t(log_cpm), scale. = TRUE)
pca_df <- data.frame(pca$x[, 1:2], group = group, sample = colnames(counts_filtered))

p <- ggplot(pca_df, aes(PC1, PC2, color = group, label = sample)) +
  geom_point(size = 3) +
  ggrepel::geom_text_repel() +
  theme_bw() +
  labs(title = "RNA PCA (log-CPM, filtered genes)")
ggsave(pca_fig_path, p, width = 6, height = 5)

# Check if groups separate on PC1 or PC2 (simple heuristic: group means on
# PC1/PC2 differ by more than within-group SD).
pc1_sep <- abs(diff(tapply(pca_df$PC1, pca_df$group, mean))) >
  mean(tapply(pca_df$PC1, pca_df$group, sd), na.rm = TRUE)
pc2_sep <- abs(diff(tapply(pca_df$PC2, pca_df$group, mean))) >
  mean(tapply(pca_df$PC2, pca_df$group, sd), na.rm = TRUE)

## ---- self-checks ----------------------------------------------------------
cat("\n==== 02_rna_prep.R self-checks ====\n")
n_per_group <- table(group)
cat(sprintf("%s: sample counts per group are 3 and 3 (got %s)\n",
            if (all(n_per_group == 3)) "PASS" else "WARN",
            paste(names(n_per_group), n_per_group, collapse = ", ")))
cat(sprintf("%s: gene symbol mapping rate %.1f%% (WARN if < 80%%)\n",
            if (100 * sum(!is.na(gene_symbol)) / length(gene_symbol) >= 80) "PASS" else "WARN",
            100 * sum(!is.na(gene_symbol)) / length(gene_symbol)))
cat(sprintf("%s: PCA separates KO/WT on PC1 or PC2\n", if (pc1_sep || pc2_sep) "PASS" else "WARN"))
cat(sprintf("PASS: wrote filtered count matrix to %s (%d genes)\n", filtered_out, nrow(filtered_dt)))
cat(sprintf("PASS: wrote filtered txi object to %s (%d genes)\n", txi_filtered_out, length(kept_genes)))
cat(sprintf("PASS: wrote id map to data/processed/rna_id_map.csv\n"))
cat(sprintf("PASS: wrote PCA figure to %s\n", pca_fig_path))
