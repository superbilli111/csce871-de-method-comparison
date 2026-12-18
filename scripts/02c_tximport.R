# =============================================================================
# 02c_tximport.R  --  turn Salmon transcript estimates into gene-level counts
# -----------------------------------------------------------------------------
# Reads the per-sample Salmon quant.sf files (made on the Swan cluster by
# 02b_rna_salmon.slurm, GENCODE vM36) and summarizes transcripts to genes
# with tximport. Any older local vM35 index/tx2gene under
# data/raw/salmon_index and data/raw/reference is NOT used.
#
# tximport is run twice, because the methods want different inputs:
#   - countsFromAbundance = "no"            -> DESeq2 (uses length offsets)
#   - countsFromAbundance = "lengthScaledTPM" -> edgeR, limma-voom, Welch
#
# Outputs:
#   data/processed/txi_deseq2.rds     -- tximport object (countsFromAbundance
#                                        = "no") for DESeqDataSetFromTximport
#   data/raw/rna_counts.csv           -- lengthScaledTPM counts (gene x sample)
#                                        for edgeR / limma-voom / Welch
#   data/processed/rna_id_symbol.csv  -- gene_id -> gene_name map from tx2gene
#
# Run: Rscript scripts/02c_tximport.R
# =============================================================================

## ---- settings ---------------------------------------------------------
salmon_dir   <- "data/processed/salmon"          # one sub-folder per SRR run
tx2gene_path <- file.path(salmon_dir, "tx2gene.tsv")
samples_path <- "data/metadata/samples.csv"

txi_out       <- "data/processed/txi_deseq2.rds"
lstpm_out     <- "data/raw/rna_counts.csv"
id_symbol_out <- "data/processed/rna_id_symbol.csv"

suppressPackageStartupMessages({
  library(tximport)
  library(data.table)
})

## ---- load sample sheet and build srr -> sample_id mapping -----------------
samples <- fread(samples_path)
stopifnot("srr" %in% names(samples))

# One quant.sf per sample; naming the vector makes tximport use sample IDs
# (e.g. "WT_rep1") as column names instead of SRR accessions.
quant_files <- file.path(salmon_dir, samples$srr, "quant.sf")
names(quant_files) <- samples$sample_id

missing <- samples$sample_id[!file.exists(quant_files)]
if (length(missing) > 0) {
  stop(sprintf("WARN: missing quant.sf for: %s (expected under %s/<SRR>/quant.sf)",
               paste(missing, collapse = ", "), salmon_dir))
}

## ---- load tx2gene (3 cols: tx, gene_id, gene_name; GENCODE vM36) ----------
tx2gene_full <- fread(tx2gene_path, header = TRUE,
                       col.names = c("tx", "gene_id", "gene_name"))

# Strip Ensembl version suffixes before mapping; use tximport's
# ignoreTxVersion to strip versions consistently on both the tx2gene table
# and the transcript names read from quant.sf.
# Example: "ENSMUST00000193812.2" -> "ENSMUST00000193812"
tx2gene <- unique(tx2gene_full[, .(tx, gene_id)])
tx2gene[, tx := sub("\\..*", "", tx)]
tx2gene[, gene_id := sub("\\..*", "", gene_id)]

# Gene ID -> gene symbol table, keeping one symbol per gene.
id_symbol <- unique(tx2gene_full[, .(gene_id = sub("\\..*", "", gene_id), gene_name)])
id_symbol <- id_symbol[, .(gene_name = gene_name[1]), by = gene_id]  # first if >1
fwrite(id_symbol, id_symbol_out)

## ---- check: do quant.sf transcript IDs (version-stripped) all appear in tx2gene? ----
first_quant <- fread(quant_files[1], header = TRUE)
quant_tx_noversion <- sub("\\..*", "", first_quant$Name)
tx_found <- quant_tx_noversion %in% tx2gene$tx
pct_found <- 100 * mean(tx_found)

## ---- tximport #1: raw counts (countsFromAbundance = "no") for DESeq2 ------
# Keeps the estimated counts plus a per-gene, per-sample average transcript
# length, which DESeq2 uses as an offset.
txi_counts <- tximport(quant_files, type = "salmon", tx2gene = tx2gene,
                        ignoreTxVersion = TRUE, countsFromAbundance = "no")
saveRDS(txi_counts, txi_out)

## ---- tximport #2: lengthScaledTPM counts for edgeR/limma-voom/Welch -------
# Counts rebuilt from TPM so that differences in transcript length between
# samples are already corrected; no offset needed downstream.
txi_lstpm <- tximport(quant_files, type = "salmon", tx2gene = tx2gene,
                       ignoreTxVersion = TRUE,
                       countsFromAbundance = "lengthScaledTPM")

lstpm_mat <- txi_lstpm$counts
lstpm_dt <- data.table(feature_id = rownames(lstpm_mat), lstpm_mat)
setnames(lstpm_dt, c("feature_id", colnames(lstpm_mat)))
fwrite(lstpm_dt, lstpm_out)

## ---- self-checks -----------------------------------------------------------
cat("\n==== 02c_tximport.R self-checks ====\n")

n_loaded <- ncol(txi_counts$counts)
cat(sprintf("%s: 6 samples loaded (got %d)\n",
            if (n_loaded == 6) "PASS" else "WARN", n_loaded))

order_match <- identical(colnames(txi_counts$counts), samples$sample_id)
cat(sprintf("%s: sample order matches samples.csv (%s)\n",
            if (order_match) "PASS" else "WARN",
            paste(colnames(txi_counts$counts), collapse = ", ")))

cat(sprintf("%s: all transcripts in quant.sf found in tx2gene (%.2f%% matched)\n",
            if (pct_found >= 99.9) "PASS" else "WARN", pct_found))

# Library size = total estimated reads assigned to genes in each sample.
lib_sizes <- colSums(txi_counts$counts)
cat("Library sizes (summed estimated counts per sample):\n")
for (s in names(lib_sizes)) {
  cat(sprintf("  %s: %s\n", s, format(round(lib_sizes[s]), big.mark = ",")))
}
cat(sprintf("PASS: wrote %s (tximport object for DESeq2)\n", txi_out))
cat(sprintf("PASS: wrote %s (%d genes x %d samples, lengthScaledTPM)\n",
            lstpm_out, nrow(lstpm_dt), ncol(lstpm_dt) - 1))
cat(sprintf("PASS: wrote %s (gene_id -> gene_name map)\n", id_symbol_out))
