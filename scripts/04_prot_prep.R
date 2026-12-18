# =============================================================================
# 04_prot_prep.R  --  clean the MaxQuant protein table and apply the filter
# -----------------------------------------------------------------------------
# Input: data/raw/proteinGroups.txt (downloaded by hand from PXD051806 /
#        iProX IPX0008667000, file "Database_search_result.rar").
#
# Steps
#   1. Remove reverse (decoy), potential contaminant and site-only hits.
#   2. Pick the 6 "LFQ intensity" columns using samples.csv.
#   3. Treat 0 as missing and log2-transform.
#   4. Median-center samples only if their medians differ by > 0.5.
#   5. Keep proteins with >= 2 of 3 valid values in BOTH groups.
#   6. Save the matrix + peptide counts (needed by DEqMS) and a PCA plot.
#
# No missing values are imputed here.
#
# Outputs
#   data/processed/protein_lfq_filtered.csv  log2 LFQ + razor_unique_peptides
#   data/processed/protein_id_map.csv        protein ID -> gene symbol
#   figures/protein_pca.pdf
#
# Run: Rscript scripts/04_prot_prep.R
# =============================================================================

## ---- settings ---------------------------------------------------------
set.seed(1)

protein_groups_path <- "data/raw/proteinGroups.txt"
samples_path        <- "data/metadata/samples.csv"
filtered_out         <- "data/processed/protein_lfq_filtered.csv"
id_map_out           <- "data/processed/protein_id_map.csv"
pca_fig_path         <- "figures/protein_pca.pdf"

group_levels <- c("WT", "KO")
min_valid_per_group <- 2  # of 3; the same protein set is used by all 4 methods

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggrepel)
  library(matrixStats)
})

if (!file.exists(protein_groups_path)) {
  stop(sprintf(
    "WARN: %s not found. Download 'Database_search_result.rar' from PXD051806 / iProX IPX0008667000, extract it, and place proteinGroups.txt in data/raw/.",
    protein_groups_path
  ))
}

## ---- load and clean --------------------------------------------------------
pg <- fread(protein_groups_path)

# MaxQuant marks unwanted rows with "+" in these three columns:
#   Reverse                  decoy hits used to estimate FDR
#   Potential contaminant    keratins, trypsin, etc.
#   Only identified by site  only found through a modified peptide
n_before <- nrow(pg)
flag_cols <- intersect(c("Reverse", "Potential contaminant", "Only identified by site"), names(pg))
if (length(flag_cols) < 3) {
  cat(sprintf("WARN: expected 3 flag columns (Reverse, Potential contaminant, Only identified by site), found: %s\n",
              paste(flag_cols, collapse = ", ")))
}
# TRUE for a row flagged in ANY of the columns (Reduce combines them with OR).
drop_mask <- Reduce(`|`, lapply(flag_cols, function(cn) pg[[cn]] == "+"))
pg <- pg[!drop_mask]
cat(sprintf("Dropped %d / %d rows flagged Reverse/contaminant/site-only\n", sum(drop_mask), n_before))

## ---- samples / LFQ columns --------------------------------------------------
samples <- fread(samples_path)
samples <- samples[group %in% group_levels]
group <- factor(samples$group, levels = group_levels)

# Print the LFQ column names so the sample mapping can be checked by eye.
lfq_cols_all <- grep("^LFQ intensity ", names(pg), value = TRUE)
cat("Available LFQ columns in proteinGroups.txt:\n")
print(lfq_cols_all)
cat("\nSamples are matched to these columns using the protein_lfq_label column of samples.csv.\n")

# samples.csv's "protein_lfq_label" column holds the exact short label used
# in proteinGroups.txt's "LFQ intensity <label>" columns (e.g. "WT-1",
# "IL10-1"), taken from the MaxQuant proteinGroups.txt headers printed above.
if (!"protein_lfq_label" %in% names(samples)) {
  stop("WARN: samples.csv is missing a 'protein_lfq_label' column mapping sample_id -> the LFQ intensity column suffix in proteinGroups.txt.")
}
lfq_target_cols <- paste0("LFQ intensity ", samples$protein_lfq_label)
missing_lfq <- setdiff(lfq_target_cols, lfq_cols_all)
if (length(missing_lfq) > 0) {
  stop(sprintf(
    "WARN: could not match samples.csv protein_lfq_label to LFQ columns. Missing: %s\nUpdate data/metadata/samples.csv and/or this script's column-matching logic to the real column names printed above, then re-run.",
    paste(missing_lfq, collapse = ", ")
  ))
}

# Protein x sample intensity matrix, renamed to our sample IDs (WT_rep1, ...).
lfq_mat <- as.matrix(pg[, ..lfq_target_cols])
colnames(lfq_mat) <- samples$sample_id
storage.mode(lfq_mat) <- "numeric"

## ---- protein -> gene mapping -------------------------------------------------
# A protein group can list several IDs/genes separated by ";". We keep the
# first one (the leading protein of the group).
first_id <- function(x) sub(";.*", "", x)
majority_ids <- if ("Majority protein IDs" %in% names(pg)) pg[["Majority protein IDs"]] else pg[["Protein IDs"]]
gene_names   <- if ("Gene names" %in% names(pg)) pg[["Gene names"]] else rep(NA_character_, nrow(pg))

protein_id  <- first_id(majority_ids)
gene_symbol <- first_id(gene_names)
n_multi_gene <- sum(grepl(";", gene_names) & gene_names != "")
cat(sprintf("%d protein groups map to multiple genes (took first entry of 'Gene names')\n", n_multi_gene))

feature_id <- protein_id  # feature_id = protein group ID (the key column in every 05_prot_de.R table)

## ---- zeros -> NA, then log2 -------------------------------------------------
# MaxQuant writes 0 when a protein was not quantified in a sample; that is
# "missing", not "zero abundance", so it becomes NA before taking logs.
lfq_mat[lfq_mat == 0] <- NA
log2_lfq <- log2(lfq_mat)

## ---- median check / normalization -------------------------------------------
# MaxLFQ values are already normalized, so we only re-center if the sample
# medians are clearly different.
col_medians <- colMedians(log2_lfq, na.rm = TRUE)
cat("Column medians of log2(LFQ):\n")
print(col_medians)
median_range <- max(col_medians) - min(col_medians)
needs_centering <- median_range > 0.5  # arbitrary but documented threshold
if (needs_centering) {
  cat(sprintf("WARN: sample medians differ by %.2f log2 units -- median-centering log2 values\n", median_range))
  # Shift each column so all sample medians equal the average median.
  log2_lfq <- sweep(log2_lfq, 2, col_medians - mean(col_medians), FUN = "-")
} else {
  cat("PASS: sample medians are close enough, no median-centering applied\n")
}

## ---- shared filter: >= 2 of 3 valid values per group ------------------------
# Count non-missing values per protein within each group.
n_valid_ko <- rowSums(!is.na(log2_lfq[, samples$sample_id[group == "KO"], drop = FALSE]))
n_valid_wt <- rowSums(!is.na(log2_lfq[, samples$sample_id[group == "WT"], drop = FALSE]))
keep <- n_valid_ko >= min_valid_per_group & n_valid_wt >= min_valid_per_group
cat(sprintf("Shared filter (>= %d/3 valid per group): kept %d / %d protein groups\n",
            min_valid_per_group, sum(keep), length(keep)))

log2_lfq_filtered <- log2_lfq[keep, , drop = FALSE]
feature_id_filtered <- feature_id[keep]
gene_symbol_filtered <- gene_symbol[keep]

# Peptide counts for DEqMS (05_prot_de.R): Razor + unique peptides
if ("Razor + unique peptides" %in% names(pg)) {
  peptide_counts <- pg[["Razor + unique peptides"]][keep]
} else {
  cat("WARN: 'Razor + unique peptides' column not found; DEqMS will not have its covariate.\n")
  peptide_counts <- rep(NA_integer_, sum(keep))
}

filtered_dt <- data.table(feature_id = feature_id_filtered, log2_lfq_filtered,
                           razor_unique_peptides = peptide_counts)
fwrite(filtered_dt, filtered_out)

id_map_dt <- data.table(feature_id = feature_id_filtered, gene_symbol = gene_symbol_filtered)
fwrite(id_map_dt, id_map_out)

## ---- PCA self-check -------------------------------------------------------
# PCA cannot handle NA, so only proteins measured in all 6 samples are used.
complete_rows <- complete.cases(log2_lfq_filtered)
pca <- prcomp(t(log2_lfq_filtered[complete_rows, , drop = FALSE]), scale. = TRUE)
pca_df <- data.frame(pca$x[, 1:2], group = group, sample = samples$sample_id)

p <- ggplot(pca_df, aes(PC1, PC2, color = group, label = sample)) +
  geom_point(size = 3) +
  ggrepel::geom_text_repel() +
  theme_bw() +
  labs(title = "Protein PCA (log2 LFQ, complete-case filtered proteins)")
ggsave(pca_fig_path, p, width = 6, height = 5)

# Same separation heuristic as 02_rna_prep.R: group means differ by more
# than the average within-group SD on PC1 or PC2.
pc1_sep <- abs(diff(tapply(pca_df$PC1, pca_df$group, mean))) >
  mean(tapply(pca_df$PC1, pca_df$group, sd), na.rm = TRUE)
pc2_sep <- abs(diff(tapply(pca_df$PC2, pca_df$group, mean))) >
  mean(tapply(pca_df$PC2, pca_df$group, sd), na.rm = TRUE)

## ---- self-checks ----------------------------------------------------------
cat("\n==== 04_prot_prep.R self-checks ====\n")
n_per_group <- table(group)
cat(sprintf("%s: sample counts per group are 3 and 3 (got %s)\n",
            if (all(n_per_group == 3)) "PASS" else "WARN",
            paste(names(n_per_group), n_per_group, collapse = ", ")))
cat(sprintf("%s: PCA separates KO/WT on PC1 or PC2\n", if (pc1_sep || pc2_sep) "PASS" else "WARN"))
cat(sprintf("PASS: wrote filtered log2 LFQ matrix to %s (%d proteins)\n", filtered_out, nrow(filtered_dt)))
cat(sprintf("PASS: wrote protein id map to %s\n", id_map_out))
cat(sprintf("PASS: wrote PCA figure to %s\n", pca_fig_path))
cat(sprintf("%s: peptide counts available for DEqMS\n", if (!all(is.na(peptide_counts))) "PASS" else "WARN"))
