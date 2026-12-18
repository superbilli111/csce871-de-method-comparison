# =============================================================================
# 05_prot_de.R  --  run the 4 proteomics differential expression methods
# -----------------------------------------------------------------------------
# Methods
#   1. limma         moderated t-test on log2 LFQ intensities
#   2. DEqMS         limma + a variance prior that depends on peptide count
#                    (proteins seen with more peptides have more reliable
#                    intensities)
#   3. Welch t-test  per-protein t-test, BH correction
#   4. MSstats       starts from peptide-level evidence.txt, does its own
#                    summarization and imputes censored (missing) values
#
# limma, DEqMS and Welch use the same filtered matrix from 04_prot_prep.R.
# MSstats does its own feature-level processing from the raw evidence.txt,
# so after running it we report the intersection of proteins tested by
# every method. Same columns, thresholds and factor levels as the RNA side.
#
# Outputs: results/de/protein_<method>.csv (+ _with_strict_sig.csv) and
#          figures/protein_<method>_volcano.pdf
#
# Run: Rscript scripts/05_prot_de.R
# =============================================================================

## ---- settings ---------------------------------------------------------
set.seed(1)

filtered_path   <- "data/processed/protein_lfq_filtered.csv"
id_map_path     <- "data/processed/protein_id_map.csv"
samples_path    <- "data/metadata/samples.csv"
protein_groups_path <- "data/raw/proteinGroups.txt"
evidence_path       <- "data/raw/evidence.txt"
de_dir          <- "results/de"
fig_dir         <- "figures"

group_levels <- c("WT", "KO")  # WT first; log2FC = KO - WT
padj_cutoff  <- 0.05
lfc_cutoff   <- 1

suppressPackageStartupMessages({
  library(data.table)
  library(limma)
  library(DEqMS)
  library(ggplot2)
})

if (!dir.exists(de_dir)) dir.create(de_dir, recursive = TRUE)

if (!file.exists(filtered_path)) {
  stop(sprintf("WARN: %s not found. Run scripts/04_prot_prep.R first.", filtered_path))
}

## ---- load -------------------------------------------------------------------
filtered_dt <- fread(filtered_path)
id_map <- fread(id_map_path)
samples <- fread(samples_path)
samples <- samples[group %in% group_levels]
group <- factor(samples$group, levels = group_levels)
design <- model.matrix(~group)  # column 2 = KO vs WT effect

feature_id <- filtered_dt$feature_id
peptide_counts <- filtered_dt$razor_unique_peptides  # DEqMS covariate
log2_mat <- as.matrix(filtered_dt[, samples$sample_id, with = FALSE])
rownames(log2_mat) <- feature_id

symbol_lookup <- setNames(id_map$gene_symbol, id_map$feature_id)

# Same volcano plot as 03_rna_de.R, titled "Protein".
plot_volcano <- function(de_table, method_name, out_path) {
  de_table$sig <- with(de_table, !is.na(padj) & padj < padj_cutoff & abs(log2FC) >= lfc_cutoff)
  p <- ggplot(de_table, aes(log2FC, -log10(pvalue), color = sig)) +
    geom_point(alpha = 0.5, size = 0.8) +
    scale_color_manual(values = c("FALSE" = "grey70", "TRUE" = "firebrick")) +
    geom_vline(xintercept = c(-lfc_cutoff, lfc_cutoff), linetype = "dashed") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
    coord_cartesian(xlim = c(-8, 8), ylim = c(0, 15)) +
    theme_bw() +
    labs(title = sprintf("Protein: %s", method_name), x = "log2FC (KO - WT)", y = "-log10(p)")
  ggsave(out_path, p, width = 6, height = 5)
}

# Shared output format (same columns as the RNA tables).
make_table <- function(feature_id, log2FC, stat, pvalue, padj, method) {
  data.table(
    feature_id = feature_id,
    gene_symbol = unname(symbol_lookup[feature_id]),
    log2FC = log2FC,
    stat = stat,
    pvalue = pvalue,
    padj = padj,
    method = method,
    omics = "protein"
  )
}

# Column check + p-value histogram shape check (see 03_rna_de.R).
check_table <- function(tbl, method_name) {
  required_cols <- c("feature_id", "gene_symbol", "log2FC", "stat", "pvalue", "padj", "method", "omics")
  ok_cols <- all(required_cols %in% names(tbl))
  cat(sprintf("%s: %s has all required columns\n", if (ok_cols) "PASS" else "WARN", method_name))
  hist_counts <- hist(tbl$pvalue[!is.na(tbl$pvalue)], breaks = 20, plot = FALSE)$counts
  u_shaped <- length(hist_counts) > 0 && hist_counts[1] > 0 &&
    hist_counts[length(hist_counts)] > mean(hist_counts) * 2
  cat(sprintf("%s: %s p-value histogram not obviously U-shaped/piled near 1\n",
              if (!u_shaped) "PASS" else "WARN", method_name))
}

## ================= 1) Plain limma =============================================
# lmFit handles missing values gene by gene (it fits with the values present).
fit_limma <- lmFit(log2_mat, design)
fit_limma <- eBayes(fit_limma)  # moderated t-statistics
tt_limma <- topTable(fit_limma, coef = 2, number = Inf, sort.by = "none")

limma_tbl <- make_table(
  feature_id = rownames(tt_limma),
  log2FC = tt_limma$logFC,
  stat = tt_limma$t,
  pvalue = tt_limma$P.Value,
  padj = tt_limma$adj.P.Val,
  method = "limma"
)
fwrite(limma_tbl, file.path(de_dir, "protein_limma.csv"))
plot_volcano(limma_tbl, "limma", file.path(fig_dir, "protein_limma_volcano.pdf"))
check_table(limma_tbl, "limma")

## ================= 2) DEqMS (limma + peptide-count prior) =====================
# DEqMS reuses the limma fit and replaces the single variance prior with one
# that depends on how many peptides each protein was quantified from.
if (all(is.na(peptide_counts))) {
  cat("WARN: no peptide counts available, skipping DEqMS.\n")
  deqms_tbl <- NULL
} else {
  fit_deqms <- fit_limma
  fit_deqms$count <- peptide_counts  # DEqMS reads the covariate from $count
  fit_deqms <- tryCatch(spectraCounteBayes(fit_deqms),
                         error = function(e) { cat(sprintf("WARN: spectraCounteBayes failed: %s\n", conditionMessage(e))); NULL })
  if (is.null(fit_deqms)) {
    deqms_tbl <- NULL
  } else {
    # outputResult() re-sorts rows, so IDs are taken from its own row names.
    deqms_res <- outputResult(fit_deqms, coef_col = 2)
    deqms_tbl <- make_table(
      feature_id = rownames(deqms_res),
      log2FC = deqms_res$logFC,
      stat = deqms_res$t,
      pvalue = deqms_res$sca.P.Value,   # "sca." = DEqMS spectra-count-adjusted values
      padj = deqms_res$sca.adj.pval,
      method = "DEqMS"
    )
    fwrite(deqms_tbl, file.path(de_dir, "protein_DEqMS.csv"))
    plot_volcano(deqms_tbl, "DEqMS", file.path(fig_dir, "protein_DEqMS_volcano.pdf"))
    check_table(deqms_tbl, "DEqMS")
  }
}

## ================= 3) Welch t-test + BH ========================================
is_ko <- group == "KO"
is_wt <- group == "WT"

# For each protein: drop missing values, require >= 2 values per group
# (a t-test needs at least 2 to estimate a variance), then test.
welch_res <- apply(log2_mat, 1, function(x) {
  xk <- x[is_ko][!is.na(x[is_ko])]
  xw <- x[is_wt][!is.na(x[is_wt])]
  if (length(xk) < 2 || length(xw) < 2) {
    return(c(log2FC = NA_real_, stat = NA_real_, pvalue = NA_real_))
  }
  tt <- tryCatch(t.test(xk, xw, var.equal = FALSE), error = function(e) NULL)
  if (is.null(tt)) return(c(log2FC = NA_real_, stat = NA_real_, pvalue = NA_real_))
  c(log2FC = mean(xk) - mean(xw), stat = unname(tt$statistic), pvalue = tt$p.value)
})
welch_res <- t(welch_res)
welch_padj <- p.adjust(welch_res[, "pvalue"], method = "BH")

welch_tbl <- make_table(
  feature_id = rownames(log2_mat),
  log2FC = welch_res[, "log2FC"],
  stat = welch_res[, "stat"],
  pvalue = welch_res[, "pvalue"],
  padj = welch_padj,
  method = "Welch_t"
)
fwrite(welch_tbl, file.path(de_dir, "protein_Welch_t.csv"))
plot_volcano(welch_tbl, "Welch t-test", file.path(fig_dir, "protein_Welch_t_volcano.pdf"))
check_table(welch_tbl, "Welch_t")

## ================= 4) MSstats ===================================================
msstats_tbl <- NULL
if (!file.exists(evidence_path) || !file.exists(protein_groups_path)) {
  cat("WARN: evidence.txt and/or proteinGroups.txt not found -- skipping MSstats.\n")
} else {
  suppressPackageStartupMessages(library(MSstats))

  evidence <- fread(evidence_path)            # peptide-level MaxQuant output
  proteinGroups <- fread(protein_groups_path)

  # Annotation: Raw.file, Condition, BioReplicate. Built from samples.csv's
  # protein_raw_file column, which must be filled in with the real MaxQuant
  # raw file names. Skip MSstats if it still contains TODO placeholders.
  if (any(grepl("TODO", samples$protein_raw_file))) {
    cat("WARN: samples.csv protein_raw_file column still has TODO placeholders -- skipping MSstats until it is filled in from the MaxQuant experimental design.\n")
  } else {
    annotation <- data.table(
      Raw.file = samples$protein_raw_file,
      Condition = as.character(samples$group),
      BioReplicate = samples$mouse_id
    )

    # Convert MaxQuant output into MSstats' long peptide-level format.
    msstats_input <- tryCatch(
      MaxQtoMSstatsFormat(evidence = evidence, annotation = annotation,
                           proteinGroups = proteinGroups),
      error = function(e) { cat(sprintf("WARN: MaxQtoMSstatsFormat failed: %s\n", conditionMessage(e))); NULL }
    )

    if (!is.null(msstats_input)) {
      # TMP = Tukey's median polish: summarizes peptides into one protein
      # value per run. censoredInt = "0": zeros are treated as censored
      # (below detection) and imputed.
      processed <- dataProcess(msstats_input, summaryMethod = "TMP", censoredInt = "0")
      # Contrast KO - WT: -1 for WT, +1 for KO (columns follow group_levels).
      contrast_matrix <- matrix(c(-1, 1), nrow = 1, dimnames = list("KO_vs_WT", group_levels))
      comparison <- groupComparison(contrast.matrix = contrast_matrix, data = processed)
      res <- comparison$ComparisonResult

      msstats_tbl <- make_table(
        feature_id = as.character(res$Protein),
        log2FC = res$log2FC,
        stat = res$Tvalue,
        pvalue = res$pvalue,
        padj = res$adj.pvalue,
        method = "MSstats"
      )
      fwrite(msstats_tbl, file.path(de_dir, "protein_MSstats.csv"))
      plot_volcano(msstats_tbl, "MSstats", file.path(fig_dir, "protein_MSstats_volcano.pdf"))
      check_table(msstats_tbl, "MSstats")
      cat("NOTE: MSstats imputes censored (missing) values by default (censoredInt = '0'); this is part of the method and should be reported as such.\n")
    }
  }
}

## ---- intersection of proteins tested by every method ------------------------
# Filter(Negate(is.null), ...) drops any method that was skipped above.
all_tables <- Filter(Negate(is.null), list(limma = limma_tbl, DEqMS = deqms_tbl, Welch_t = welch_tbl, MSstats = msstats_tbl))
feature_sets <- lapply(all_tables, function(tbl) unique(tbl$feature_id))
common_features <- Reduce(intersect, feature_sets)
cat(sprintf("\nIntersection of proteins tested by all %d available methods: %d proteins\n",
            length(all_tables), length(common_features)))
for (m in names(feature_sets)) {
  dropped <- length(feature_sets[[m]]) - length(common_features)
  cat(sprintf("  %s: tested %d proteins, %d dropped relative to intersection\n",
              m, length(feature_sets[[m]]), dropped))
}

## ---- direction check (a strong marker, if present) --------------------------
# The first colitis marker found should have a positive log2FC (up in KO).
cat("\n==== Direction check ====\n")
for (m in names(all_tables)) {
  tbl <- all_tables[[m]]
  marker_row <- tbl[gene_symbol %in% c("Lcn2", "S100a8", "S100a9")][1]
  if (nrow(marker_row) == 0 || is.na(marker_row$log2FC[1])) {
    cat(sprintf("WARN: no colitis marker found in %s results to check direction\n", m))
  } else {
    lfc <- marker_row$log2FC[1]
    cat(sprintf("%s: %s %s log2FC = %.2f (expect > 0 in KO)\n",
                if (lfc > 0) "PASS" else "WARN", m, marker_row$gene_symbol[1], lfc))
  }
}

## ---- reference table: padj < 0.05 & |log2FC| >= 1 ---------------------------
for (m in names(all_tables)) {
  tbl <- all_tables[[m]]
  tbl$sig_strict <- !is.na(tbl$padj) & tbl$padj < padj_cutoff & abs(tbl$log2FC) >= lfc_cutoff
  all_tables[[m]] <- tbl  # tbl$sig_strict <- ... copies the data.table, so
                          # write the modified copy back into the list
  fwrite(tbl, file.path(de_dir, sprintf("protein_%s_with_strict_sig.csv", m)))
}

## ---- self-checks ----------------------------------------------------------
cat("\n==== 05_prot_de.R self-checks ====\n")
for (m in names(all_tables)) {
  n_sig <- sum(all_tables[[m]]$padj < padj_cutoff, na.rm = TRUE)
  cat(sprintf("PASS: %s wrote %d rows, %d significant at padj < %.2f\n",
              m, nrow(all_tables[[m]]), n_sig, padj_cutoff))
}
cat(sprintf("%s: MSstats ran successfully\n", if (!is.null(msstats_tbl)) "PASS" else "WARN"))
cat(sprintf("%s: DEqMS ran successfully\n", if (!is.null(deqms_tbl)) "PASS" else "WARN"))
