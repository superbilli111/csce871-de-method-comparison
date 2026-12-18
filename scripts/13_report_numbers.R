# =============================================================================
# 13_report_numbers.R  --  collect every saved number into one Markdown file
# -----------------------------------------------------------------------------
# Reads the CSV/TXT files already written by scripts 00-12 and writes them
# as Markdown tables to results/report_numbers.md, so all numbers quoted in
# the report can be looked up in one place.
#
# This script does no statistics and does not re-run any earlier script.
# If an expected input file is missing, its section says "NA" instead.
#
# Run: Rscript scripts/13_report_numbers.R
# =============================================================================

suppressPackageStartupMessages(library(data.table))

out <- "results/report_numbers.md"
dir.create("results", showWarnings = FALSE, recursive = TRUE)

## ---- helpers ------------------------------------------------------------
# Read a saved CSV, or return NULL if it is missing or unreadable.
read_saved <- function(path) {
  if (file.exists(path)) tryCatch(fread(path), error = function(e) NULL) else NULL
}

# First value of x as text, or "NA" if there is none.
fmt <- function(x) if (length(x) == 0 || is.na(x[1])) "NA" else as.character(x[1])

# Append one titled Markdown table to the output file.
md_table <- function(x, title) {
  cat("\n## ", title, "\n\n", file = out, append = TRUE, sep = "")
  if (is.null(x) || !nrow(x)) {
    cat("NA — saved result is unavailable.\n", file = out, append = TRUE)
    return()
  }
  # Turn every column into text, writing missing values as "NA".
  x <- as.data.frame(x)
  x[] <- lapply(x, function(z) ifelse(is.na(z), "NA", as.character(z)))
  # Header row and the |---|---| separator row.
  cat(paste0("| ", paste(names(x), collapse = " | "), " |\n|",
             paste(rep("---", ncol(x)), collapse = "|"), "|\n"),
      file = out, append = TRUE)
  # One line per data row.
  for (i in seq_len(nrow(x))) {
    cat("| ", paste(unlist(x[i, ], use.names = FALSE), collapse = " | "), " |\n",
        file = out, append = TRUE)
  }
}

# Start a fresh file (no append) with the title.
cat("# Report numbers\n\nGenerated from saved result files only. Missing values are `NA`; the adjacent note identifies unavailable saved outputs.\n", file = out)

## ---- general data and metadata inventory -------------------------------------
md_table(read_saved("data/metadata/samples.csv"), "IL-10 sample mapping (sample and SRR)")
md_table(read_saved("results/bench/rna_bench_consensus.csv"), "Schurch saved reference records")

versions <- if (file.exists("results/sessionInfo.txt")) readLines("results/sessionInfo.txt", warn = FALSE) else character()
version_rows <- data.table(
  item = "R/package versions",
  value = if (length(versions)) paste(versions, collapse = "; ") else "NA — sessionInfo.txt unavailable"
)
md_table(version_rows, "R and package versions (saved sessionInfo)")

## ---- DE results: hit counts under both thresholds, Lcn2, overlaps -----------
for (omics in c("rna", "protein")) {
  methods <- if (omics == "rna") c("DESeq2", "edgeR_QL", "limma_voom", "Welch_t") else c("limma", "DEqMS", "Welch_t", "MSstats")
  files <- lapply(methods, function(m) read_saved(sprintf("results/de/%s_%s.csv", omics, m)))
  names(files) <- methods

  # Hit counts: tested, padj < 0.05, and padj < 0.05 with |log2FC| >= 1 split up/down.
  hit <- rbindlist(lapply(names(files), function(m) {
    d <- files[[m]]
    if (is.null(d)) {
      return(data.table(method = m, tested = "NA", padj05 = "NA", padj05_lfc1_up = "NA", padj05_lfc1_down = "NA"))
    }
    data.table(method = m,
               tested = nrow(d),
               padj05 = sum(d$padj < .05, na.rm = TRUE),
               padj05_lfc1_up = sum(d$padj < .05 & d$log2FC >= 1, na.rm = TRUE),
               padj05_lfc1_down = sum(d$padj < .05 & d$log2FC <= -1, na.rm = TRUE))
  }))
  md_table(hit, paste(omics, "per-method DE hit counts"))

  # Lcn2 log2FC per method (direction check, RNA only).
  lcn <- rbindlist(lapply(names(files), function(m) {
    d <- files[[m]]
    if (is.null(d)) return(data.table(method = m, Lcn2_log2FC = "NA"))
    z <- d[gene_symbol == "Lcn2"]
    data.table(method = m, Lcn2_log2FC = if (nrow(z)) fmt(z$log2FC) else "NA")
  }), fill = TRUE)
  if (omics == "rna") md_table(lcn, "Lcn2 RNA log2 fold change")

  md_table(read_saved(sprintf("results/de/%s_jaccard_gene_level.csv", omics)), paste(omics, "pairwise gene Jaccard"))
  md_table(read_saved(sprintf("results/de/%s_signed_stat_cor.csv", omics)), paste(omics, "pairwise signed-statistic correlation"))
}
md_table(read_saved("results/de/colitis_marker_report.csv"), "Colitis marker ranks and adjusted p-values")
md_table(read_saved("results/de/rna_vs_protein_logfc.csv"), "RNA-protein matched log2 fold changes")

## ---- pathway comparisons ---------------------------------------------------
for (f in c("hallmark_jaccard.csv", "hallmark_nes_cor.csv", "gobp_jaccard.csv", "gobp_nes_cor.csv", "gene_vs_pathway_jaccard.csv")) {
  md_table(read_saved(file.path("results/pathways", f)), paste("Pathway comparison:", f))
}

# Top 5 pathways (smallest padj) for every method/collection file that exists.
for (om in c("rna", "protein")) {
  for (m in c("DESeq2", "edgeR_QL", "limma_voom", "Welch_t", "limma", "DEqMS", "MSstats")) {
    for (coll in c("hallmark", "gobp")) {
      d <- read_saved(sprintf("results/pathways/%s_%s_%s.csv", om, m, coll))
      if (!is.null(d)) {
        d[, collection := coll]
        d[, method := m]
        md_table(d[order(padj)][1:min(5, .N), .(method, collection, pathway, NES, padj)],
                 paste(om, m, coll, "top pathways (saved)"))
      }
    }
  }
}

## ---- simulation and benchmarks ---------------------------------------------
for (f in c("rna_sim_summary.csv", "protein_sim_summary.csv", "rna_sim_null_check.csv", "protein_sim_null_check.csv")) {
  md_table(read_saved(file.path("results/sim", f)), paste("Simulation", f))
}
for (f in c("protein_bench_metrics.csv", "rna_bench_metrics.csv", "rna_bench_consensus.csv")) {
  md_table(read_saved(file.path("results/bench", f)), paste("Benchmark", f))
}

## ---- figure inventory --------------------------------------------------------
# Short description of each figure, guessed from its file name.
figs <- list.files("figures", full.names = FALSE)
describe_figure <- function(f) {
  if (grepl("sim", f, ignore.case = TRUE)) return("Simulation metric or diagnostic plot")
  if (grepl("volcano", f)) return("Differential-expression volcano plot")
  if (grepl("pvalue_hist", f)) return("P-value distribution diagnostic")
  if (grepl("pca", f)) return("Sample PCA")
  if (grepl("upset", f)) return("Significant-feature overlap")
  if (grepl("jaccard", f)) return("Gene versus pathway Jaccard comparison")
  if (grepl("logfc", f)) return("RNA-protein log2FC comparison")
  "Hit-count summary"
}
desc <- data.table(file = figs, description = vapply(figs, describe_figure, character(1)))
md_table(desc, "Figures")

## ---- numbers not saved by scripts 00-12 ----------------------------------------
# Listed so it is clear these were not available to this script. Some of
# them (normalization variants, strict Schurch reference, within-omics
# gene vs pathway Jaccard) are produced later by 14_report_fixes.R.
md_table(data.table(
  topic = c("RNA diagnostics, Cook's/leave-one-out/df.prior/BCV",
            "MaxQuant version and protein preprocessing counts/missingness",
            "Salmon mapping rates and read pairs",
            "Pathway paired gene/pathway Jaccard and RNA-protein direction agreement",
            "Simulation settings, partial AUC, protein SD check",
            "Normalization variants for PXD000279"),
  note = rep("NA — not present in the saved result files consumed by this report.", 6)
), "Limitations and unavailable saved numbers")

cat("Wrote ", out, "\n", sep = "")
