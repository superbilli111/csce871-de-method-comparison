# Comparing Differential Analysis Methods in a Small-Sample Mouse Transcriptomics and Proteomics Study

**CSCE 471/871 Final Project** · Simreen Kaur, Patrick McManigal · University of Nebraska–Lincoln

With only **3 mice per group**, does the choice of statistical method change what you conclude?
This project runs four RNA-seq methods and four proteomics methods on the same IL-10 knockout
colitis dataset, then checks how accurate each one is on benchmark data where the true answer is known.

> **Short answer:** The method choice changed the number of significant genes from **590 to 0**.
> But all methods **ranked** genes almost the same way (Spearman 0.97–0.998), and the
> **pathway-level** conclusions stayed largely the same (mean Jaccard 0.21 for genes vs
> 0.66–0.76 for pathways). Both omics layers point to immune activation and loss of epithelial
> energy metabolism, which is what you'd expect in colitis.

---

## Table of contents

1. [Research questions](#research-questions)
2. [Key findings](#key-findings)
3. [Data](#data)
4. [Methods compared](#methods-compared)
5. [How the pipeline fits together](#how-the-pipeline-fits-together)
6. [Repository layout](#repository-layout)
7. [Reproducing the analysis](#reproducing-the-analysis)
8. [Where to find each result](#where-to-find-each-result)
9. [Keeping the comparison fair](#keeping-the-comparison-fair)
10. [Limitations](#limitations)
11. [References](#references)

---

## Research questions

1. With 3 mice per group, how do four RNA and four protein differential analysis methods differ in
   **how many hits they report**, in **accuracy** (sensitivity, precision, observed false discovery
   rate) and in **calibration**?
2. Are **pathway-level** conclusions more robust to the choice of method than **gene-level** ones?

A longer gene list is not automatically better, because the extra calls may be false positives. Also,
RNA and protein agreeing with each other does not prove either one is correct. So accuracy is judged
**only** on data where the truth is known or estimated with high confidence: a spike-in proteomics
benchmark, a 48-replicate yeast RNA-seq study, and simulations. Results on the real IL-10 data are
reported as descriptive trade-offs.

---

## Key findings

### 1. The methods disagreed sharply on the IL-10 data

| Omics   | Method               | Features tested | padj < 0.05 | padj < 0.05 and \|log2FC\| ≥ 1 (up / down) |
|---------|----------------------|----------------:|------------:|:--------------------------------------------:|
| RNA     | DESeq2               | 16,880 | **590** | 289 / 300 |
| RNA     | edgeR QL             | 16,880 | 9       | 9 / 0     |
| RNA     | limma-voom           | 16,880 | 0       | 0 / 0     |
| RNA     | Welch t-test         | 16,880 | 0       | 0 / 0     |
| Protein | DEqMS                | 4,650  | **510** | 138 / 103 |
| Protein | limma                | 4,650  | 434     | 132 / 93  |
| Protein | MSstats (own set)    | 5,533  | 143     | 87 / 54   |
| Protein | MSstats (shared set) | 4,650  | 3       | –         |
| Protein | Welch t-test         | 4,650  | 0       | 0 / 0     |

DESeq2's 590 genes are close to the 635 DEGs reported by Li et al. (2025). Most of MSstats' hits are
proteins that the other methods filtered out for having too many missing values. MSstats could test
them because it imputes those values.

### 2. They ranked genes the same way but drew the significance line differently

- Spearman correlation of signed statistics: **0.97–0.998** between RNA methods, **0.92–0.998** between protein methods.
- Overlap of significant sets is much lower. For example, all 9 edgeR genes are inside DESeq2's 590,
  which still gives a Jaccard of only 0.015.
- limma and DEqMS (which differ only in DEqMS' peptide-count prior) agree closely (Jaccard 0.79).

### 3. Pathways were much more robust than genes

| Level           | Mean pairwise Jaccard (within omics) |
|-----------------|:------------------------------------:|
| Genes           | 0.21 |
| GO BP pathways  | 0.66 |
| Hallmark pathways | 0.76 |

DESeq2 and edgeR shared only 9 genes (Jaccard 0.015) but **80%** of their significant Hallmark pathways.

### 4. Accuracy on data with known truth

**Yeast RNA-seq (Schurch et al.), n = 3 per group:** on clean data, the three count-based methods performed about the same.

| Method       | Genes called | Sensitivity | Precision | Observed FDR | AUC   |
|--------------|-------------:|------------:|----------:|-------------:|------:|
| DESeq2       | 1,830 | 0.92 | 0.97 | 0.033 | 0.990 |
| edgeR QL     | 1,720 | 0.93 | 0.97 | 0.032 | 0.991 |
| limma-voom   | 1,710 | 0.92 | 0.97 | 0.032 | 0.990 |
| Welch t-test | 363   | 0.39 | 0.99 | 0.007 | 0.973 |

**Mouse-based simulation, n = 3:** with noise similar to the IL-10 mice, DESeq2 kept some power
(sensitivity 0.09) but its observed FDR rose to **0.26**. edgeR, limma-voom and Welch called almost nothing.

**Spike-in proteomics (PXD000279):** the **normalization** changed the false discovery rate more than
the choice of test did. Centering on the unchanged human proteins cut limma's observed FDR from
**0.56 to 0.16**.

### 5. Biology

- **RNA:** immune and inflammatory programs go up (IL6/JAK/STAT3, TNFα via NF-κB, allograft
  rejection, leukocyte chemotaxis), as do markers S100a8, S100a9 and Lcn2.
- **Protein:** the same immune signal, plus a strong drop in oxidative phosphorylation and fatty acid metabolism.
- **RNA vs protein:** fold changes correlate moderately (Spearman 0.35). All 34 genes significant in
  both layers change in the **same direction**.

### Recommendations for n = 3 studies

- Report results from more than one method, or at least show how the gene list changes between methods.
- Base conclusions on pathways rather than on a single-method gene list.
- Avoid plain t-tests. Use methods that share variance information across features.
- After normalization, check that features that shouldn't change are centered at zero.
- Treat single-method gene lists at n = 3 as hypotheses to follow up.

---

## Data

| Dataset | Role | Design | Source |
|---|---|---|---|
| IL-10 KO vs WT mouse colon, RNA-seq | Main analysis | 3 vs 3, paired-end Illumina | GEO [GSE264294](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE264294), SRA PRJNA1101898 |
| IL-10 KO vs WT mouse colon, proteomics | Main analysis | 3 vs 3, timsTOF Pro DDA, MaxLFQ (MaxQuant 1.6.17.0) | ProteomeXchange PXD051806 / iProX IPX0008667000 |
| PXD000279 | Protein accuracy (known truth) | 3 vs 3, HeLa background + E. coli lysate at 3:1 | PRIDE PXD000279 |
| Schurch et al. yeast RNA-seq | RNA accuracy vs sample size | 42 WT vs 44 *snf2* KO (clean replicates) | ENA PRJEB5348, Bioconductor `HighlyReplicatedRNASeq` |

The RNA and protein samples come from the same mice, but the paper does not say which RNA sample
goes with which protein sample. All RNA-vs-protein comparisons are therefore made at the **group
level**. Sample metadata is in [data/metadata/samples.csv](data/metadata/samples.csv).

---

## Methods compared

| Omics | Method | Key settings |
|---|---|---|
| RNA | **DESeq2** | Wald test, `~ group`, independent filtering off, unshrunken log2FC |
| RNA | **edgeR QL** | TMM, `estimateDisp`, `glmQLFit` + `glmQLFTest` |
| RNA | **limma-voom** | TMM, `voom`, `lmFit`, `eBayes` |
| RNA | **Welch t-test** | log2(CPM + 1), mean of logs, BH |
| Protein | **limma** | log2 LFQ, `lmFit`, `eBayes` |
| Protein | **DEqMS** | Same matrix as limma, `spectraCounteBayes` with Razor + unique peptide counts |
| Protein | **MSstats** | `MaxQtoMSstatsFormat` → `dataProcess` (TMP summarization, censored-value imputation) → `groupComparison` |
| Protein | **Welch t-test** | log2 LFQ, BH |

**Pathway analysis:** `fgsea` on mouse MSigDB Hallmark (MH) and GO Biological Process (M5 GO:BP)
gene sets, size 15–500, `nPermSimple = 10000`. Every method uses the same ranking score,
`sign(log2FC) × −log10(p)`.

---

## How the pipeline fits together

```mermaid
flowchart TD
    A[00_setup.R<br/>install packages] --> B[01_download.R<br/>GEO files + check MaxQuant files]
    B --> C[02b_rna_salmon.slurm<br/>Salmon on HCC cluster]
    C --> D[02c_tximport.R<br/>transcripts → gene counts]
    D --> E[02_rna_prep.R<br/>filterByExpr + PCA]
    B --> F[04_prot_prep.R<br/>MaxQuant cleanup + filter]
    E --> G[03_rna_de.R<br/>DESeq2, edgeR, voom, Welch]
    F --> H[05_prot_de.R<br/>limma, DEqMS, MSstats, Welch]
    G --> I[06_compare_real.R<br/>hit counts, overlap, markers]
    H --> I
    E --> J[07_sim_rna.R<br/>RNA simulation]
    F --> K[08_sim_prot.R<br/>protein simulation]
    G --> L[09_pathways.R<br/>fgsea Hallmark + GO BP]
    H --> L
    I --> M[10_figures.R]
    J --> M
    K --> M
    L --> M
    N[11_bench_prot.R<br/>PXD000279 spike-in] --> O[13_report_numbers.R<br/>numbers appendix]
    P[12_bench_rna.R<br/>Schurch yeast] --> O
    M --> O
    O --> Q[14_report_fixes.R<br/>corrected / extended analyses]
```

---

## Repository layout

```
.
├── README.md
├── scripts/                     # numbered pipeline, run in order (see below)
├── data/
│   ├── metadata/
│   │   ├── samples.csv          # sample ID ↔ SRR run ↔ MaxQuant column/raw file
│   │   └── colitis_markers.csv  # candidate colitis marker genes checked in 06
│   ├── processed/               # filtered count / intensity matrices, ID maps
│   └── raw/                     # NOT in git (large): FASTQ, MaxQuant output, benchmarks
├── results/
│   ├── de/                      # one DE table per method + overlap / correlation tables
│   ├── pathways/                # fgsea results per method + cross-method comparisons
│   ├── sim/                     # simulation results, summaries and null checks
│   ├── bench/                   # PXD000279 and Schurch benchmark metrics
│   ├── report_numbers.md        # every saved number in one place (script 13)
│   ├── report_fixes.md          # corrected / extended analyses (script 14)
│   └── sessionInfo.txt          # R and package versions
├── figures/                     # PDFs: PCA, volcano, p-value histograms, UpSet, simulation curves
└── *_log.txt, MSstats_*.log     # console logs from the original runs
```

Every DE table in `results/de/` has the same columns:

| Column | Meaning |
|---|---|
| `feature_id` | Ensembl gene ID (RNA) or leading protein ID (protein) |
| `gene_symbol` | Gene symbol |
| `log2FC` | log2 fold change, **KO minus WT** |
| `stat` | The method's own test statistic |
| `pvalue`, `padj` | Raw and Benjamini–Hochberg adjusted p-value |
| `method`, `omics` | Labels |
| `sig_strict` | (only in `*_with_strict_sig.csv`) padj < 0.05 **and** \|log2FC\| ≥ 1 |

---

## Reproducing the analysis

### Requirements

- **R 4.6.2** with Bioconductor 3.24 (exact package versions are in [results/sessionInfo.txt](results/sessionInfo.txt))
- **Salmon** (run on a SLURM cluster; we used the UNL HCC Swan cluster)
- About 10 GB of free disk space for the raw data

Run every R script **from the project root**, because all paths are relative to it.

### Step 0: install packages

```bash
Rscript scripts/00_setup.R
```

### Step 1: get the data (`data/raw/` is not in git)

| What | Where to put it | How |
|---|---|---|
| IL-10 RNA-seq FASTQ (6 runs, SRR28733425–SRR28733430) | cluster: `$WORK/csce871/data/raw/fastq/` + a `runs.tsv` whose first column is the SRR ID | Download from ENA (project PRJNA1101898) |
| IL-10 MaxQuant output | `data/raw/proteinGroups.txt`, `data/raw/evidence.txt` | iProX IPX0008667000 → download `Database_search_result.rar` (not `Original_data.rar`) and extract |
| PXD000279 MaxQuant output | `data/raw/bench_prot/proteinGroups.txt`, `experimentalDesign.txt` | PRIDE PXD000279 |
| Schurch yeast counts | `data/raw/bench_rna/schurch16_se.rds` | Bioconductor package `HighlyReplicatedRNASeq`, saved as an RDS |

Then run `Rscript scripts/01_download.R`. It downloads the GEO supplementary files and checks that the MaxQuant files are present.

> **Why not use the GEO counts?** GEO only provides FPKM for this study. DESeq2 and edgeR need
> counts, so we re-quantified the raw reads with Salmon.

### Step 2: RNA quantification (cluster)

```bash
sbatch scripts/02b_rna_salmon.slurm      # builds the GENCODE vM36 index and runs salmon quant
```

Copy the output folder (one sub-folder per SRR, plus `tx2gene.tsv`) to `data/processed/salmon/`.

### Step 3: run the pipeline

```bash
Rscript scripts/02c_tximport.R      # Salmon → gene-level counts (two versions)
Rscript scripts/02_rna_prep.R       # shared gene filter, symbols, PCA
Rscript scripts/03_rna_de.R         # 4 RNA DE methods
Rscript scripts/04_prot_prep.R      # MaxQuant cleanup, shared protein filter, PCA
Rscript scripts/05_prot_de.R        # 4 protein DE methods
Rscript scripts/06_compare_real.R   # hit counts, overlap, correlations, markers, RNA vs protein
Rscript scripts/07_sim_rna.R        # RNA simulation (slow: 3 sizes × 30 reps × 4 methods)
Rscript scripts/08_sim_prot.R       # protein simulation
Rscript scripts/09_pathways.R       # fgsea for every method
Rscript scripts/10_figures.R        # summary figures
Rscript scripts/11_bench_prot.R     # PXD000279 spike-in benchmark
Rscript scripts/12_bench_rna.R      # Schurch yeast benchmark (consensus reference)
Rscript scripts/13_report_numbers.R # collect all numbers → results/report_numbers.md
Rscript scripts/14_report_fixes.R   # corrected / extended analyses → results/report_fixes.md
```

Each script prints a block of `PASS` / `WARN` self-checks at the end, so problems are easy to spot.
Random seeds are fixed in every script, so re-running gives the same numbers.

### What each script does

| Script | Purpose | Main outputs |
|---|---|---|
| `00_setup.R` | Install and load packages, save versions | `results/sessionInfo.txt` |
| `01_download.R` | Fetch GEO files, check for the MaxQuant files | `data/raw/geo/` |
| `02b_rna_salmon.slurm` | Salmon index + quantification on the cluster | `salmon/<SRR>/quant.sf` |
| `02c_tximport.R` | Summarize transcripts to genes (counts for DESeq2; lengthScaledTPM for the others) | `txi_deseq2.rds`, `rna_counts.csv` |
| `02_rna_prep.R` | `filterByExpr` gene filter shared by all RNA methods, gene symbols, PCA | `rna_counts_filtered.csv`, `figures/rna_pca.pdf` |
| `03_rna_de.R` | DESeq2, edgeR QL, limma-voom, Welch | `results/de/rna_*.csv`, volcano plots |
| `04_prot_prep.R` | Remove decoys/contaminants, log2, ≥ 2/3 valid per group | `protein_lfq_filtered.csv`, `figures/protein_pca.pdf` |
| `05_prot_de.R` | limma, DEqMS, Welch, MSstats | `results/de/protein_*.csv`, volcano plots |
| `06_compare_real.R` | Hit counts, UpSet/Jaccard, rank correlation, colitis markers, RNA vs protein | `results/de/*_jaccard_*.csv`, `colitis_marker_report.csv` |
| `07_sim_rna.R` | Negative binomial simulation from WT parameters | `results/sim/rna_sim_*.csv` |
| `08_sim_prot.R` | Normal simulation with peptide-dependent variance and intensity-dependent missingness | `results/sim/protein_sim_*.csv` |
| `09_pathways.R` | fgsea Hallmark + GO BP, NES correlation, pathway Jaccard | `results/pathways/` |
| `10_figures.R` | Summary figures | `figures/report_*.pdf` |
| `11_bench_prot.R` | Score limma/DEqMS/Welch against the E. coli spike-in truth | `results/bench/protein_bench_*.csv` |
| `12_bench_rna.R` | Score small-n subsamples against a full-data DESeq2 + edgeR consensus | `results/bench/rna_bench_*.csv` |
| `13_report_numbers.R` | Turn saved results into one Markdown appendix | `results/report_numbers.md` |
| `14_report_fixes.R` | Signed correlations, gene-symbol protein overlap, within-omics gene vs pathway Jaccard, 3 normalizations for PXD000279, strict Schurch reference | `results/report_fixes.md`, `results/bench/*normalization*`, `*strict*` |

---

## Where to find each result

| Report section | File(s) |
|---|---|
| Hit counts | `results/report_numbers.md` → "per-method DE hit counts"; `results/de/*_hit_counts.csv` |
| Rank correlations | `results/report_fixes.md` → section A |
| Gene-level overlap | `results/de/*_jaccard_gene_level.csv`; protein by gene symbol: `report_fixes.md` section B |
| Colitis markers | `results/de/colitis_marker_report.csv` |
| RNA vs protein | `results/de/rna_vs_protein_logfc.csv`, `figures/report_rna_vs_protein_logfc.pdf` |
| Gene vs pathway robustness | `results/report_fixes.md` → section C; `results/pathways/*_jaccard.csv` |
| PXD000279 benchmark | `results/bench/protein_bench_normalization.csv` |
| Schurch benchmark | `results/bench/rna_bench_strict_summary.csv` |
| Simulation | `results/sim/*_summary.csv`, `figures/*_sim_*.pdf` |

---

## Keeping the comparison fair

The same rules are applied to every method so that differences come from the method itself:

- **Same features.** One shared filter per omics layer (`filterByExpr` for RNA, ≥ 2 of 3 valid
  values per group for protein). MSstats does its own processing, so its results are also re-adjusted
  on the shared 4,650-protein set.
- **Same direction.** Group levels are set explicitly (WT first), so log2FC is always KO − WT.
- **Same correction and cutoff.** Benjamini–Hochberg, padj < 0.05, with |log2FC| ≥ 1 reported alongside.
- **Same output format.** One table per method with identical columns.
- **Same pathway settings.** One ranking score, gene-set sizes, permutation count and seed for every method.
- **Truth matched by ID.** Benchmark and simulation truth is matched by feature ID, never by row
  position, because some functions (e.g. DEqMS' `outputResult`) re-sort their output.

---

## Limitations

- **Counts.** We made the counts with Salmon on a transcriptome-only index. They may differ from
  the authors' HISAT2-based counts.
- **Pairing.** Which RNA sample matches which protein sample was not reported, so cross-omics
  comparisons are group-level only.
- **PXD000279.** The replicates are technical repeats of the same lysate, so the noise is lower than
  between real mice. MSstats could not be benchmarked because `evidence.txt` was not deposited.
- **Schurch reference.** It covers only large effects and clear nulls, so it is an easier test than
  real data. Because it is built from DESeq2 and edgeR, it may favor those two methods.
- **Simulation.** It relies on parametric assumptions, the protein simulation was too easy to
  separate the methods, and MSstats is not simulated.
- **Diagnostics.** We did not run leave-one-out or outlier analyses on the IL-10 RNA data.
- **Scope.** One study, one tissue, n = 3.

---

## References

**Data**
- Li L, Ma C, Chen K, et al. Integrated transcriptomic and proteomic profiling of colonic tissue in interleukin-10-deficient mice. *Sci Data* 12, 1109 (2025). doi:10.1038/s41597-025-05212-4
- Cox J, Hein MY, Luber CA, et al. Accurate proteome-wide label-free quantification by delayed normalization and maximal peptide ratio extraction, termed MaxLFQ. *Mol Cell Proteomics* 13, 2513–2526 (2014).
- Schurch NJ, Schofield P, Gierliński M, et al. How many biological replicates are needed in an RNA-seq experiment and which differential expression tool should you use? *RNA* 22, 839–851 (2016). doi:10.1261/rna.053959.115
- Gierliński M, Cole C, Schofield P, et al. Statistical models for RNA-seq data derived from a two-condition 48-replicate experiment. *Bioinformatics* 31, 3625–3630 (2015).

**Methods and tools**
- Love MI, Huber W, Anders S. DESeq2. *Genome Biol* 15, 550 (2014).
- Robinson MD, McCarthy DJ, Smyth GK. edgeR. *Bioinformatics* 26, 139–140 (2010); Chen Y, Lun ATL, Smyth GK. edgeR quasi-likelihood pipeline. *F1000Research* 5, 1438 (2016).
- Ritchie ME, et al. limma. *Nucleic Acids Res* 43, e47 (2015); Law CW, et al. voom. *Genome Biol* 15, R29 (2014).
- Zhu Y, et al. DEqMS. *Mol Cell Proteomics* 19, 1047–1057 (2020). doi:10.1074/mcp.TIR119.001646
- Choi M, et al. MSstats. *Bioinformatics* 30, 2524–2526 (2014).
- Cox J, Mann M. MaxQuant. *Nat Biotechnol* 26, 1367–1372 (2008).
- Patro R, et al. Salmon. *Nat Methods* 14, 417–419 (2017).
- Soneson C, Love MI, Robinson MD. tximport. *F1000Research* 4, 1521 (2015).
- Korotkevich G, et al. fgsea. *bioRxiv* 060012 (2021).
- Liberzon A, et al. MSigDB Hallmark gene sets. *Cell Syst* 1, 417–425 (2015).
- GENCODE mouse release M36 (gencodegenes.org).
