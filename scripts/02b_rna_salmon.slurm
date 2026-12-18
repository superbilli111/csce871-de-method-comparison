#!/bin/bash
# =============================================================================
# 02b_rna_salmon.slurm  --  quantify the IL-10 RNA-seq FASTQ files with Salmon
# -----------------------------------------------------------------------------
# Runs on the UNL HCC Swan cluster (SLURM). Steps:
#   1. Download the GENCODE mouse transcriptome and build a tx2gene table
#   2. Build a Salmon index (transcriptome-only by default)
#   3. Run `salmon quant` on every run listed in $FASTQ/runs.tsv
#   4. Print the mapping rate of each sample (PASS if > 70%)
#
# Expects the 6 paired-end FASTQ files (from ENA, project PRJNA1101898) in
# $FASTQ, named <SRR>_1.fastq.gz / <SRR>_2.fastq.gz, plus runs.tsv whose
# first column is the SRR run accession.
#
# After the job finishes, copy $OUT (one folder per SRR + tx2gene.tsv) to
# data/processed/salmon/ locally and run scripts/02c_tximport.R.
#
# Submit with:  sbatch scripts/02b_rna_salmon.slurm
# =============================================================================
#SBATCH --job-name=rna_salmon
#SBATCH --time=06:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --output=logs/02b_%j.out
#SBATCH --error=logs/02b_%j.err

# ===== SETTINGS =====
BASE=$WORK/csce871                   # project folder on the cluster
FASTQ=$BASE/data/raw/fastq           # input FASTQ files + runs.tsv
REF=$BASE/data/ref                   # reference FASTA, tx2gene, index
OUT=$BASE/data/processed/salmon      # one Salmon output folder per run
GENCODE=M36                     # check latest at gencodegenes.org/mouse
USE_DECOYS=false                # true = more accurate, ~1-2 h longer index build
THREADS=$SLURM_CPUS_PER_TASK
# ====================

# Stop on any error, unset variable, or failed command in a pipe.
set -euo pipefail
mkdir -p "$REF" "$OUT" logs

# Salmon: use HCC module if present, else conda env
if module load salmon 2>/dev/null; then
  echo "Using salmon module"
else
  module load anaconda
  # Create the conda environment only the first time.
  conda env list | grep -q '^salmon ' || conda create -y -n salmon -c conda-forge -c bioconda salmon
  source activate salmon
fi
salmon --version

# 1. Reference
cd "$REF"
GC=https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_${GENCODE}
# Download the transcript FASTA only if it is not already there.
[ -f transcripts.fa.gz ] || wget -q -O transcripts.fa.gz "$GC/gencode.v${GENCODE}.transcripts.fa.gz"

# tx2gene for tximport: transcript_id, gene_id, gene_name
# GENCODE FASTA headers look like:
#   >ENSMUST...|ENSMUSG...|OTTMUSG...|OTTMUST...|name-201|GeneName|length|biotype|
# so field 1 = transcript ID, field 2 = gene ID, field 6 = gene name.
zcat transcripts.fa.gz | grep '^>' | sed 's/^>//' | awk -F'|' 'BEGIN{OFS="\t"; print "tx","gene_id","gene_name"} {print $1,$2,$6}' > tx2gene.tsv

# 2. Index
if [ ! -d salmon_index ]; then
  if [ "$USE_DECOYS" = true ]; then
    # Decoy-aware index: the genome is added as "decoy" sequence so reads from
    # outside annotated transcripts are not forced onto a transcript.
    [ -f genome.fa.gz ] || wget -q -O genome.fa.gz "$GC/GRCm39.primary_assembly.genome.fa.gz"
    zcat genome.fa.gz | grep '^>' | cut -d ' ' -f1 | sed 's/>//' > decoys.txt
    cat transcripts.fa.gz genome.fa.gz > gentrome.fa.gz
    salmon index -t gentrome.fa.gz -d decoys.txt -i salmon_index -p "$THREADS"
  else
    # Transcriptome-only index (the setting used for this project).
    salmon index -t transcripts.fa.gz -i salmon_index -p "$THREADS"
  fi
fi

# 3. Quantify each run (handles single- or paired-end)
cd "$FASTQ"
# Skip the header line of runs.tsv and read the SRR accession column.
tail -n +2 runs.tsv | cut -f1 | while read -r run; do
  # Lets the job be resubmitted without redoing finished samples.
  if [ -f "$OUT/$run/quant.sf" ]; then echo "SKIP $run (done)"; continue; fi
  if [ -f "${run}_1.fastq.gz" ] && [ -f "${run}_2.fastq.gz" ]; then
    READS="-1 ${run}_1.fastq.gz -2 ${run}_2.fastq.gz"
  else
    READS="-r ${run}.fastq.gz"
  fi
  # -l A: detect library type automatically
  # --validateMappings: selective alignment (more accurate mapping)
  # --gcBias / --seqBias: correct for GC-content and sequence-specific bias
  salmon quant -i "$REF/salmon_index" -l A $READS \
    --validateMappings --gcBias --seqBias -p "$THREADS" -o "$OUT/$run"
done

# 4. Checks
# Keep tx2gene.tsv and runs.tsv next to the outputs so 02c_tximport.R finds them.
cp "$REF/tx2gene.tsv" "$FASTQ/runs.tsv" "$OUT/"
echo "Mapping rates (expect > 70%):"
for d in "$OUT"/*/; do
  run=$(basename "$d")
  # Salmon writes the mapping rate into aux_info/meta_info.json.
  rate=$(grep -o '"percent_mapped": [0-9.]*' "$d/aux_info/meta_info.json" | awk '{print $2}')
  status=$(awk -v r="$rate" 'BEGIN{print (r>70)?"PASS":"WARN"}')
  echo "$status $run ${rate}%"
done
