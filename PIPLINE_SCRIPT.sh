#!/bin/bash
cd ~/BIOINFORMATICS_PROJECT
# This EOF symbol basicaly says  all the outputs of this nano thing goes into a file within scripts
cat << 'EOF' >scripts/process_one_sample.sh
#!/bin/bash
#SBATCH --job-name=tp53_rnaseq
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
#SBATCH --time=06:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G

# euo sets failsafes to prevent the script from runnning with an error
set -euo pipefail

# Variables, need at least 3(an SRR raw sequence file, species, and my own personal label) for the pipeline to run
if [[ $# -ne 3 ]]; then
  echo "Usage: $0 SRR_ACCESSION species sample_label"
  exit 1
fi

SRR="$1"
SPECIES="$2"
SAMPLE="$3"

# Paths
PROJECT="$HOME/BIOINFORMATICS_PROJECT"
REF="$PROJECT/ref/$SPECIES"
RESULTS="$PROJECT/results"
QC="$PROJECT/qc/$SAMPLE"

# ensures conda environment is active
source /project/stuckert/apps/miniforge-25.11.0/etc/profile.d/conda.sh
conda activate peto_rnaseq

# nestled fallback loop for storing large files created in the pipeline 
BASE="${SLURM_TMPDIR:-${TMPDIR:-/scratch}}"
if [[ ! -d "$BASE" ]]; then
  echo "ERROR: Scratch directory $BASE not found."
  exit 1
fi

mkdir -p "$RESULTS" "$QC" "$PROJECT/logs"

# creates a temporary directory storing all run data
WORK=$(mktemp -d "$BASE/tp53_${SLURM_JOB_ID:-manual}_XXXXXX")


SUCCESS=0
cleanup() {
  if [[ "$SUCCESS" -eq 1 ]]; then
    rm -rf "$WORK"
    echo "Temporary files cleaned up."
  else
    echo "Job failed. Check temporary files at: $WORK"
  fi
}
trap cleanup EXIT

# Verify reference files
for FILE in "$REF/salmon_index" "$REF/transcript_to_gene.tsv" "$REF/gene_id_symbol.tsv"; do
  if [[ ! -e "$FILE" ]]; then
    echo "ERROR: Missing reference file or index: $FILE"
    exit 1
  fi
done

mkdir -p "$WORK"/{sra,fastq,tmp,raw_qc,trimmed,trimmed_qc,quant}

# PIPELINE
# Step 1: fetch SRR
echo "1. Downloading $SRR ..."
prefetch "$SRR" --output-directory "$WORK/sra"
SRA_FILE=$(find "$WORK/sra" -name "${SRR}.sra" | head -n 1)
if [[ -z "$SRA_FILE" || ! -f "$SRA_FILE" ]]; then
  echo "ERROR: Expected SRA file not found for $SRR"
  exit 1
fi

# Step 2:convert raw fasta files
echo "2. Converting SRA to FASTQ ..."
fasterq-dump "$SRA_FILE" \
  --split-files \
  --threads "$SLURM_CPUS_PER_TASK" \
  --temp "$WORK/tmp" \
  --outdir "$WORK/fastq"

R1="$WORK/fastq/${SRR}_1.fastq"
R2="$WORK/fastq/${SRR}_2.fastq"
SE="$WORK/fastq/${SRR}.fastq"

# Step 3: Run quality checks with FastQC
fastqc -t "SLURM_CPUS_PER_TASK" -o "WORK/raw_qc" "WORK"/fastq/*.fastq

# Step 4: Trim reads(for double and single stranded reads)
if [[ -s "$R1" && -s "$R2" ]]; then
  MODE="paired"
  fastp -i "$R1" -I "$R2" \
    -o "$WORK/trimmed/${SRR}_R1.fastq.gz" \
    -O "$WORK/trimmed/${SRR}_R2.fastq.gz" \
    --detect_adapter_for_pe --qualified_quality_phred 20 --length_required 30 \
    --thread "$SLURM_CPUS_PER_TASK" \
    --html "$WORK/fastp.html" --json "$WORK/fastp.json"

elif [[ -s "$SE" ]]; then
  MODE="single"
  fastp -i "$SE" \
    -o "$WORK/trimmed/${SRR}.fastq.gz" \
    --qualified_quality_phred 20 --length_required 30 \
    --thread "$SLURM_CPUS_PER_TASK" \
    --html "$WORK/fastp.html" --json "$WORK/fastp.json"

else
  echo "ERROR: Could not identify paired-end or single-end FASTQ files."
  exit 1
fi

# Step 5: Rerun quality checks on trimmed files to demonstrate they are actually better now
fastqc -t "$SLURM_CPUS_PER_TASK" --outdir "$WORK/trimmed_qc" "$WORK"/trimmed/*.fastq.gz
rm -f "$WORK"/fastq/*.fastq

# Step 6:Salmon Quantification
if [[ "$MODE" == "paired" ]]; then
  salmon quant -i "$REF/salmon_index" -l A \
    -1 "$WORK/trimmed/${SRR}_R1.fastq.gz" \
    -2 "$WORK/trimmed/${SRR}_R2.fastq.gz" \
    --validateMappings --gcBias --seqBias \
    --geneMap "$REF/transcript_to_gene.tsv" \
    -p "$SLURM_CPUS_PER_TASK" -o "$WORK/quant"
else
  salmon quant -i "$REF/salmon_index" -l A \
    -r "$WORK/trimmed/${SRR}.fastq.gz" \
    ...
fi
QUANT_FILE="$WORK/quant/quant.genes.sf"
if [[ ! -s "$QUANT_FILE" ]]; then
  echo "ERROR: Salmon did not produce quant.genes.sf."
  exit 1
fi

# Step 7: Extracting TP53 
python - "$QUANT_FILE" "$REF/gene_id_symbol.tsv" \
  "$RESULTS/${SAMPLE}_TP53.tsv" "$SAMPLE" "$SPECIES" << 'PY' 
import pandas as pd
import sys
quant_file, map_file, output_file, sample, species = sys.argv[1:]
quant = pd.read_csv(quant_file, sep="\t")
gene_map = pd.read_csv(map_file, sep="\t", header=None, names=["gene_id", "gene_symbol"], dtype=str)
quant["Name"] = quant["Name"].astype(str)
gene_map["gene_id"] = gene_map["gene_id"].astype(str)
merged = quant.merge(gene_map, left_on="Name", right_on="gene_id", how="left")

targets = merged[merged["gene_symbol"].fillna("").str.upper().isin(["TP53", "TRP53"])].copy()
if len(targets) != 1:
    print("ERROR: Expected exactly one TP53/Trp53 gene entry.")
    print(targets[["Name", "gene_symbol"]] if len(targets) else "No matching gene symbol found.")
    raise SystemExit(1)
targets.insert(0, "sample", sample)
targets.insert(1, "species", species)
targets[["sample", "species", "Name", "gene_symbol", "TPM", "NumReads"]].to_csv(output_file, sep="\t", index=False)
print("Saved:", output_file)
PY

# Step 8: Save only the lightweight QC reports, do not mind if raw or fastqc files are not present
cp "$WORK"/raw_qc/*.html "$QC/" 2>/dev/null || true
cp "$WORK"/trimmed_qc/*.html "$QC/" 2>/dev/null || true
cp "$WORK/fastp.html" "$WORK/fastp.json" "$QC/"

SUCCESS=1
echo "Completed $SAMPLE ($SRR) successfully."
EOF

chmod +x scripts/process_one_sample.sh
