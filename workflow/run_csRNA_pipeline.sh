#!/bin/bash

set -euo pipefail

# ============================================================
# csRNA-seq processing pipeline
#
# Usage:
# bash workflow/run_csRNA_pipeline.sh \
#   <R1.fq.gz> <R2.fq.gz> \
#   <whitelist.txt> <STAR_genome_dir> <annotation.gtf> [threads]
#
# Example:
# bash workflow/run_csRNA_pipeline.sh \
#   demo/demo_R1.fq.gz demo/demo_R2.fq.gz \
#   /path/to/whitelist_bd_combined.txt \
#   /path/to/STAR_index \
#   /path/to/annotation.gtf \
#   12
# ============================================================

if [ "$#" -lt 5 ] || [ "$#" -gt 6 ]; then
    echo "Usage: bash workflow/run_csRNA_pipeline.sh <R1.fq.gz> <R2.fq.gz> <whitelist.txt> <STAR_genome_dir> <annotation.gtf> [threads]"
    exit 1
fi

R1="$1"
R2="$2"
WHITELIST="$3"
GENOME_DIR="$4"
GTF="$5"
THREADS="${6:-12}"

# =========================
# Check input/reference files
# =========================

if [ ! -f "$R1" ]; then echo "ERROR: R1 FASTQ not found: $R1"; exit 1; fi
if [ ! -f "$R2" ]; then echo "ERROR: R2 FASTQ not found: $R2"; exit 1; fi
if [ ! -f "$WHITELIST" ]; then echo "ERROR: Barcode whitelist not found: $WHITELIST"; exit 1; fi
if [ ! -d "$GENOME_DIR" ]; then echo "ERROR: STAR genome directory not found: $GENOME_DIR"; exit 1; fi
if [ ! -f "$GTF" ]; then echo "ERROR: GTF annotation not found: $GTF"; exit 1; fi

echo "Input and reference files checked successfully."

# =========================
# Output setting
# =========================

BASE_DIR=$(dirname "$R1")

SAMPLE=$(basename "$R1")
SAMPLE=${SAMPLE%.fq.gz}
SAMPLE=${SAMPLE%.fastq.gz}
SAMPLE=${SAMPLE%.filtered.1}
SAMPLE=${SAMPLE%_1}
SAMPLE=${SAMPLE%_R1}

OUT_DIR="${BASE_DIR}/${SAMPLE}_csRNA_pipeline"
mkdir -p "$OUT_DIR"

LOG_FILE="${OUT_DIR}/${SAMPLE}.pipeline.log"

exec > >(tee -a "$LOG_FILE") 2>&1

echo "======================================="
echo "csRNA-seq pipeline started"
echo "Time   : $(date)"
echo "Sample : $SAMPLE"
echo "R1     : $R1"
echo "R2     : $R2"
echo "Output : $OUT_DIR"
echo "======================================="


# ============================================================
# Step 0. Merge paired-end reads
# ============================================================

echo
echo "[0/10] fastp merge paired-end reads"

fastp \
  -i "$R1" \
  -I "$R2" \
  --merge \
  --merged_out "${OUT_DIR}/${SAMPLE}_merged.fq.gz" \
  --out1 "${OUT_DIR}/${SAMPLE}_unmerged_R1.fq.gz" \
  --out2 "${OUT_DIR}/${SAMPLE}_unmerged_R2.fq.gz" \
  --thread "$THREADS" \
  --html "${OUT_DIR}/${SAMPLE}.fastp_report.html" \
  --json "${OUT_DIR}/${SAMPLE}.fastp_report.json"


# ============================================================
# Step 1. Extract cell barcode and UMI
# ============================================================

echo
echo "[1/10] Extract barcode and UMI"

umi_tools extract \
  --ignore-read-pair-suffixes \
  --extract-method=regex \
  --bc-pattern='^(?P<discard_0>ACAGGAAACTCATGGTGCGT)(?P<cell_1>.{9})(?P<discard_1>AATG)(?P<cell_2>.{9})(?P<discard_2>CCAC)(?P<cell_3>.{9})(?P<umi_1>.{8}).*' \
  --whitelist="$WHITELIST" \
  --umi-separator="_" \
  -I "${OUT_DIR}/${SAMPLE}_merged.fq.gz" \
  -S "${OUT_DIR}/${SAMPLE}_CB_extract.fq.gz"


# ============================================================
# Step 2. Remove adapter
# ============================================================

echo
echo "[2/10] Remove adapter"

cutadapt \
  -g TATAATCACGACTCCAC \
  -a CTGGAGGCTAGCGTAGATAG \
  -m 20 \
  -O 10 \
  --discard-untrimmed \
  -o "${OUT_DIR}/${SAMPLE}_CB_extract_adapter_trim.fq.gz" \
  "${OUT_DIR}/${SAMPLE}_CB_extract.fq.gz" \
  > "${OUT_DIR}/${SAMPLE}.cutadapt_adapter.log"


# ============================================================
# Step 3. Remove primer and polyT/A
# ============================================================

echo
echo "[3/10] Remove primer and polyT/A"

cutadapt \
  -g "GTGAGACAT{18};min_overlap=15" \
  -g "GTGAGACAT{10};min_overlap=10" \
  -g "ACAGGAAACTCATGGTGCGT;min_overlap=10" \
  -g "TATAATCACGACTCCACAC;min_overlap=10" \
  -g "T{18};min_overlap=10" \
  -g "T{10};min_overlap=6" \
  -m 20 \
  -n 5 \
  -o "${OUT_DIR}/${SAMPLE}_CB_extract_adapter_primer_trim.fq.gz" \
  "${OUT_DIR}/${SAMPLE}_CB_extract_adapter_trim.fq.gz" \
  > "${OUT_DIR}/${SAMPLE}.cutadapt_primer.log"


# ============================================================
# Step 4. Collapse PCR duplicates
# ============================================================

echo
echo "[4/10] Collapse PCR duplicates"

cat > "${OUT_DIR}/collapse_duplicates.py" << 'EOF'
import gzip
import sys
from collections import defaultdict

def collapse_pcr_duplicates(input_fq, output_fq):
    cb_umi_dict = defaultdict(lambda: defaultdict(list))
    total = 0

    with gzip.open(input_fq, "rt") as f:
        while True:
            h = f.readline().strip()
            if not h:
                break

            s = f.readline().strip()
            p = f.readline().strip()
            q = f.readline().strip()

            total += 1

            parts = h.split("_")

            if len(parts) >= 3:
                cb_umi = f"{parts[1]}_{parts[2]}"

                if s not in cb_umi_dict[cb_umi]:
                    cb_umi_dict[cb_umi][s] = [0, h, q]

                cb_umi_dict[cb_umi][s][0] += 1

    kept = 0

    with gzip.open(output_fq, "wt") as out:
        for cb_umi, seqs in cb_umi_dict.items():
            best_seq = max(seqs.keys(), key=lambda x: seqs[x][0])
            count, header, qual = seqs[best_seq]

            out.write(f"{header}\n")
            out.write(f"{best_seq}\n")
            out.write("+\n")
            out.write(f"{qual}\n")

            kept += 1

    print(f"PCR duplicate collapsing finished: {total} reads -> {kept} reads")

if __name__ == "__main__":
    collapse_pcr_duplicates(sys.argv[1], sys.argv[2])
EOF

python "${OUT_DIR}/collapse_duplicates.py" \
  "${OUT_DIR}/${SAMPLE}_CB_extract_adapter_primer_trim.fq.gz" \
  "${OUT_DIR}/${SAMPLE}_dedup.fq.gz"


# ============================================================
# Step 5. STAR mapping
# ============================================================

echo
echo "[5/10] STAR mapping"

STAR \
  --runThreadN "$THREADS" \
  --genomeDir "$GENOME_DIR" \
  --readFilesIn "${OUT_DIR}/${SAMPLE}_dedup.fq.gz" \
  --readFilesCommand zcat \
  --outFilterMismatchNmax 10 \
  --alignIntronMax 1 \
  --outFilterMatchNmin 0 \
  --outFilterMultimapNmax 100 \
  --outMultimapperOrder Random \
  --outSAMmultNmax 1 \
  --outFilterScoreMinOverLread 0.5 \
  --outFilterMatchNminOverLread 0.5 \
  --alignEndsType Local \
  --outSAMtype BAM SortedByCoordinate \
  --outFileNamePrefix "${OUT_DIR}/${SAMPLE}."


# ============================================================
# Step 6. featureCounts gene assignment
# ============================================================

echo
echo "[6/10] featureCounts gene assignment"

featureCounts \
  -F GTF \
  -O \
  --largestOverlap \
  -M \
  --fraction \
  -a "$GTF" \
  -o "${OUT_DIR}/${SAMPLE}.gene_assignments.txt" \
  -R BAM \
  -s 0 \
  "${OUT_DIR}/${SAMPLE}.Aligned.sortedByCoord.out.bam"


# ============================================================
# Step 7. Swap CB and UMI in read name
# ============================================================

echo
echo "[7/10] Swap CB and UMI"

samtools view -h \
  "${OUT_DIR}/${SAMPLE}.Aligned.sortedByCoord.out.bam.featureCounts.bam" | \
awk 'BEGIN{OFS="\t"}
{
    if ($0 ~ /^@/) {
        print $0
    } else {
        split($1, a, "_")

        if (length(a) >= 3) {
            cb = a[1]
            umi = a[2]

            rest = ""
            for (i = 3; i <= length(a); i++) {
                if (i == 3) {
                    rest = a[i]
                } else {
                    rest = rest "_" a[i]
                }
            }

            $1 = umi "_" cb "_" rest
        }

        print $0
    }
}' | \
samtools view -bS - \
  > "${OUT_DIR}/${SAMPLE}.featureCounts.swap_cb_umi.bam"


# ============================================================
# Step 8. Sort and index BAM
# ============================================================

echo
echo "[8/10] Sort and index BAM"

samtools sort \
  "${OUT_DIR}/${SAMPLE}.featureCounts.swap_cb_umi.bam" \
  -o "${OUT_DIR}/${SAMPLE}.featureCounts.sorted.bam"

samtools index \
  "${OUT_DIR}/${SAMPLE}.featureCounts.sorted.bam"


# ============================================================
# Step 9. UMI count
# ============================================================

echo
echo "[9/10] UMI count"

umi_tools count \
  --extract-umi-method=read_id \
  --per-gene \
  --per-cell \
  --wide-format-cell-counts \
  --gene-tag=XT \
  -I "${OUT_DIR}/${SAMPLE}.featureCounts.sorted.bam" \
  -S "${OUT_DIR}/${SAMPLE}.count_matrix.tsv"


# ============================================================
# Finished
# ============================================================

echo
echo "======================================="
echo "Pipeline finished successfully!"
echo "Finish time: $(date)"
echo
echo "Final count matrix:"
echo "${OUT_DIR}/${SAMPLE}.count_matrix.tsv"
echo
echo "Log file:"
echo "$LOG_FILE"
echo "======================================="