#!/usr/bin/env bash
set -euo pipefail

if [ "$#" -lt 3 ] || [ "$#" -gt 4 ]; then
    echo "Usage: bash scripts/build_star_index.sh <mm39.fa> <annotation.gtf> <output_dir> [threads]"
    exit 1
fi

FASTA="$1"
GTF="$2"
OUTDIR="$3"
THREADS="${4:-12}"

[ -f "$FASTA" ] || { echo "ERROR: Genome FASTA not found: $FASTA"; exit 1; }
[ -f "$GTF" ] || { echo "ERROR: Annotation GTF not found: $GTF"; exit 1; }

mkdir -p "$OUTDIR"

STAR --runMode genomeGenerate \
    --runThreadN "$THREADS" \
    --genomeDir "$OUTDIR" \
    --genomeFastaFiles "$FASTA" \
    --sjdbGTFfile "$GTF" \
    --sjdbOverhang 149

echo "STAR index generated successfully: $OUTDIR"