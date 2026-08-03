# csRNA-seq Processing Pipeline

This repository provides a shell-based pipeline for processing paired-end csRNA-seq data and generating a cell × gene count matrix.

The pipeline starts from raw paired-end FASTQ files and performs read merging, barcode/UMI extraction, adapter and primer trimming, PCR duplicate collapsing, genome alignment, gene assignment, and UMI-based quantification.

---

## 1. Workflow Overview

The full processing workflow is:

```text
Paired-end FASTQ files
R1.fq.gz + R2.fq.gz
        |
        v
Step 0. Merge paired-end reads
fastp
        |
        v
Step 1. Extract cell barcode and UMI
umi_tools extract
        |
        v
Step 2. Remove sequencing adapters
cutadapt
        |
        v
Step 3. Remove primer and polyT sequences
cutadapt
        |
        v
Step 4. Collapse PCR duplicates
custom Python script
        |
        v
Step 5. Genome alignment
STAR
        |
        v
Step 6. Gene assignment
featureCounts
        |
        v
Step 7. Reorder cell barcode and UMI in read name
awk + samtools
        |
        v
Step 8. Sort and index BAM file
samtools
        |
        v
Step 9. Generate cell × gene count matrix
umi_tools count
```

The final output is:

```text
sample.count_matrix.tsv
```

---

## 2. Input Files

The pipeline requires paired-end FASTQ files:

```text
sample.filtered.1.fq.gz
sample.filtered.2.fq.gz
```

Example:

```text
Mc38-TumorT1.filtered.1.fq.gz
Mc38-TumorT1.filtered.2.fq.gz
```

---

## 3. Required Reference Files

Before running the pipeline, please prepare the following files:

### 3.1 Barcode whitelist

```text
whitelist_bd_combined.txt
```

This file contains valid BD Rhapsody cell barcode combinations.

In the script, modify:

```bash
WHITELIST="/path/to/whitelist_bd_combined.txt"
```

### 3.2 STAR genome index

The pipeline uses STAR for genome alignment.

In the script, modify:

```bash
GENOME_DIR="/path/to/STAR_index"
```

### 3.3 Gene annotation GTF file

The pipeline uses featureCounts for gene assignment.

In the script, modify:

```bash
GTF="/path/to/annotation.gtf"
```

---

## 4. Software Requirements

The following tools are required:

| Tool          | Purpose                                           |
| ------------- | ------------------------------------------------- |
| fastp         | Merge paired-end reads and generate QC reports    |
| umi_tools     | Extract barcode/UMI and generate UMI count matrix |
| cutadapt      | Remove adapters, primers, and polyT sequences     |
| STAR          | Align reads to the reference genome               |
| featureCounts | Assign reads to genes                             |
| samtools      | BAM processing, sorting, and indexing             |
| Python        | Run the PCR duplicate collapsing script           |
| awk           | Reorder barcode and UMI information in read names |

---

## 5. Environment Setup

We recommend using Conda to install the required software.

### 5.1 Create environment

```bash
conda create -n csrna_pipeline -y \
  python=3.9 \
  fastp \
  cutadapt \
  star \
  subread \
  samtools \
  umi_tools \
  -c bioconda \
  -c conda-forge
```

### 5.2 Activate environment

```bash
conda activate csrna_pipeline
```

### 5.3 Check installation

```bash
fastp --version
cutadapt --version
STAR --version
featureCounts -v
samtools --version
umi_tools --version
python --version
```

---

## 6. How to Run

First, give the script execution permission:

```bash
chmod +x run_csRNA_pipeline.sh
```

Run the pipeline:

```bash
bash run_csRNA_pipeline.sh \
  Mc38-TumorT1.filtered.1.fq.gz \
  Mc38-TumorT1.filtered.2.fq.gz
```

For long-running jobs, it is recommended to use `nohup`:

```bash
nohup bash run_csRNA_pipeline.sh \
  Mc38-TumorT1.filtered.1.fq.gz \
  Mc38-TumorT1.filtered.2.fq.gz \
  > Mc38-TumorT1.run.log 2>&1 &
```

Check running progress:

```bash
tail -f Mc38-TumorT1.run.log
```

---

## 7. Output Files

For an input sample named:

```text
Mc38-TumorT1.filtered.1.fq.gz
```

the pipeline will create an output directory similar to:

```text
Mc38-TumorT1_csRNA_pipeline/
```

Main output files include:

```text
Mc38-TumorT1_merged.fq.gz
Mc38-TumorT1_CB_extract.fq.gz
Mc38-TumorT1_CB_extract_adapter_trim.fq.gz
Mc38-TumorT1_CB_extract_adapter_primer_trim.fq.gz
Mc38-TumorT1_dedup.fq.gz
Mc38-TumorT1.Aligned.sortedByCoord.out.bam
Mc38-TumorT1.gene_assignments.txt
Mc38-TumorT1.featureCounts.sorted.bam
Mc38-TumorT1.featureCounts.sorted.bam.bai
Mc38-TumorT1.count_matrix.tsv
Mc38-TumorT1.pipeline.log
Mc38-TumorT1.fastp_report.html
Mc38-TumorT1.fastp_report.json
```

The final count matrix is:

```text
Mc38-TumorT1.count_matrix.tsv
```

---

## 8. Description of Each Step

### Step 0. Merge paired-end reads

The pipeline first uses `fastp --merge` to merge paired-end reads.

This step generates:

```text
sample_merged.fq.gz
```

Only the merged reads are used in the downstream analysis.

Unmerged reads are also saved for quality checking:

```text
sample_unmerged_R1.fq.gz
sample_unmerged_R2.fq.gz
```

---

### Step 1. Extract cell barcode and UMI

The pipeline uses `umi_tools extract` with a regular expression to extract BD Rhapsody-style cell barcodes and UMIs.

The barcode structure is:

```text
ACAGGAAACTCATGGTGCGT
cell_1: 9 bp
AATG
cell_2: 9 bp
CCAC
cell_3: 9 bp
UMI: 8 bp
insert sequence
```

The extracted cell barcode and UMI are stored in the read name for downstream UMI counting.

---

### Step 2. Remove adapters

The pipeline uses `cutadapt` to remove sequencing adapters:

```text
5' adapter: TATAATCACGACTCCAC
3' adapter: CTATCTACGCTAGCCTCCAG
```

Only reads with valid adapter trimming are retained.

---

### Step 3. Remove primer and polyT sequences

A second round of `cutadapt` is used to remove primer sequences and polyT tails.

This step is designed to clean csRNA-seq reads before genome alignment.

---

### Step 4. Collapse PCR duplicates

PCR duplicates are collapsed using a custom Python strategy.

Reads with the same:

```text
cell barcode + UMI + sequence
```

are grouped together.

For each cell barcode and UMI group, the most frequent sequence is retained.

This step reduces PCR amplification bias before alignment and quantification.

---

### Step 5. Read alignment

Deduplicated reads can be aligned to the mouse reference genome using either STAR or Bowtie2. STAR is used by default, while Bowtie2 can be used as an alternative for non-spliced alignment.

#### Option 1. STAR alignment

Deduplicated reads are aligned using STAR:

```bash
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
```

Important STAR settings include:

```text
--alignIntronMax 1
--outFilterMultimapNmax 100
--alignEndsType Local
--outSAMtype BAM SortedByCoordinate
```

These parameters disable spliced alignment, allow local alignment with soft clipping, retain reads with up to 100 valid mapping positions, and generate a coordinate-sorted BAM file. They are suitable for short csRNA-seq reads.

#### Option 2. Bowtie2 alignment

Bowtie2 can be used as an alternative non-spliced aligner:

```bash
bowtie2 \
  -p "$THREADS" \
  -x "$BOWTIE2_INDEX" \
  -U "${OUT_DIR}/${SAMPLE}_dedup.fq.gz" \
  --local \
  --very-sensitive-local \
  -k 1 \
  --seed 42 \
  2> "${OUT_DIR}/${SAMPLE}.bowtie2.log" \
| samtools view -@ "$THREADS" -bS - \
| samtools sort -@ "$THREADS" \
    -o "${OUT_DIR}/${SAMPLE}.bowtie2.sorted.bam"

samtools index "${OUT_DIR}/${SAMPLE}.bowtie2.sorted.bam"
```

The Bowtie2 genome index should be generated beforehand:

```bash
bowtie2-build mouse_reference.fa "${GENOME_DIR}/mouse_reference"
```

The corresponding index prefix is then defined as:

```bash
BOWTIE2_INDEX="${GENOME_DIR}/mouse_reference"
```

Important Bowtie2 settings include:

```text
--local
--very-sensitive-local
-k 1
```

The `--local` option allows soft clipping at read ends, similar to STAR's `--alignEndsType Local`. The `--very-sensitive-local` preset increases alignment sensitivity, while `-k 1` reports one alignment for each mapped read. Bowtie2 performs non-spliced alignment by default.

Note that Bowtie2 does not provide exact equivalents for all STAR filtering parameters. In particular, `-k 1` reports one alignment but does not reproduce STAR's `--outFilterMultimapNmax 100` behavior exactly. Therefore, STAR and Bowtie2 outputs may differ for highly multimapping reads.


### Step 6. Gene assignment with featureCounts

Aligned BAM files are assigned to genes using `featureCounts`.

The pipeline uses:

```text
-O
--largestOverlap
-M
--fraction
-R BAM
```

This allows reads overlapping multiple features or mapping to multiple locations to be handled during gene assignment.

The gene assignment information is written into the BAM file and later used by `umi_tools count`.

---

### Step 7. Reorder cell barcode and UMI in read name

The pipeline reorders the read name using `awk` so that the format is compatible with the downstream `umi_tools count` step.

The read name is converted from:

```text
CB_UMI_originalReadName
```

to:

```text
UMI_CB_originalReadName
```

---

### Step 8. Sort and index BAM

The BAM file is sorted and indexed using `samtools`.

This generates:

```text
sample.featureCounts.sorted.bam
sample.featureCounts.sorted.bam.bai
```

---

### Step 9. Generate count matrix

The final cell × gene count matrix is generated using:

```bash
umi_tools count \
  --extract-umi-method=read_id \
  --per-gene \
  --per-cell \
  --wide-format-cell-counts \
  --gene-tag=XT
```

The final output is:

```text
sample.count_matrix.tsv
```

---

## 9. Notes

1. This pipeline is designed for BD Rhapsody-style csRNA-seq data.
2. The barcode extraction pattern may need to be modified for other library structures.
3. The pipeline assumes that barcode and UMI information are stored in the read name after `umi_tools extract`.
4. The reference genome index and GTF annotation must be prepared before running the pipeline.
5. Large intermediate files such as FASTQ and BAM files should not be uploaded to GitHub.
6. The generated count matrix contains all detected barcodes. For downstream analysis, it is recommended to intersect the csRNA barcode set with the high-quality cell barcodes obtained from the matched scRNA-seq dataset after quality control. Only barcodes present in both datasets should be retained for subsequent analyses.
---
