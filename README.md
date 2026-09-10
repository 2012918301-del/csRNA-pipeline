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
Step 3. Remove primer and polyT/A sequences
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
sample_R1.fq.gz
sample_R2.fq.gz
```

The pipeline also accepts filenames such as:

```text
sample.filtered.1.fq.gz
sample.filtered.2.fq.gz
```

The provided demo data are:

```text
demo/demo_R1.fq.gz
demo/demo_R2.fq.gz
```

---

## 3. Required Reference Files

Before running the pipeline, prepare the following reference files.

### 3.1 Barcode whitelist

A barcode whitelist containing valid BD Rhapsody cell barcode combinations is required, for example:

```text
whitelist_bd_combined.txt
```

The whitelist is supplied to the pipeline as a command-line argument.

### 3.2 STAR genome index

A pre-built STAR genome index is required for genome alignment.

The pipeline and demo were tested with a mouse mm39-based STAR genome index using STAR v2.7.11b.

The STAR genome index directory is supplied to the pipeline as a command-line argument.

### 3.3 Gene annotation GTF file

A GTF annotation file corresponding to the reference genome is required for gene assignment with featureCounts.

The GTF file is supplied to the pipeline as a command-line argument.

### 3.4 Reference arguments

The reference files are specified when running the pipeline:

```bash
bash workflow/run_csRNA_pipeline.sh \
  <R1.fq.gz> \
  <R2.fq.gz> \
  <whitelist.txt> \
  <STAR_genome_dir> \
  <annotation.gtf> \
  [threads]
```

The STAR genome index and GTF annotation are not included in this repository because reference files and genome indices can be large. Users should prepare a genome index and matching annotation appropriate for their organism and analysis.

---

## 4. System Requirements

### 4.1 Operating system

The pipeline is designed for Linux systems.

The successful demo run reported in this README was performed on:

```text
Linux distribution: Rocky Linux 9.4 (Blue Onyx)
Kernel: 5.14.0-427.28.1.el9_4.x86_64
Architecture: x86_64
```


No GPU or other specialized accelerator is required.

### 4.2 Software dependencies and tested versions

The following software is required by `workflow/run_csRNA_pipeline.sh`.

| Software | Tested/specification version | Purpose |
|---|---:|---|
| fastp | 1.3.6 | Paired-end read merging and QC reports |
| UMI-tools | 1.1.6 | Barcode/UMI extraction and UMI-based quantification |
| cutadapt | **5.2** | Adapter, primer, and polyT/A trimming |
| STAR | 2.7.11b | Genome alignment |
| featureCounts (Subread) | 2.1.1 | Gene assignment |
| samtools | **1.23.1** | BAM processing, sorting, and indexing |
| Python | **3.12.4** | PCR duplicate collapsing |
| awk | **GNU Awk 5.1.0** | Read-name processing |

The versions listed above correspond to the clean Conda environment created from the provided `environment.yml` and used for the successful demo run.

The versions can be checked with:

```bash
fastp --version
umi_tools --version
cutadapt --version
STAR --version
featureCounts -v
samtools --version | head -1
python --version
awk --version | head -1
```

### 4.3 Hardware requirements

The pipeline is CPU-based and does not require non-standard hardware such as a GPU.

The provided demo was tested using 12 CPU threads. Peak memory usage during the complete demo run was approximately 26 GB, primarily reflecting the memory required for the STAR genome index. For the tested mouse reference configuration, a workstation with at least 32 GB RAM is recommended.

Memory requirements may vary with the reference genome and STAR index.

---

## 5. Installation

Conda is recommended for installing the required software.

### 5.1 Clone the repository

```bash
git clone https://github.com/2012918301-del/csRNA-pipeline.git
cd csRNA-pipeline
```

### 5.2 Create the Conda environment

The repository contains an `environment.yml` file. The environment can be created with:

```bash
conda env create -f environment.yml
```

Alternatively, the required environment can be created directly with:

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

Activate the environment:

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

### 5.4 Typical installation time

A fresh Conda environment was successfully created from the provided `environment.yml` in **35.85 seconds** in our tested Linux environment.

Installation time may vary depending on network speed, Conda package cache status, solver performance, and hardware configuration.

---

## 6. Demo Dataset

A small real csRNA-seq dataset is provided in the `demo/` directory to demonstrate the complete workflow:

```text
demo/
├── demo_R1.fq.gz
└── demo_R2.fq.gz
```

The demo dataset contains 100,000 paired-end reads subsampled from a mouse csRNA-seq library.

### 6.1 Run the demo

Before running the demo, prepare:

1. the BD Rhapsody barcode whitelist,
2. a STAR genome index, and
3. the corresponding GTF annotation file.

From the repository root directory, run:

```bash
bash workflow/run_csRNA_pipeline.sh \
  demo/demo_R1.fq.gz \
  demo/demo_R2.fq.gz \
  /path/to/whitelist_bd_combined.txt \
  /path/to/STAR_index \
  /path/to/annotation.gtf \
  12
```

The final `threads` argument is optional. If omitted, the pipeline uses 12 threads by default.

### 6.2 Expected output

A successful run creates:

```text
demo/demo_csRNA_pipeline/
```

The primary output is the cell × gene UMI count matrix:

```text
demo/demo_csRNA_pipeline/demo.count_matrix.tsv
```

Additional intermediate FASTQ/BAM files, quality-control reports, gene-assignment files, and a pipeline log are generated in the same output directory.

A successful execution ends with:

```text
Pipeline finished successfully!
```

### 6.3 Expected demo runtime

The demo dataset was successfully processed from paired-end FASTQ input to the final count matrix in **1 min 4 s** in a clean Conda environment created from the provided `environment.yml`, using 12 CPU threads.

The measured wall-clock time was **1 min 3.91 s**, and peak memory usage was approximately **26 GB**.

On a modern Linux desktop/workstation with comparable CPU resources and sufficient RAM, the demo is expected to complete within a few minutes. Exact runtime depends on CPU performance, disk I/O, memory availability, and the STAR genome index.

---

## 7. Running on User Data

Give the workflow script execution permission:

```bash
chmod +x workflow/run_csRNA_pipeline.sh
```

General usage:

```bash
bash workflow/run_csRNA_pipeline.sh \
  <R1.fq.gz> \
  <R2.fq.gz> \
  <whitelist.txt> \
  <STAR_genome_dir> \
  <annotation.gtf> \
  [threads]
```

Example:

```bash
bash workflow/run_csRNA_pipeline.sh \
  sample_R1.fq.gz \
  sample_R2.fq.gz \
  /path/to/whitelist_bd_combined.txt \
  /path/to/STAR_index \
  /path/to/annotation.gtf \
  12
```

The number of threads is optional and defaults to 12.

For long-running jobs, the command can be executed using `nohup`:

```bash
nohup bash workflow/run_csRNA_pipeline.sh \
  sample_R1.fq.gz \
  sample_R2.fq.gz \
  /path/to/whitelist_bd_combined.txt \
  /path/to/STAR_index \
  /path/to/annotation.gtf \
  12 > sample.run.log 2>&1 &
```

Check running progress:

```bash
tail -f sample.run.log
```

---

## 8. Output Files

For an input file named:

```text
sample_R1.fq.gz
```

the pipeline creates:

```text
sample_csRNA_pipeline/
```

Main output files include:

```text
sample_merged.fq.gz
sample_unmerged_R1.fq.gz
sample_unmerged_R2.fq.gz
sample_CB_extract.fq.gz
sample_CB_extract_adapter_trim.fq.gz
sample_CB_extract_adapter_primer_trim.fq.gz
sample_dedup.fq.gz
sample.Aligned.sortedByCoord.out.bam
sample.gene_assignments.txt
sample.featureCounts.sorted.bam
sample.featureCounts.sorted.bam.bai
sample.count_matrix.tsv
sample.pipeline.log
sample.fastp_report.html
sample.fastp_report.json
```

The primary final output is:

```text
sample.count_matrix.tsv
```

---

## 9. Description of Each Step

### Step 0. Merge paired-end reads

The pipeline first uses `fastp --merge` to merge paired-end reads.

This step generates:

```text
sample_merged.fq.gz
```

Only merged reads are used in downstream analysis. Unmerged reads are retained for quality checking:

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

### Step 3. Remove primer and polyT/A sequences

A second round of `cutadapt` is used to remove primer sequences and polyT/A-rich sequences.

This step cleans csRNA-seq reads before genome alignment.

---

### Step 4. Collapse PCR duplicates

PCR duplicates are collapsed using a custom Python strategy.

Reads are first grouped by cell barcode and UMI. Within each cell-barcode/UMI group, identical sequences are counted and the most frequent sequence is retained.

This step reduces PCR amplification redundancy before alignment and quantification.

---

### Step 5. Read alignment

The submitted workflow script uses STAR for genome alignment.

#### 5.1 STAR alignment

Deduplicated reads are aligned to the mouse reference genome using STAR.

Important settings include:

```text
--alignIntronMax 1
--outFilterMultimapNmax 100
--outMultimapperOrder Random
--outSAMmultNmax 1
--outFilterScoreMinOverLread 0.5
--outFilterMatchNminOverLread 0.5
--alignEndsType Local
--outSAMtype BAM SortedByCoordinate
```

These settings restrict intron length, allow local alignment with soft clipping, retain reads with up to 100 valid mapping locations before one alignment is reported, and generate a coordinate-sorted BAM file.

#### 5.2 Optional Bowtie2 alternative

The GitHub documentation previously included Bowtie2 as an optional non-spliced alignment alternative. Bowtie2 is **not invoked by `workflow/run_csRNA_pipeline.sh` and is not required for the provided demo**.

If users choose to perform this optional alignment manually, a Bowtie2 genome index must be prepared separately. Because the submitted and tested workflow uses STAR, downstream demo instructions and reported runtime refer to STAR only.

---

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

This configuration permits reads overlapping multiple features and multimapping reads to be handled during gene assignment.

Gene assignment information is written to the BAM file and subsequently used by `umi_tools count`.

---

### Step 7. Reorder cell barcode and UMI in read name

The pipeline uses `awk` to reorder barcode and UMI fields in the read name so that the format is compatible with the downstream `umi_tools count` step.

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

## 10. Notes

1. This pipeline is designed for BD Rhapsody-style csRNA-seq data.
2. The barcode extraction pattern may need to be modified for other library structures.
3. The pipeline assumes that barcode and UMI information are stored in the read name after `umi_tools extract`.
4. The reference genome index and matching GTF annotation must be prepared before running the pipeline.
5. Large intermediate FASTQ and BAM files generated by the workflow should generally not be committed to the GitHub repository.
6. The generated count matrix contains all detected barcodes. For downstream analysis, the csRNA barcode set can be intersected with high-quality cell barcodes obtained from the matched scRNA-seq dataset after quality control. Only barcodes present in both datasets should then be retained for subsequent analyses.
7. The provided demo dataset is intended to test execution of the processing workflow and is not intended for biological interpretation.

---

## Repository Structure

```text
csRNA-pipeline/
├── demo/
│   ├── demo_R1.fq.gz
│   └── demo_R2.fq.gz
├── workflow/
│   └── run_csRNA_pipeline.sh
├── environment.yml
└── README.md
```
