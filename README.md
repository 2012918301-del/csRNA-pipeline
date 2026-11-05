# csRNA-seq Processing Pipeline

A Linux command-line workflow for processing paired-end cell-surface RNA sequencing (csRNA-seq) reads into a **cell-barcode × gene UMI count matrix**. The workflow is tailored to the **BD Rhapsody-style barcode structure used in this study** and is not a general-purpose pipeline for other library designs.

The pipeline performs paired-read merging, barcode/UMI extraction, adapter and primer trimming, PCR duplicate collapsing, STAR alignment, featureCounts gene assignment, and UMI counting. A 100,000-read-pair mouse demo is included.

## 1. Repository contents

```text
csRNA-pipeline/
├── README.md
├── environment.yml
├── workflow/
│   └── run_csRNA_pipeline.sh
├── barcode_reference/
│   ├── CB1_384.txt
│   ├── CB2_384.txt
│   ├── CB3_384.txt
│   └── generate_whitelist.py
├── gtf/
│   └── gencode_annotation_simple_total_sorted_fixed.gtf
├── STAR_index/
│   └── build_star_index.sh
└── demo/
    ├── demo_R1.fq.gz
    └── demo_R2.fq.gz
```

The complete barcode whitelist, mouse genome FASTA, and STAR index are **generated or downloaded locally** and are not stored in the repository. The `STAR_index/build_star_index.sh` script is included to build the index locally; the generated index itself is not distributed.

## 2. Quick start

### 2.1 Install dependencies

Requires a Linux x86-64 system, Conda (or compatible package manager), sufficient disk space, and at least **32 GB RAM recommended for the tested mouse reference**. No GPU is required.

```bash
git clone https://github.com/2012918301-del/csRNA-pipeline.git
cd csRNA-pipeline
conda env create -f environment.yml
conda activate csrna_pipeline
```

The environment installs Python, fastp, Cutadapt, STAR, Subread/featureCounts, SAMtools, and UMI-tools. The workflow also uses standard Bash utilities including `awk`, `tee`, and `zcat`.

Versions in the previously tested environment: Python 3.12.4, fastp 1.3.6, Cutadapt 5.2, STAR 2.7.11b, featureCounts 2.1.1, SAMtools 1.23.1, UMI-tools 1.1.6, and GNU Awk 5.1.0. `environment.yml` specifies packages but does not pin all exact versions; verify the installed versions if exact software-level reproduction is required.

### 2.2 Generate the cell-barcode whitelist

Each cell barcode comprises **CB1 (9 nt) + CB2 (9 nt) + CB3 (9 nt)**. Each position has its **own distinct set of 384 sequences**, supplied in `barcode_reference/`. The whitelist is their Cartesian product (**384³ = 56,623,104 possible 27-nt barcodes**, one per line).

```bash
python barcode_reference/generate_whitelist.py
wc -l barcode_reference/whitelist_bd_combined.txt
```

Expected line count: `56623104`. The file is approximately 1.6 GB; allow sufficient storage space and do **not** commit it to Git. The barcode sets must match the library design; they are not interchangeable with barcodes from other platforms.

### 2.3 Prepare the mm39 reference genome and STAR index

Download the **mouse GRCm39 (mm39) genome FASTA** from an official genome resource (for example, [GENCODE mouse](https://www.gencodegenes.org/mouse/)). Use a FASTA whose chromosome/contig identifiers match those in the provided GTF. Record the FASTA release and checksum for exact reproduction.

This repository provides the **study-specific GRCm39 annotation GTF**, `gtf/gencode_annotation_simple_total_sorted_fixed.gtf`, including additional small-RNA annotations. Use this same GTF for both STAR index generation and featureCounts gene assignment:

```bash
bash STAR_index/build_star_index.sh \
  /path/to/mm39.fa \
  gtf/gencode_annotation_simple_total_sorted_fixed.gtf \
  reference/mm39_STAR_index \
  12
```

The index-building script uses `STAR --runMode genomeGenerate` with `--sjdbOverhang 149`, 12 threads by default, and the supplied FASTA/GTF/output paths. Index generation is performed once; the resulting directory is reused for samples.

### 2.4 Run the demonstration dataset

Run from the repository root after generating the whitelist and STAR index:

```bash
bash workflow/run_csRNA_pipeline.sh \
  demo/demo_R1.fq.gz \
  demo/demo_R2.fq.gz \
  barcode_reference/whitelist_bd_combined.txt \
  reference/mm39_STAR_index \
  gtf/gencode_annotation_simple_total_sorted_fixed.gtf \
  12
```

`12` is the optional CPU-thread argument (default: 12). Output is written next to the input FASTQ files:

```text
demo/demo_csRNA_pipeline/demo.count_matrix.tsv
demo/demo_csRNA_pipeline/demo.pipeline.log
demo/demo_csRNA_pipeline/demo.fastp_report.html
demo/demo_csRNA_pipeline/demo.fastp_report.json
```

A normal completion prints `Pipeline finished successfully!` in the log. Check:

```bash
tail -n 20 demo/demo_csRNA_pipeline/demo.pipeline.log
head -n 3 demo/demo_csRNA_pipeline/demo.count_matrix.tsv
```

The original 100,000-read-pair demo was reported to complete in approximately **64 seconds** using 12 CPU threads and approximately **26 GB peak memory** on a Rocky Linux 9.4 x86-64 server; runtime and results may vary with the reference, environment, and hardware. This timing does not necessarily include building the STAR index or whitelist.

## 3. Run on your own data

Inputs must be matching **paired-end gzipped FASTQ** files produced with the supported library design. The argument order is fixed:

```bash
bash workflow/run_csRNA_pipeline.sh \
  <R1.fq.gz> <R2.fq.gz> \
  <whitelist.txt> <STAR_index_directory> <annotation.gtf> [threads]
```

For example:

```bash
bash workflow/run_csRNA_pipeline.sh \
  /data/sample_R1.fq.gz /data/sample_R2.fq.gz \
  barcode_reference/whitelist_bd_combined.txt \
  reference/mm39_STAR_index \
  gtf/gencode_annotation_simple_total_sorted_fixed.gtf \
  12
```

The sample identifier is derived from the R1 filename (supports `_R1`, `_1`, and `.filtered.1` suffixes). The pipeline creates `<input_directory>/<sample>_csRNA_pipeline/`. Run different samples separately. Existing output directories may be reused and files overwritten; use a clean input/output location for a fresh run.

## 4. Processing steps and key settings

| Step | Tool | Operation / relevant parameters |
|---|---|---|
| 0 | `fastp` | Merge paired reads (`--merge`); **only merged reads** are passed downstream; unmerged reads are saved. |
| 1 | `umi_tools extract` | Regex extraction of three 9-nt cell-barcode segments and one 8-nt UMI; validate using the combined whitelist. |
| 2 | `cutadapt` | Trim 5′ `TATAATCACGACTCCAC` and 3′ `CTGGAGGCTAGCGTAGATAG`; minimum length 20; overlap ≥10; discard untrimmed reads. |
| 3 | `cutadapt` | Remove library-specific primer and poly(T)-rich sequences; minimum length 20; up to 5 adapter-removal rounds. |
| 4 | Embedded Python | Within each cell-barcode/UMI group, retain the most frequently observed insert sequence (sequence-based PCR duplicate collapsing). |
| 5 | `STAR` | Align with `--alignIntronMax 1`, `--outFilterMultimapNmax 100`, `--outSAMmultNmax 1`, local alignment, coordinate-sorted BAM. |
| 6 | `featureCounts` | Unstranded GTF assignment (`-s 0`, `-O`, `--largestOverlap`, `-M`, `--fraction`, `-R BAM`). |
| 7–8 | `awk`, `samtools` | Reformat CB/UMI read-name order; create sorted and indexed BAM. |
| 9 | `umi_tools count` | `--per-gene --per-cell --wide-format-cell-counts --gene-tag=XT`; output the gene-by-cell matrix. |

The barcode/UMI extraction pattern is:

```text
ACAGGAAACTCATGGTGCGT – CB1(9) – AATG – CB2(9) – CCAC – CB3(9) – UMI(8) – insert
```

Refer to [`workflow/run_csRNA_pipeline.sh`](workflow/run_csRNA_pipeline.sh) for the **complete executable parameter definitions**; this table is a summary and should not be treated as a replacement for the script.

## 5. Output files and downstream use

The **primary output** is `<sample>.count_matrix.tsv`, written by UMI-tools in wide format, with gene identifiers as rows and cell barcodes as columns (gene × cell orientation). Matrix entries represent deduplicated UMI counts.

Important additional files in `<sample>_csRNA_pipeline/` include:

| File / suffix | Description |
|---|---|
| `.count_matrix.tsv` | Final UMI count matrix (gene × cell). |
| `.pipeline.log` | Step-by-step execution log. |
| `.fastp_report.html`, `.fastp_report.json` | Read-merging and QC reports. |
| `_dedup.fq.gz` | Reads after sequence-based duplicate collapsing. |
| `.Aligned.sortedByCoord.out.bam` | STAR alignment. |
| `.gene_assignments.txt` | featureCounts gene-assignment summary. |
| `.featureCounts.sorted.bam` and `.bai` | Processed and indexed BAM used for UMI counting. |

Read and inspect the matrix, without confusing gene rows with cell columns:

```python
import pandas as pd
m = pd.read_csv('demo/demo_csRNA_pipeline/demo.count_matrix.tsv', sep='\t', index_col=0)
print('Genes:', m.shape[0], 'Barcodes:', m.shape[1])
print('Total UMI counts:', m.to_numpy().sum())
print('Nonzero gene–barcode pairs:', (m.to_numpy() != 0).sum())
```

**Detected barcodes are not automatically high-quality cells.** The workflow does not perform final cell calling or matched intracellular scRNA-seq QC. When matched scRNA-seq data are available, users may retain shared barcodes after appropriate independent cell-level QC. The 100,000-read-pair demo is intended to validate processing, **not** for biological interpretation.

## 6. Troubleshooting and limitations

- **Missing input/reference file:** Confirm all paths and read permissions; the workflow checks the five required inputs before execution.
- **Conda installation fails:** Check Conda channels and verify executable availability with `fastp --version`, `STAR --version`, `featureCounts -v`, `umi_tools --version` and `samtools --version`.
- **Whitelist generation is slow or runs out of disk space:** The Cartesian product contains 56.6 million lines; ensure adequate free space. Do not upload the expanded file to GitHub.
- **STAR index generation fails or uses too much memory:** Check FASTA/GTF compatibility, available memory, and STAR version. Building the index may require more memory than processing the demo.
- **Few reads or an empty matrix:** Review fastp, Cutadapt, STAR, and featureCounts reports; verify the library structure, whitelist, reference assembly, and annotation. Do not assume mismatched library designs are supported.
- **Interrupted/repeated run:** Inspect `<sample>.pipeline.log`; rerun from clean input/output locations to avoid mixing old intermediate files.

The pipeline is CPU-based, assumes the specific barcode/primer design described above, uses only merged read pairs, and does not itself provide cell-type annotation, differential expression, or cell–cell interaction inference. Parameter changes may be needed for other csRNA-seq protocols.

## 7. Citation

When using this workflow, cite the associated study and relevant underlying tools (fastp, UMI-tools, Cutadapt, STAR, featureCounts and SAMtools). Include the repository URL and commit ID in reproducibility reports. The study-specific citation should be added when available.
