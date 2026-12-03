# rnaseq-de-nf

[![Pipeline CI](https://github.com/AbdulmoizTalpur/rnaseq-de-nf/actions/workflows/ci.yml/badge.svg)](https://github.com/AbdulmoizTalpur/rnaseq-de-nf/actions/workflows/ci.yml)
[![Nextflow](https://img.shields.io/badge/nextflow%20DSL2-%E2%89%A524.04.0-23aa62.svg)](https://www.nextflow.io/)
[![Docker](https://img.shields.io/badge/container-Docker%20%2F%20BioContainers-2496ED.svg)](https://www.docker.com/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

A production-style, containerized **Nextflow (DSL2)** workflow for end-to-end **Bulk RNA-seq Differential Expression** analysis — taking raw FASTQ reads and a reference transcriptome through QC, adapter trimming, transcript quantification, MultiQC aggregation, and DESeq2 statistical modeling into a self-contained interactive HTML report.

---

## Architecture

```mermaid
flowchart LR
    SS["samplesheet.csv"] --> VAL["VALIDATE_SAMPLESHEET<br/>(Python)"]
    VAL --> FQC["FASTQC<br/>(Raw Read QC)"]
    VAL --> FP["FASTP<br/>(Adapter & Quality Trimming)"]
    TX["Transcriptome FASTA"] --> IDX["SALMON_INDEX<br/>(Quasi-mapping Index)"]
    FP --> QUANT["SALMON_QUANT<br/>(Transcript Quantification)"]
    IDX --> QUANT
    FQC --> MQC["MULTIQC<br/>(multiqc_report.html)"]
    FP --> MQC
    QUANT --> MQC
    QUANT --> DE["DESEQ2_REPORT<br/>(tximport + DESeq2 + ashr + Rmd)"]
    TX2G["tx2gene.tsv"] --> DE
    DE --> HTML["deseq2_report.html<br/>+ CSV / JSON Outputs"]
```

---

## Key Engineering Highlights

- **Modular Nextflow DSL2 (nf-core style)**: Isolated per-process modules (`modules/local/`), `check_max()` resource capping, `publishDir` routing (`conf/modules.config`), and automatic `software_versions.yml` + execution trace/timeline/DAG reporting.
- **100% Containerized Execution**:
  - Pinned BioContainers from Quay.io for `FastQC`, `fastp`, `Salmon`, and `MultiQC` (`data/test/verified_containers.json`).
  - Reproducible custom Micromamba container (`docker/deseq2/Dockerfile`) bundling R 4.4, `DESeq2`, `tximport`, `ashr`, `rmarkdown`, `pandoc`, `pheatmap`, `ggplot2`, `ggrepel`, and `DT`.
- **Automated Dual HTML Reporting**:
  - **`multiqc_report.html`**: Aggregated FastQC, fastp trimming, Salmon mapping rates, and pipeline software versions.
  - **`deseq2_report.html`**: Self-contained R Markdown report with KPI summary cards, library-size QC, PCA, sample Euclidean distance heatmap, ashr-shrunk MA plot, labeled volcano plot, top-30 gene Z-score heatmap, and searchable `DT::datatable`.
- **Real Public CI Dataset (< 20 MB)**: Subsampled from NCBI GEO **`GSE110004`** (`PRJNA421472`) + Ensembl Release 113 *S. cerevisiae* R64-1-1 reference (`17.06 MB` total), enabling full end-to-end Docker execution on GitHub Actions on every push.

---

## Quickstart

### 1. Run the Built-in Test Dataset

Prerequisites: **Java 17+**, **Nextflow ≥ 24.04.0**, and **Docker**.

```bash
# 1. Build the custom DESeq2 reporting container locally
docker build -t rnaseq-de-deseq2:1.0.0 docker/deseq2

# 2. Run the pipeline end-to-end on the bundled GSE110004 yeast dataset
nextflow run main.nf -profile test,docker --outdir results
```

> **Windows users:** Run Nextflow and Docker from inside **WSL2 (Ubuntu)** with Docker Desktop's WSL2 integration enabled so container volume mounts and UID mapping (`-u $(id -u):$(id -g)`) run natively.

### 2. Run on Your Own Bulk RNA-seq Data

```bash
nextflow run main.nf -profile docker \
    --input path/to/samplesheet.csv \
    --transcriptome_fasta path/to/transcriptome.cdna.fa.gz \
    --tx2gene path/to/tx2gene.tsv \
    --reference_condition control \
    --treatment_condition treated \
    --outdir results_study
```

If you already built a Salmon index, pass `--salmon_index path/to/salmon_index` instead of `--transcriptome_fasta` to skip indexing.

---

## Input Formats

### Samplesheet (`--input`)

Comma-separated CSV with required header `sample,condition,fastq_1,fastq_2`. Leave `fastq_2` blank for single-end reads. Each condition must include at least 2 biological replicates.

```csv
sample,condition,fastq_1,fastq_2
RAP1_UNINDUCED_REP1,rap1_uninduced,data/test/fastq/RAP1_UNINDUCED_REP1_1.fastq.gz,data/test/fastq/RAP1_UNINDUCED_REP1_2.fastq.gz
RAP1_UNINDUCED_REP2,rap1_uninduced,data/test/fastq/RAP1_UNINDUCED_REP2_1.fastq.gz,data/test/fastq/RAP1_UNINDUCED_REP2_2.fastq.gz
RAP1_DEPLETED_REP1,rap1_depleted,data/test/fastq/RAP1_DEPLETED_REP1_1.fastq.gz,data/test/fastq/RAP1_DEPLETED_REP1_2.fastq.gz
RAP1_DEPLETED_REP2,rap1_depleted,data/test/fastq/RAP1_DEPLETED_REP2_1.fastq.gz,data/test/fastq/RAP1_DEPLETED_REP2_2.fastq.gz
```

### Transcript-to-Gene Mapping (`--tx2gene`)

Tab-separated TSV with header `transcript_id\tgene_id\tgene_symbol` (`gene_symbol` is optional; falls back to `gene_id` if omitted).

---

## Parameters

| Parameter | Default | Description |
| :--- | :--- | :--- |
| `--input` | `null` | Path to CSV samplesheet (`sample,condition,fastq_1,fastq_2`) |
| `--transcriptome_fasta` | `null` | Path to reference cDNA FASTA (`.fa` or `.fa.gz`) |
| `--salmon_index` | `null` | Optional pre-built Salmon index directory (skips `SALMON_INDEX`) |
| `--tx2gene` | `null` | Path to transcript-to-gene mapping TSV |
| `--reference_condition` | `""` | Baseline condition level for DESeq2 contrast (defaults to first alphabetically) |
| `--treatment_condition` | `""` | Target condition level for DESeq2 contrast |
| `--padj_cutoff` | `0.05` | Adjusted p-value threshold for DEG classification |
| `--lfc_cutoff` | `1.0` | Absolute $\log_2$ fold-change threshold for DEG classification |
| `--salmon_kmer` | `31` | K-mer length used when building the Salmon index |
| `--salmon_lib_type` | `'A'` | Salmon library type (`A` = automatic detection) |
| `--salmon_gc_bias` | `false` | Enable Salmon `--gcBias` fragment GC bias correction |
| `--outdir` | `'results'` | Output directory for published pipeline artifacts |
| `--max_cpus` | `4` | Maximum CPUs allocated to any process |
| `--max_memory` | `'12.GB'` | Maximum memory allocated to any process |
| `--max_time` | `'4.h'` | Maximum wall time allocated to any process |

---

## Output Directory Layout

```text
results/
├── deseq2/
│   ├── deseq2_report.html             # Self-contained interactive R Markdown DE report
│   ├── deseq2_results_all.csv         # Full DESeq2 results (raw & ashr-shrunk LFC)
│   ├── deseq2_results_significant.csv # Filtered significant DEGs
│   ├── normalized_counts.csv          # DESeq2 size-factor normalized gene counts
│   ├── tpm_counts.csv                 # Gene-level TPM abundance matrix (tximport)
│   └── deseq2_summary.json            # Machine-readable run & DEG summary metrics
├── multiqc/
│   ├── multiqc_report.html            # Aggregated QC report (FastQC + fastp + Salmon)
│   └── multiqc_data/                  # Parsed MultiQC JSON/TSV statistics
├── qc/fastqc/                         # Per-sample raw read FastQC HTML & ZIP reports
├── trimmed/                           # fastp trimmed FASTQs, JSON, and HTML reports
├── salmon/
│   ├── index/                         # Built Salmon transcriptome index
│   └── quant/                         # Per-sample Salmon quant.sf directories
└── pipeline_info/
    ├── validated_samplesheet.csv      # Normalized, validated samplesheet
    ├── software_versions.yml          # Exact container tool & R package versions
    ├── execution_report.html          # Nextflow resource & task execution report
    ├── execution_timeline.html        # Nextflow timeline visualization
    ├── execution_trace.txt            # Per-task CPU/memory/runtime trace
    └── pipeline_dag.html              # Mermaid workflow DAG
```

---

## Test Dataset Provenance

The bundled CI test dataset (`17.06 MB` total across `data/test/`) is derived from real public sequencing data:

- **GEO / BioProject**: `GSE110004` / `PRJNA421472` (*Saccharomyces cerevisiae* Rap1-AID polyA RNA-seq; Wu et al., *Cell*, 2018)
- **Samples**: `RAP1_UNINDUCED_REP1` (`SRR6357082`), `RAP1_UNINDUCED_REP2` (`SRR6357083`) vs `RAP1_DEPLETED_REP1` (`SRR6357085`), `RAP1_DEPLETED_REP2` (`SRR6357086`) — paired-end, subsampled to `30,000` read pairs per sample
- **Reference**: Ensembl Release 113 `Saccharomyces_cerevisiae.R64-1-1.cdna.all.fa.gz` (`6,612` transcripts)

Full file sizes, read counts, and SHA-256 checksums are documented in [data/test/PROVENANCE.md](data/test/PROVENANCE.md).

---

## Local Tests & Continuous Integration

Run the Python samplesheet validator unit tests locally:

```bash
python -m unittest discover -s tests -v
```

On every push and pull request, [`.github/workflows/ci.yml`](.github/workflows/ci.yml):
1. Runs unit tests, validates YAML configs, and verifies `data/test/` stays strictly under `20 MB`.
2. Builds `docker/deseq2/Dockerfile`, installs Java 17 + Nextflow `24.10`, runs `nextflow run main.nf -profile test,docker --outdir results_ci`, asserts all HTML/CSV/JSON outputs, and uploads the generated reports as workflow artifacts.
