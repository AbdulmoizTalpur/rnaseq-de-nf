# Test Dataset Provenance

This directory contains a lightweight, real public RNA-seq test dataset (< 20 MB total) used for local verification and GitHub Actions end-to-end CI.

## Source Studies & Reference

- **GEO Series:** `GSE110004` (*Saccharomyces cerevisiae* Rap1 auxin-inducible degron / wild-type RNA-seq; Wu et al., *Cell*, 2018)
- **ENA / SRA BioProject:** `PRJNA421472`
- **Sequencing Layout:** `PAIRED`
- **Subsampled Reads per Sample:** `30,000`
- **Reference Transcriptome:** Ensembl Release `113` (`https://ftp.ensembl.org/pub/release-113/fasta/saccharomyces_cerevisiae/cdna/Saccharomyces_cerevisiae.R64-1-1.cdna.all.fa.gz`)
- **Transcript-to-Gene Mappings:** `6,612` transcripts (`data/test/reference/tx2gene.tsv`)
- **Total Size (`data/test/`):** `17.06 MB` (`17,889,192` bytes)

## Selected Samples

| Sample | Condition | ENA Run | Sample Accession | Reads |
| :--- | :--- | :--- | :--- | ---: |
| `RAP1_UNINDUCED_REP1` | `rap1_uninduced` | `SRR6357082` | `SAMN08143844` | 30,000 |
| `RAP1_UNINDUCED_REP2` | `rap1_uninduced` | `SRR6357083` | `SAMN08143843` | 30,000 |
| `RAP1_DEPLETED_REP1` | `rap1_depleted` | `SRR6357085` | `SAMN08143841` | 30,000 |
| `RAP1_DEPLETED_REP2` | `rap1_depleted` | `SRR6357086` | `SAMN08143840` | 30,000 |

## File Sizes & SHA-256 Checksums

| File | Size (MB) | SHA-256 |
| :--- | ---: | :--- |
| `data/test/fastq/RAP1_DEPLETED_REP1_1.fastq.gz` | 1.794 | `6041d1d2b8b7cb715c3adf761f37b316be987f229dd88c4bb1900bc2ac7a2285` |
| `data/test/fastq/RAP1_DEPLETED_REP1_2.fastq.gz` | 1.520 | `7c3c623652a86dae570812ece2bcde9e652253dd4a68edf00e81b5a3659cee8a` |
| `data/test/fastq/RAP1_DEPLETED_REP2_1.fastq.gz` | 1.794 | `98ffc6c85af7223c2f14feebb654cee188c1cb1b1efa441ff701c751c15ee01b` |
| `data/test/fastq/RAP1_DEPLETED_REP2_2.fastq.gz` | 1.533 | `988fff6624afdb3d051d95fd85e3172289d7eb644f24eff63da73bc557b6eb2f` |
| `data/test/fastq/RAP1_UNINDUCED_REP1_1.fastq.gz` | 1.792 | `dd948b79c9b81d9c2a9cbfa307aa8d9e6aad151077c069dd5f2993c8a4ea7c08` |
| `data/test/fastq/RAP1_UNINDUCED_REP1_2.fastq.gz` | 1.521 | `cff3420c3e06c9df53e35b8174705ca8eb30be3d8b5795a08a52591b82834b5e` |
| `data/test/fastq/RAP1_UNINDUCED_REP2_1.fastq.gz` | 1.788 | `d99f70ca9f1a0450049d0a2106d83c4929de35502e24befe13094e2ae87de908` |
| `data/test/fastq/RAP1_UNINDUCED_REP2_2.fastq.gz` | 1.516 | `c05fc2421f9f3d2182a7c7ee32d632b7c038c4e9730e224e4fac7b6020c0eac7` |
| `data/test/reference/Saccharomyces_cerevisiae.R64-1-1.cdna.all.fa.gz` | 3.630 | `3cc5b6bb7ff166cffac5c45317dad7052d06431f43f709ed14b33779702dc6a4` |
| `data/test/reference/tx2gene.tsv` | 0.172 | `ed9d75cea3ef1dc2d892502a94cbd807c67e3e9f8f4adaf541333d2adb210ce5` |
| `data/test/samplesheet.csv` | 0.001 | `8067d5262024c8e83506f7df48f5b4eeccb6341bb7fa34ff11a8110f4326aa08` |
| `data/test/verified_containers.json` | 0.000 | `8e4a3cdc4c66e11aeebf8fc2294fd37ff88307dad38653b0b1b8fd15c03bad60` |
