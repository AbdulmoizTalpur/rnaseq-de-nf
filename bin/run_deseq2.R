#!/usr/bin/env Rscript
# Differential expression analysis (tximport + DESeq2 + ashr) and HTML report rendering

options(bitmapType = "cairo")

suppressPackageStartupMessages({
  library(optparse)
  library(tximport)
  library(DESeq2)
  library(ashr)
  library(jsonlite)
  library(rmarkdown)
})

option_list <- list(
  make_option(c("--samplesheet"), type = "character", help = "Validated samplesheet CSV"),
  make_option(c("--salmon_dir"), type = "character", default = ".", help = "Directory containing sample Salmon directories"),
  make_option(c("--tx2gene"), type = "character", help = "Transcript-to-gene TSV file"),
  make_option(c("--rmd"), type = "character", help = "Path to deseq2_report.Rmd template"),
  make_option(c("--reference"), type = "character", default = "", help = "Reference condition level"),
  make_option(c("--treatment"), type = "character", default = "", help = "Treatment condition level"),
  make_option(c("--padj"), type = "double", default = 0.05, help = "Adjusted p-value cutoff"),
  make_option(c("--lfc"), type = "double", default = 1.0, help = "Absolute log2 fold-change cutoff"),
  make_option(c("--outdir"), type = "character", default = ".", help = "Output directory")
)

opt <- parse_args(OptionParser(option_list = option_list))

required_flags <- c("samplesheet", "tx2gene", "rmd")
for (flag in required_flags) {
  if (is.null(opt[[flag]]) || !nzchar(opt[[flag]])) {
    stop(sprintf("Missing required argument --%s", flag), call. = FALSE)
  }
}

dir.create(opt$outdir, recursive = TRUE, showWarnings = FALSE)
outdir_abs <- normalizePath(opt$outdir, winslash = "/", mustWork = TRUE)

# 1. Load samplesheet and verify Salmon quant.sf files
samplesheet <- read.csv(opt$samplesheet, stringsAsFactors = FALSE, check.names = FALSE)
if (nrow(samplesheet) < 4) {
  stop("At least 4 samples (2 conditions x >=2 replicates) are required.", call. = FALSE)
}

quant_files <- file.path(opt$salmon_dir, samplesheet$sample, "quant.sf")
missing_quant <- quant_files[!file.exists(quant_files)]
if (length(missing_quant) > 0) {
  stop(
    paste("Missing Salmon quant.sf file(s):", paste(missing_quant, collapse = ", ")),
    call. = FALSE
  )
}
names(quant_files) <- samplesheet$sample

# 2. Load tx2gene mapping and check transcript ID version matching
tx2gene_raw <- read.delim(opt$tx2gene, sep = "\t", header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
if (ncol(tx2gene_raw) < 2) {
  stop("tx2gene file must have at least 2 columns: transcript_id and gene_id.", call. = FALSE)
}

colnames(tx2gene_raw)[1:2] <- c("transcript_id", "gene_id")
if (!("gene_symbol" %in% colnames(tx2gene_raw))) {
  tx2gene_raw$gene_symbol <- tx2gene_raw$gene_id
} else {
  empty_sym <- is.na(tx2gene_raw$gene_symbol) | !nzchar(trimws(tx2gene_raw$gene_symbol))
  tx2gene_raw$gene_symbol[empty_sym] <- tx2gene_raw$gene_id[empty_sym]
}

first_quant <- read.delim(quant_files[1], sep = "\t", header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
exact_overlap <- mean(first_quant$Name %in% tx2gene_raw$transcript_id)
ignore_tx_ver <- exact_overlap < 0.5

if (ignore_tx_ver) {
  message("Exact transcript ID overlap < 50%; stripping transcript version suffixes (.N).")
  tx2gene_raw$transcript_id <- sub("\\.[0-9]+$", "", tx2gene_raw$transcript_id)
}

tx2gene_2col <- unique(tx2gene_raw[, c("transcript_id", "gene_id")])
gene_symbol_map <- tx2gene_raw[!duplicated(tx2gene_raw$gene_id), c("gene_id", "gene_symbol")]
rownames(gene_symbol_map) <- gene_symbol_map$gene_id

# 3. Import Salmon transcript quantifications to gene level
txi <- tximport::tximport(
  files = quant_files,
  type = "salmon",
  tx2gene = tx2gene_2col,
  ignoreTxVersion = ignore_tx_ver,
  countsFromAbundance = "no"
)

# 4. Configure sample metadata and contrast levels
coldata <- data.frame(
  sample = samplesheet$sample,
  condition = as.character(samplesheet$condition),
  stringsAsFactors = FALSE
)
rownames(coldata) <- coldata$sample

cond_levels <- sort(unique(coldata$condition))
if (length(cond_levels) < 2) {
  stop("At least 2 distinct conditions are required in samplesheet.", call. = FALSE)
}

ref_level <- trimws(opt$reference)
if (!nzchar(ref_level)) {
  ref_level <- cond_levels[1]
} else if (!(ref_level %in% cond_levels)) {
  stop(
    sprintf("Reference condition '%s' not found in samplesheet conditions: %s", ref_level, paste(cond_levels, collapse = ", ")),
    call. = FALSE
  )
}

trt_level <- trimws(opt$treatment)
if (!nzchar(trt_level)) {
  trt_level <- setdiff(cond_levels, ref_level)[1]
} else {
  if (!(trt_level %in% cond_levels)) {
    stop(
      sprintf("Treatment condition '%s' not found in samplesheet conditions: %s", trt_level, paste(cond_levels, collapse = ", ")),
      call. = FALSE
    )
  }
  if (trt_level == ref_level) {
    stop("Treatment condition must differ from reference condition.", call. = FALSE)
  }
}

coldata$condition <- stats::relevel(factor(coldata$condition), ref = ref_level)

# 5. Build DESeqDataSet and pre-filter low-count genes defensively
dds <- DESeq2::DESeqDataSetFromTximport(
  txi = txi,
  colData = coldata,
  design = ~ condition
)

n_genes_input <- nrow(dds)
min_rep <- min(table(coldata$condition))
keep <- rowSums(DESeq2::counts(dds) >= 10) >= min_rep
if (sum(keep) < 20) {
  message("Fewer than 20 genes pass >=10 counts in min_rep samples; relaxing filter to rowSums >= 10.")
  keep <- rowSums(DESeq2::counts(dds)) >= 10
}
if (sum(keep) < 5) {
  message("Fewer than 5 genes pass rowSums >= 10; relaxing filter to rowSums > 0.")
  keep <- rowSums(DESeq2::counts(dds)) > 0
}
dds <- dds[keep, ]
n_genes_tested <- nrow(dds)

# 6. Run DESeq2 statistical model and LFC shrinkage
dds <- DESeq2::DESeq(dds)

res <- DESeq2::results(
  dds,
  contrast = c("condition", trt_level, ref_level),
  alpha = opt$padj
)

res_shrunk <- tryCatch(
  {
    DESeq2::lfcShrink(
      dds,
      contrast = c("condition", trt_level, ref_level),
      res = res,
      type = "ashr"
    )
  },
  error = function(e) {
    message(sprintf("Warning: ashr LFC shrinkage failed (%s); using unshrunken LFC.", conditionMessage(e)))
    res
  }
)

# 7. Variance-stabilizing transformation (defensive on small subsampled datasets)
norm_counts_mat <- DESeq2::counts(dds, normalized = TRUE)
n_high_expr <- sum(rowMeans(norm_counts_mat) > 5)
vsd <- if (n_high_expr >= 1000) {
  DESeq2::vst(dds, blind = FALSE)
} else {
  message(sprintf("Only %d genes have mean normalized count > 5; using varianceStabilizingTransformation().", n_high_expr))
  DESeq2::varianceStabilizingTransformation(dds, blind = FALSE)
}

# 8. Assemble annotated results table
res_df <- as.data.frame(res)
res_df$gene_id <- rownames(res_df)
res_df$shrunk_log2FoldChange <- as.data.frame(res_shrunk)[rownames(res_df), "log2FoldChange"]
res_df$gene_symbol <- ifelse(
  res_df$gene_id %in% rownames(gene_symbol_map),
  gene_symbol_map[res_df$gene_id, "gene_symbol"],
  res_df$gene_id
)

is_sig <- !is.na(res_df$padj) & (res_df$padj < opt$padj) & !is.na(res_df$log2FoldChange) & (abs(res_df$log2FoldChange) >= opt$lfc)
res_df$regulation <- "Not Significant"
res_df$regulation[is_sig & res_df$log2FoldChange > 0] <- "Up"
res_df$regulation[is_sig & res_df$log2FoldChange < 0] <- "Down"

res_df <- res_df[, c(
  "gene_id", "gene_symbol", "baseMean", "log2FoldChange",
  "shrunk_log2FoldChange", "lfcSE", "stat", "pvalue", "padj", "regulation"
)]
res_df <- res_df[order(res_df$padj, res_df$pvalue, na.last = TRUE), ]
rownames(res_df) <- NULL

sig_df <- res_df[res_df$regulation %in% c("Up", "Down"), , drop = FALSE]

# Write CSV tables
write.csv(res_df, file = file.path(outdir_abs, "deseq2_results_all.csv"), row.names = FALSE)
write.csv(sig_df, file = file.path(outdir_abs, "deseq2_results_significant.csv"), row.names = FALSE)

norm_df <- as.data.frame(norm_counts_mat)
norm_df$gene_id <- rownames(norm_df)
norm_df$gene_symbol <- ifelse(
  norm_df$gene_id %in% rownames(gene_symbol_map),
  gene_symbol_map[norm_df$gene_id, "gene_symbol"],
  norm_df$gene_id
)
norm_df <- norm_df[, c("gene_id", "gene_symbol", samplesheet$sample)]
write.csv(norm_df, file = file.path(outdir_abs, "normalized_counts.csv"), row.names = FALSE)

tpm_mat <- txi$abundance[rownames(dds), , drop = FALSE]
tpm_df <- as.data.frame(tpm_mat)
tpm_df$gene_id <- rownames(tpm_df)
tpm_df$gene_symbol <- ifelse(
  tpm_df$gene_id %in% rownames(gene_symbol_map),
  gene_symbol_map[tpm_df$gene_id, "gene_symbol"],
  tpm_df$gene_id
)
tpm_df <- tpm_df[, c("gene_id", "gene_symbol", samplesheet$sample)]
write.csv(tpm_df, file = file.path(outdir_abs, "tpm_counts.csv"), row.names = FALSE)

# 9. Write machine-readable summary JSON
n_up <- sum(res_df$regulation == "Up")
n_down <- sum(res_df$regulation == "Down")
top_n <- min(10L, nrow(res_df))
top_genes <- if (top_n > 0) res_df[seq_len(top_n), c("gene_id", "gene_symbol", "log2FoldChange", "padj", "regulation")] else data.frame()

summary_obj <- list(
  reference_condition = ref_level,
  treatment_condition = trt_level,
  n_samples = nrow(coldata),
  n_genes_input = n_genes_input,
  n_genes_tested = n_genes_tested,
  n_deg_total = n_up + n_down,
  n_deg_up = n_up,
  n_deg_down = n_down,
  padj_cutoff = opt$padj,
  lfc_cutoff = opt$lfc,
  top_genes = top_genes
)
jsonlite::write_json(summary_obj, path = file.path(outdir_abs, "deseq2_summary.json"), auto_unbox = TRUE, pretty = TRUE)

# 10. Save bundle in temp dir and render R Markdown HTML report
tmp_dir <- tempfile("deseq2_rmd_")
dir.create(tmp_dir, recursive = TRUE, showWarnings = FALSE)
bundle_path <- file.path(tmp_dir, "deseq2_bundle.rds")

bundle <- list(
  res_df = res_df,
  vsd = vsd,
  dds = dds,
  coldata = coldata,
  raw_counts = DESeq2::counts(dds, normalized = FALSE),
  norm_counts = norm_counts_mat,
  tpm_counts = tpm_mat,
  reference_level = ref_level,
  treatment_level = trt_level,
  padj_cutoff = opt$padj,
  lfc_cutoff = opt$lfc,
  n_genes_input = n_genes_input,
  n_genes_tested = n_genes_tested
)
saveRDS(bundle, file = bundle_path)

rmd_abs <- normalizePath(opt$rmd, winslash = "/", mustWork = TRUE)
rmarkdown::render(
  input = rmd_abs,
  output_file = "deseq2_report.html",
  output_dir = outdir_abs,
  intermediates_dir = tmp_dir,
  knit_root_dir = getwd(),
  params = list(bundle_path = bundle_path),
  quiet = FALSE
)

# 11. Emit Nextflow software versions YAML
versions_lines <- c(
  '"DESEQ2_REPORT":',
  sprintf('    r-base: "%s"', paste(R.version$major, R.version$minor, sep = ".")),
  sprintf('    bioconductor-deseq2: "%s"', as.character(packageVersion("DESeq2"))),
  sprintf('    bioconductor-tximport: "%s"', as.character(packageVersion("tximport"))),
  sprintf('    r-ashr: "%s"', as.character(packageVersion("ashr"))),
  sprintf('    r-rmarkdown: "%s"', as.character(packageVersion("rmarkdown"))),
  sprintf('    r-ggplot2: "%s"', as.character(packageVersion("ggplot2")))
)
writeLines(versions_lines, con = "versions.yml")

message(sprintf("DESeq2 analysis and report complete: %s/deseq2_report.html", outdir_abs))
