# =============================================================================
# Track A, rule deseq2: differential expression, WT vs snf2
#
# Called by Snakemake (`script:` in rule deseq2). Snakemake passes an object
# called `snakemake` into this script. The names below must match the rule:
#   snakemake@input[["quants"]]   quant.sf files of all samples
#   snakemake@input[["tx2gene"]]  transcript -> gene table
#   snakemake@input[["samples"]]  sample sheet (sample, condition, fastq)
#   snakemake@params[["padj"]]    false discovery rate cut-off, e.g. 0.05
#   snakemake@params[["lfc"]]     log2 fold-change threshold, e.g. 0
#   snakemake@output[["res"]], [["volcano"]], [["pca"]]   files to write
#   snakemake@log[[1]]            log file
# =============================================================================

# Send all printed output and messages (including errors) to the log file.
log <- file(snakemake@log[[1]], open = "wt"); sink(log); sink(log, type = "message")
suppressPackageStartupMessages({library(tximport); library(DESeq2); library(ggplot2)})

# ---- 1. Inputs ---------------------------------------------------------------
# Name each quant.sf by its sample: results/salmon/WT_1/quant.sf -> "WT_1".
files <- snakemake@input[["quants"]]
names(files) <- basename(dirname(files))

# Sample information, in the same order as the files.
meta <- read.delim(snakemake@input[["samples"]])
meta <- meta[match(names(files), meta$sample), ]
# WT is the reference level, so fold changes are snf2 relative to WT
# (negative = lower in snf2).
meta$condition <- factor(meta$condition, levels = c("WT", "snf2"))

tx2gene <- read.delim(snakemake@input[["tx2gene"]], header = FALSE)

# ---- 2. Transcripts -> genes --------------------------------------------------
# tximport adds up Salmon's transcript estimates per gene.
# dropInfReps = TRUE: skip Salmon's bootstrap replicates (we did not make any).
txi <- tximport(files, type = "salmon", tx2gene = tx2gene, dropInfReps = TRUE)

# ---- 3. DESeq2 ---------------------------------------------------------------
# design = ~condition: compare expression between the two conditions.
# DESeq() normalises for sequencing depth (size factors), estimates how much
# each gene varies between replicates (dispersion), and tests every gene.
dds <- DESeq(DESeqDataSetFromTximport(txi, colData = meta, design = ~condition))

# results(): one row per gene.
#   lfcThreshold: test whether |log2 fold change| is larger than this value
#                 (0 = any change at all).
#   alpha:        the padj cut-off used for the summary.
padj <- snakemake@params[["padj"]]
res <- results(dds, lfcThreshold = snakemake@params[["lfc"]], alpha = padj)

# Save all genes, most significant first.
# Columns: baseMean (average normalised count), log2FoldChange, lfcSE (its
# standard error), stat, pvalue, padj (multiple-testing adjusted), gene.
out <- as.data.frame(res); out$gene <- rownames(out)
out <- out[order(out$padj), ]
write.table(out, snakemake@output[["res"]], sep = "\t", quote = FALSE, row.names = FALSE)
cat("Significant genes:", sum(out$padj < padj, na.rm = TRUE), "\n")   # look for this line in the log

# ---- 4. Plots ----------------------------------------------------------------
# Volcano plot: x = fold change, y = strength of evidence; significant genes coloured.
out$sig <- !is.na(out$padj) & out$padj < padj
p <- ggplot(out, aes(log2FoldChange, -log10(pvalue), colour = sig)) +
  geom_point(size = 0.6) + theme_bw()
ggsave(snakemake@output[["volcano"]], p, width = 5, height = 4)

# PCA of all samples after a variance-stabilising transformation (vst).
# blind = TRUE: the transformation does not use the condition labels.
pdf(snakemake@output[["pca"]], width = 5, height = 4)
print(plotPCA(vst(dds, blind = TRUE), intgroup = "condition"))
dev.off()
