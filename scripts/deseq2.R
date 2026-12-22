
args <- commandArgs(trailingOnly = TRUE); work <- args[1]
suppressPackageStartupMessages({ library(tximport); library(DESeq2); library(apeglm) })
s <- read.delim(file.path(work, "meta/samples.tsv"), stringsAsFactors = FALSE)
tx2 <- read.delim(file.path(work, "ref/tx2gene.tsv"), stringsAsFactors = FALSE)
files <- file.path(work, "salmon", s$sample, "quant.sf"); names(files) <- s$sample
txi <- tximport(files, type = "salmon", tx2gene = tx2[, c("tx", "gene")], dropInfReps = TRUE)
s$condition <- factor(s$condition, levels = c("CTL", "H"))
s$batch <- factor(s$batch)
rownames(s) <- s$sample
dds <- DESeqDataSetFromTximport(txi, colData = s, design = ~ condition)
keep <- rowSums(counts(dds) >= 10) >= min(table(s$condition))
dds <- dds[keep, ]
dds <- DESeq(dds, quiet = TRUE)
res <- results(dds, contrast = c("condition", "H", "CTL"), alpha = 0.05)
shr <- lfcShrink(dds, coef = "condition_H_vs_CTL", res = res, type = "apeglm", quiet = TRUE)
out <- data.frame(gene = rownames(res), baseMean = res$baseMean, log2FC = res$log2FoldChange,
                  lfcSE = res$lfcSE, stat = res$stat, pvalue = res$pvalue, padj = res$padj,
                  log2FC_shrunk = shr$log2FoldChange)
write.csv(out, file.path(work, "results/tables/deseq2_hot_vs_control_all.csv"), row.names = FALSE)

vsd <- if (nrow(dds) >= 1000) vst(dds, blind = TRUE) else varianceStabilizingTransformation(dds, blind = TRUE)
m <- assay(vsd); top <- head(order(apply(m, 1, var), decreasing = TRUE), 500)
pc <- prcomp(t(m[top, ])); pv <- 100 * pc$sdev^2 / sum(pc$sdev^2)
write.csv(data.frame(sample = colnames(m), PC1 = pc$x[, 1], PC2 = pc$x[, 2], PC3 = pc$x[, 3],
                     pv1 = pv[1], pv2 = pv[2], pv3 = pv[3]),
          file.path(work, "results/tables/pca_vst_top500.csv"), row.names = FALSE)
nc <- counts(dds, normalized = TRUE)
write.csv(data.frame(gene = rownames(nc), round(nc, 2), check.names = FALSE),
          gzfile(file.path(work, "results/tables/normalized_counts.csv.gz")), row.names = FALSE)

# batch sensitivity: only meaningful if each batch holds both conditions
bt <- table(s$batch, s$condition)
batch_note <- "not run: single batch or batch confounded with condition"
if (nrow(bt) > 1 && all(bt > 0)) {
  d2 <- dds; design(d2) <- ~ batch + condition; d2 <- DESeq(d2, quiet = TRUE)
  r2 <- results(d2, contrast = c("condition", "H", "CTL"), alpha = 0.05)
  write.csv(data.frame(gene = rownames(r2), log2FC = r2$log2FoldChange, padj = r2$padj),
            file.path(work, "results/tables/deseq2_batch_adjusted.csv"), row.names = FALSE)
  batch_note <- "run"
}
writeLines(c(paste("genes_tested", nrow(dds)), paste("batch_model", batch_note)),
           file.path(work, "results/tables/deseq2_notes.txt"))
writeLines(capture.output(sessionInfo()), file.path(work, "results/R_sessionInfo.txt"))
cat("DESeq2 done:", nrow(dds), "genes tested\n")
