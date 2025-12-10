# Set working directory 
setwd("/Users/yourname/Desktop/R_coursework/gene_expression")

# Read the data
A <- read.table("A_vs_F.deseq2.results.tsv",
                header = TRUE, sep = "\t", stringsAsFactors = FALSE)

K <- read.table("K_vs_F.deseq2.results.tsv",
                header = TRUE, sep = "\t", stringsAsFactors = FALSE)

# Check the data
head(A)
summary(A)
# Look at the structure of the data frame
str(A)
head(K)
str(K)
summary(K)

alpha <- 0.05          # adjusted p-value threshold
log2fc_cutoff <- 1     # log2 fold change threshold
A_sig <- A[A$padj < alpha & abs(A$log2FoldChange) > log2fc_cutoff, ]
library(dplyr)
A_sig <- A %>% filter(padj < alpha, abs(log2FoldChange) > log2fc_cutoff)
nrow(A_sig)

A_up   <- A_sig[A_sig$log2FoldChange > 0, ]
A_down <- A_sig[A_sig$log2FoldChange < 0, ]

nrow(A_up)
nrow(A_down)


K_sig  <- K[K$padj < alpha & abs(K$log2FoldChange) > log2fc_cutoff, ]

K_up   <- K_sig[K_sig$log2FoldChange > 0, ]
K_down <- K_sig[K_sig$log2FoldChange < 0, ]

nrow(K_sig)
nrow(K_up)
nrow(K_down)

cat("A vs F:\n")
cat("  Significant genes:", nrow(A_sig), "\n")
cat("  Upregulated:", nrow(A_up), "\n")
cat("  Downregulated:", nrow(A_down), "\n\n")

cat("K vs F:\n")
cat("  Significant genes:", nrow(K_sig), "\n")
cat("  Upregulated:", nrow(K_up), "\n")
cat("  Downregulated:", nrow(K_down), "\n")

# Find significant genes in A vs F and K vs F
# Thresholds for significance
alpha <- 0.05          # adjusted p-value (padj) cut-off
log2fc_cutoff <- 1     # log2 fold change cut-off

# Significant genes in A vs F
A_sig <- A[A$padj < alpha & abs(A$log2FoldChange) > log2fc_cutoff, ]

# Upregulated and downregulated genes (A vs F)
A_up   <- A_sig[A_sig$log2FoldChange > 0, ]
A_down <- A_sig[A_sig$log2FoldChange < 0, ]

# Simple summary for A vs F
cat("A vs F:\n")
cat("  Significant genes:", nrow(A_sig), "\n")
cat("  Upregulated:",       nrow(A_up),  "\n")
cat("  Downregulated:",     nrow(A_down), "\n\n")

# Significant genes in K vs F
K_sig <- K[K$padj < alpha & abs(K$log2FoldChange) > log2fc_cutoff, ]

# Upregulated and downregulated genes (K vs F)
K_up   <- K_sig[K_sig$log2FoldChange > 0, ]
K_down <- K_sig[K_sig$log2FoldChange < 0, ]

# Simple summary for K vs F
cat("K vs F:\n")
cat("  Significant genes:", nrow(K_sig), "\n")
cat("  Upregulated:",       nrow(K_up),  "\n")
cat("  Downregulated:",     nrow(K_down), "\n")

# Save tables of significant genes
write.table(A_sig, file = "A_vs_F_significant_genes.tsv",
            sep = "\t", quote = FALSE, row.names = FALSE)

write.table(K_sig, file = "K_vs_F_significant_genes.tsv",
            sep = "\t", quote = FALSE, row.names = FALSE)


# Volcano plots and histograms


## 3.1 Volcano plot for A vs F
# x-axis: log2FoldChange
# y-axis: –log10(padj)

# significant genes
A_sig_flag <- A$padj < alpha & abs(A$log2FoldChange) > log2fc_cutoff

# saving the plot
png("volcano_A_vs_F.png", width = 800, height = 600)

# scatter plot
plot(A$log2FoldChange,
     -log10(A$padj),
     pch = 16, col = "grey70",
     xlab = "log2 fold change (A vs F)",
     ylab = "-log10(adjusted p-value)",
     main = "Volcano plot: A vs F")

# genes in red on top
points(A$log2FoldChange[A_sig_flag],
       -log10(A$padj[A_sig_flag]),
       pch = 16, col = "red")

abline(v = c(-log2fc_cutoff, log2fc_cutoff), lty = 2, col = "blue")
abline(h = -log10(alpha), lty = 2, col = "blue")

dev.off()


# Volcano plot for K vs F
K_sig_flag <- K$padj < alpha & abs(K$log2FoldChange) > log2fc_cutoff

png("volcano_K_vs_F.png", width = 800, height = 600)

plot(K$log2FoldChange,
     -log10(K$padj),
     pch = 16, col = "grey70",
     xlab = "log2 fold change (K vs F)",
     ylab = "-log10(adjusted p-value)",
     main = "Volcano plot: K vs F")

points(K$log2FoldChange[K_sig_flag],
       -log10(K$padj[K_sig_flag]),
       pch = 16, col = "red")

abline(v = c(-log2fc_cutoff, log2fc_cutoff), lty = 2, col = "blue")
abline(h = -log10(alpha), lty = 2, col = "blue")

dev.off()


# Histogram of log2 fold change for A vs F
png("hist_log2FC_A_vs_F.png", width = 800, height = 600)

hist(A$log2FoldChange,
     breaks = 50,
     main = "Distribution of log2 fold change (A vs F)",
     xlab = "log2 fold change",
     col = "grey80",
     border = "white")

dev.off()

# Histogram of log2 fold change for K vs F
png("hist_log2FC_K_vs_F.png", width = 800, height = 600)

hist(K$log2FoldChange,
     breaks = 50,
     main = "Distribution of log2 fold change (K vs F)",
     xlab = "log2 fold change",
     col = "grey80",
     border = "white")

dev.off()


# Histograms of log2 fold change

# Histogram for A vs F
png("hist_log2FC_A_vs_F.png", width = 800, height = 600)

hist(A$log2FoldChange,
     breaks = 50,
     main = "Distribution of log2 fold change (A vs F)",
     xlab = "log2 fold change",
     col = "grey80",
     border = "white")

dev.off()

# Histogram for K vs F
png("hist_log2FC_K_vs_F.png", width = 800, height = 600)

hist(K$log2FoldChange,
     breaks = 50,
     main = "Distribution of log2 fold change (K vs F)",
     xlab = "log2 fold change",
     col = "grey80",
     border = "white")

dev.off()

# MA plots (baseMean vs log2 fold change)

# MA plot for A vs F
A_sig_flag <- A$padj < alpha & abs(A$log2FoldChange) > log2fc_cutoff

png("MA_A_vs_F.png", width = 800, height = 600)

plot(log10(A$baseMean + 1),
     A$log2FoldChange,
     pch = 16, col = "grey70",
     xlab = "log10(baseMean + 1)",
     ylab = "log2 fold change (A vs F)",
     main = "MA plot: A vs F")

points(log10(A$baseMean[A_sig_flag] + 1),
       A$log2FoldChange[A_sig_flag],
       pch = 16, col = "red")

abline(h = c(-log2fc_cutoff, log2fc_cutoff), lty = 2, col = "blue")

dev.off()

# MA plot for K vs F
K_sig_flag <- K$padj < alpha & abs(K$log2FoldChange) > log2fc_cutoff

png("MA_K_vs_F.png", width = 800, height = 600)

plot(log10(K$baseMean + 1),
     K$log2FoldChange,
     pch = 16, col = "grey70",
     xlab = "log10(baseMean + 1)",
     ylab = "log2 fold change (K vs F)",
     main = "MA plot: K vs F")

points(log10(K$baseMean[K_sig_flag] + 1),
       K$log2FoldChange[K_sig_flag],
       pch = 16, col = "red")

abline(h = c(-log2fc_cutoff, log2fc_cutoff), lty = 2, col = "blue")

dev.off()


# Heatmap of log2 fold change

# Genes significant
sig_genes_union <- union(A_sig$gene_id, K_sig$gene_id)

# Merge log2FC and padj for both A vs F and K vs F
logfc_merged <- merge(
  A[, c("gene_id", "log2FoldChange", "padj")],
  K[, c("gene_id", "log2FoldChange", "padj")],
  by = "gene_id",
  suffixes = c("_A", "_K")
)

# Keep only genes that were significant in at least one comparison
logfc_sig <- logfc_merged[logfc_merged$gene_id %in% sig_genes_union, ]

# Smallest padj across the two comparisons (for ranking)
logfc_sig$padj_min <- pmin(logfc_sig$padj_A, logfc_sig$padj_K, na.rm = TRUE)

# Take top 50 genes (change number if you want)
logfc_sig <- logfc_sig[order(logfc_sig$padj_min), ]
top50 <- head(logfc_sig, 50)

# Matrix for heatmap: rows = genes, columns = log2FC in A and K
heat_mat <- as.matrix(top50[, c("log2FoldChange_A", "log2FoldChange_K")])
rownames(heat_mat) <- top50$gene_id

# Replace NA with 0 to avoid issues
heat_mat[is.na(heat_mat)] <- 0

# Draw and save heatmap
png("heatmap_log2FC_top50_genes.png", width = 800, height = 800)

heatmap(heat_mat,
        scale = "row",
        Colv = NA,              
        main = "Log2 fold change for top 50 DE genes")

dev.off()



# Gene IDs that are significant in each comparison
A_genes <- A_sig$gene_id
K_genes <- K_sig$gene_id

# Shared and unique significant genes
shared_genes <- intersect(A_genes, K_genes)
A_only <- setdiff(A_genes, K_genes)
K_only <- setdiff(K_genes, A_genes)

cat("Number of genes significant in both A vs F and K vs F:", length(shared_genes), "\n")
cat("Number of genes only in A vs F:", length(A_only), "\n")
cat("Number of genes only in K vs F:", length(K_only), "\n")
