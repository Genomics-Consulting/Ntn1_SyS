# 05_pseudobulk_DEGs.R ----------------------------------------------------
#
# Differential expression between NP137- and vehicle-treated tumours.
#
# Counts are aggregated per sample and per tumour compartment (pseudobulk)
# before testing with DESeq2, so that the 4 vs 4 mice - and not the ~20,000
# individual cells - are the units of replication. Single-cell tests
# (FindMarkers) were only used for exploration and are not reported.
#
# Supports: Sup. Fig. 6B (heatmap of the 162 mesenchymal DEGs),
#           Sup. Table 2 (full DEG list).
#
# Input   : data/objects/tumor_scores.rds   (script 04)
# Outputs : results/DEGs/*.csv, results/DEGs/*.pdf
#
# Workflow adapted from the HBC pseudobulk DESeq2 tutorial
# (https://hbctraining.github.io/scRNA-seq_online).

source("R/00_config.R")

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tibble)
  library(ggplot2)
  library(DESeq2)
  library(apeglm)
  library(pheatmap)
  library(RColorBrewer)
  library(EnhancedVolcano)
})

tumor <- readRDS(file.path(objects.dir, "tumor_scores.rds"))

deg.dir <- file.path(results.dir, "DEGs")
if (!dir.exists(deg.dir)) dir.create(deg.dir, recursive = TRUE)


# 1. pseudobulk aggregation -----------------------------------------------

counts <- LayerData(tumor, assay = "RNA", layer = "counts")
groups <- paste(tumor$major.tumor.type, tumor$sample, sep = "|")

aggr <- pseudobulk_counts(counts, groups)        # genes x (compartment|sample)
dim(aggr)

sample.meta <- unique(data.frame(sample = tumor$sample,
                                 condition = as.character(tumor$condition)))

# sample-level metadata for each compartment
make.metadata <- function(columns) {
  parts <- do.call(rbind, strsplit(columns, "|", fixed = TRUE))
  df <- data.frame(cluster_sample_id = columns,
                   cluster_id = parts[, 1],
                   sample_id = parts[, 2],
                   row.names = columns)
  df$condition <- factor(sample.meta$condition[match(df$sample_id,
                                                     sample.meta$sample)],
                         levels = CONDITIONS)
  df$cell_count <- as.integer(table(groups)[columns])
  df
}


# 2. DESeq2 per compartment ----------------------------------------------

run.deseq2 <- function(compartment, min.cells = 10) {
  message("### ", compartment)
  columns <- grep(paste0("^", compartment, "\\|"), colnames(aggr), value = TRUE)
  cluster_metadata <- make.metadata(columns)

  # drop samples contributing too few cells to the compartment
  cluster_metadata <- cluster_metadata[cluster_metadata$cell_count >= min.cells, ]
  cluster_counts <- aggr[, rownames(cluster_metadata), drop = FALSE]
  stopifnot(all(colnames(cluster_counts) == rownames(cluster_metadata)))

  dds <- DESeqDataSetFromMatrix(cluster_counts,
                                colData = cluster_metadata,
                                design = ~ condition)

  # QC: sample clustering on regularised log counts
  rld <- rlog(dds, blind = TRUE)
  print(DESeq2::plotPCA(rld, ntop = 500, intgroup = "condition") +
          ggtitle(paste("PCA -", compartment)))
  save.plot(paste0("PCA_", compartment), width = 6, height = 5, subdir = "DEGs")

  dds <- DESeq(dds)
  resultsNames(dds)
  res <- results(dds, name = "condition_NP137_vs_Control", alpha = 0.05)
  # apeglm shrinkage of the log2 fold changes (Zhu et al. 2018)
  res <- lfcShrink(dds, coef = "condition_NP137_vs_Control", res = res,
                   type = "apeglm")

  res_tbl <- res |> as.data.frame() |> rownames_to_column("gene") |>
    arrange(padj)
  sig_res <- dplyr::filter(res_tbl, padj < 0.05)
  message(nrow(sig_res), " genes with padj < 0.05")

  write.csv(res_tbl, file.path(deg.dir, paste0(compartment,
            "_NP137_vs_Control_all_genes_DESeq2.csv")), row.names = FALSE)
  write.csv(sig_res, file.path(deg.dir, paste0(compartment,
            "_NP137_vs_Control_signif_genes_DESeq2.csv")), row.names = FALSE)

  # heatmap of the significant genes (Sup. Fig. 6B for the mesenchymal
  # compartment); normalised counts, row-scaled
  if (nrow(sig_res) > 1) {
    norm.counts <- counts(dds, normalized = TRUE)
    sig.counts <- norm.counts[rownames(norm.counts) %in% sig_res$gene, ]
    pdf(file.path(deg.dir, paste0("Heatmap_", compartment, "_DESeq2.pdf")),
        width = 5, height = 10)
    pheatmap(sig.counts,
             color = rev(brewer.pal(11, "PuOr")),
             cluster_rows = TRUE, show_rownames = FALSE,
             annotation = cluster_metadata[, c("condition", "cluster_id")],
             border_color = NA, scale = "row", fontsize = 10)
    dev.off()
  }

  # volcano plot (FC cut-off = 1.5x)
  pdf(file.path(deg.dir, paste0("Volcano_", compartment, "_DESeq2.pdf")),
      width = 7, height = 7)
  print(EnhancedVolcano(res_tbl, lab = res_tbl$gene,
                        x = "log2FoldChange", y = "pvalue",
                        FCcutoff = 0.585, pointSize = 1, labSize = 4,
                        max.overlaps = 30, drawConnectors = TRUE,
                        boxedLabels = TRUE, legendPosition = "top",
                        title = paste0("Volcano plot: ", compartment),
                        subtitle = bquote(italic("NP137 vs Control"))))
  dev.off()

  list(all = res_tbl, sig = sig_res, dds = dds)
}

res.mesenchymal <- run.deseq2("Mesenchymal")   # 162 significant genes
res.epithelial  <- run.deseq2("Epithelial")

saveRDS(list(Mesenchymal = res.mesenchymal[c("all", "sig")],
             Epithelial  = res.epithelial[c("all", "sig")]),
        file.path(objects.dir, "pseudobulk_DESeq2_results.rds"))


# 3. expression of the top genes -----------------------------------------

dds <- res.mesenchymal$dds
top20 <- head(res.mesenchymal$sig$gene, 20)
norm.counts <- counts(dds, normalized = TRUE)[top20, , drop = FALSE]

df <- as.data.frame(as.table(norm.counts))
colnames(df) <- c("gene", "cluster_sample_id", "value")
df$condition <- make.metadata(colnames(norm.counts))[
  as.character(df$cluster_sample_id), "condition"]

ggplot(df, aes(condition, value, colour = condition)) +
  geom_jitter(height = 0, width = 0.15) +
  scale_y_continuous(trans = "log10") +
  scale_colour_manual(values = condition.colors) +
  facet_wrap(~ gene, scales = "free_y") +
  labs(x = NULL, y = "log10 normalised counts",
       title = "Top 20 pseudobulk DEGs - mesenchymal tumour cells") +
  theme_bw()
save.plot("top20_DEGs_mesenchymal", width = 12, height = 12, subdir = "DEGs")


# end ---------------------------------------------------------------------
sessionInfo()
