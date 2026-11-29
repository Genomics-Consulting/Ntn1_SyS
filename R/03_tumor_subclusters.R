# 03_tumor_subclusters.R --------------------------------------------------
#
# Tumour compartment of the SSM2 scRNA-seq dataset: the 9 subclusters
# (T1-T9) described in the manuscript, their epithelial / mesenchymal
# assignment, and the comparison of their proportions between conditions.
#
# Supports: Fig. 4F (major tumour types), Fig. 5A (tumour subclusters),
#           Fig. 5B / Sup. Fig. 6D (subcluster proportions).
#
# Input   : data/objects/mesenchymal_filtered.rds   (script 02)
# Output  : data/objects/tumor_subclusters.rds

source("R/00_config.R")

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(hrbrthemes)
  library(speckle)      # propeller()
})

mes <- readRDS(file.path(objects.dir, "mesenchymal_filtered.rds"))


# 1. tumour subset and subcluster labels ----------------------------------

# CAFs are analysed as a separate compartment and excluded here
tumor <- subset(mes, subset = tumor.group == "Fibroblasts", invert = TRUE)

# cluster 17 (< 1% of tumour cells, no distinctive marker profile) is removed
Idents(tumor) <- tumor$seurat_clusters
tumor <- subset(tumor, idents = "17", invert = TRUE)

# clusters are renamed T1-T9 to avoid confusion with the all-cell clustering
tumor <- RenameIdents(tumor,
                      "0"  = "T1", "1" = "T2", "3"  = "T3",
                      "4"  = "T4", "5" = "T5", "6"  = "T6",
                      "8"  = "T7", "9" = "T8", "10" = "T9")
tumor$tumor.clusters <- factor(Idents(tumor), levels = names(tumor.cluster.colors))

# T9 is the Epcam+ epithelial component of the biphasic tumours (Fig. 4F)
tumor$major.tumor.type <- factor(
  ifelse(tumor$tumor.clusters == "T9", "Epithelial", "Mesenchymal"),
  levels = c("Epithelial", "Mesenchymal"))
tumor$tumor.group     <- droplevels(tumor$tumor.group)   # Tumor / Epithelial
tumor$seurat_clusters <- droplevels(factor(tumor$seurat_clusters))
table(tumor$tumor.clusters, tumor$major.tumor.type)

DimPlot(tumor, reduction = "umap.cca", group.by = "tumor.clusters",
        cols = tumor.cluster.colors, label = TRUE, label.box = TRUE,
        label.size = 6) + ggtitle("Tumour subclusters")
save.plot("tumor_clusters_umap", width = 7, height = 7, subdir = "tumor")

DimPlot(tumor, reduction = "umap.cca", group.by = "major.tumor.type",
        cols = tumor.type.colors) + ggtitle("Major tumour type")
save.plot("tumor_major_type_umap", width = 6, height = 6, subdir = "tumor")

saveRDS(tumor, file.path(objects.dir, "tumor_subclusters.rds"))


# 2. subcluster proportions (Fig. 5B, Sup. Fig. 6D) -----------------------

meta <- tumor[[]]

# propeller accounts for the 4 vs 4 biological replicates; it is the test
# reported in the figure legend
prop.results <- propeller(clusters = meta$tumor.clusters,
                          sample = meta$sample,
                          group = meta$condition)
prop.results
# T4 and T8 - the subclusters with the highest EMT and MSC scores (script 04)
# are reduced after NP137 treatment.
# NOTE: the asterisks of Fig. 5B refer to the unadjusted propeller P values;
# no subcluster passes the FDR threshold (see MODIFICATIONS.md).

out.dir <- file.path(results.dir, "tumor")
if (!dir.exists(out.dir)) dir.create(out.dir, recursive = TRUE)
write.csv(prop.results, file.path(out.dir, "propeller_tumor_subclusters.csv"))

# proportions per condition
tab <- as.data.frame(t(table(meta$condition, meta$tumor.clusters)))
colnames(tab) <- c("Cluster", "Condition", "Cells")
ggplot(tab, aes(Condition, Cells, fill = Cluster)) +
  geom_bar(position = "fill", stat = "identity") +
  scale_fill_manual(values = tumor.cluster.colors) +
  theme_ipsum(base_family = "sans") +
  labs(x = NULL, y = "Proportion of cells", title = "Tumour subcluster proportions")
save.plot("tumor_cluster_proportions_condition", width = 5, height = 6,
          subdir = "tumor")

# proportions per sample
tab <- as.data.frame(t(table(meta$sample, meta$tumor.clusters)))
colnames(tab) <- c("Cluster", "Sample", "Cells")
ggplot(tab, aes(Sample, Cells, fill = Cluster)) +
  geom_bar(position = "fill", stat = "identity") +
  scale_fill_manual(values = tumor.cluster.colors) +
  theme_ipsum(base_family = "sans") +
  labs(x = NULL, y = "Proportion of cells") +
  RotatedAxis()
save.plot("tumor_cluster_proportions_sample", width = 8, height = 5,
          subdir = "tumor")


# end ---------------------------------------------------------------------
sessionInfo()
