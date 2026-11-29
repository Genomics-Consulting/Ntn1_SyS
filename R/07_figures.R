# 07_figures.R ------------------------------------------------------------
#
# Assembly of the scRNA-seq panels of the manuscript from the objects
# produced by scripts 01-06. Panels are written to results/figures/ and
# named after the manuscript figure they belong to.
#
#   Fig. 4E     cell type UMAP of the 8 integrated samples
#   Fig. 4F     mesenchymal vs epithelial tumour compartments
#   Fig. 4G-H   EMT and MSC scores by compartment and condition
#   Fig. 5A     tumour subclusters T1-T9
#   Fig. 5B     tumour subcluster proportions
#   Sup. 5D     major cell type markers
#   Sup. 5E     cell type proportions per condition
#   Sup. 5F     SyS score (mesenchymal compartment)
#   Sup. 5G     CopyKAT ploidy (mesenchymal compartment)
#   Sup. 5H     Ntn1 / Unc5b expression
#   Sup. 5I     Epcam expression (tumour compartment)
#   Sup. 6A     EMT / MSC scores with three scoring methods
#   Sup. 6C     EMT / MSC scores per tumour subcluster
#   Sup. 6D     tumour subcluster proportions per sample
#
# Fig. 5C and Sup. 6E (CellChat) are produced directly by script 06, and the
# Xenium panels (Fig. 5D-H, Sup. Fig. 7-8) come from the separate Python
# workflow (see README).

source("R/00_config.R")

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(ggpubr)
  library(patchwork)
  library(hrbrthemes)
  library(Nebulosa)
  library(speckle)
})

fig.dir <- "figures"
obj.all <- readRDS(file.path(objects.dir, "all.cells_final.rds"))
tumor   <- readRDS(file.path(objects.dir, "tumor_scores.rds"))

# the full mesenchymal object (tumour + CAFs, script 02) is only needed for
# Sup. Fig. 5F-G; when starting from the deposited objects those two panels are
# drawn on the malignant compartment alone (CAFs not shown)
f.mes <- file.path(objects.dir, "mesenchymal_filtered.rds")
mes <- if (file.exists(f.mes)) readRDS(f.mes) else NULL

f.col <- file.path(objects.dir, "cell_colors.rds")
cell.colors <- if (file.exists(f.col)) readRDS(f.col) else
  setNames(scPalette(nlevels(obj.all$cell_type)), levels(obj.all$cell_type))


# Figure 4E - cell types --------------------------------------------------

DimPlot(obj.all, reduction = "umap.unintegrated", group.by = "cell_type",
        cols = cell.colors, label = TRUE, label.box = TRUE,
        label.size = 5, repel = TRUE) +
  ggtitle("Major cell types") + xlab("UMAP 1") + ylab("UMAP 2")
save.plot("Fig4E_cell_types", width = 10, height = 8, subdir = fig.dir)


# Supplementary Figure 5D - cell type markers -----------------------------

FeaturePlot(obj.all, reduction = "umap.unintegrated", order = TRUE,
            cols = c("lightgrey", "red"),
            features = c("Ptprc", "Cd3e", "Cd19", "Cd86", "Cxcr2",
                         "Csf1r", "Pdgfra", "Vim", "Pecam1")) &
  xlab("UMAP 1") & ylab("UMAP 2")
save.plot("FigS5D_celltype_markers", width = 10, height = 10, subdir = fig.dir)


# Supplementary Figure 5E - cell type proportions -------------------------

meta <- obj.all[[]]
tab <- as.data.frame(t(table(meta$condition, meta$cell_type)))
colnames(tab) <- c("Cell_type", "Condition", "Cells")
ggplot(tab, aes(Condition, Cells, fill = Cell_type)) +
  geom_bar(position = "fill", stat = "identity") +
  scale_fill_manual(values = cell.colors) +
  theme_ipsum(base_family = "sans") +
  labs(x = NULL, y = "Proportion of cells", title = "Cell type proportions")
save.plot("FigS5E_celltype_proportions", width = 5, height = 5, subdir = fig.dir)

# no cell type changes significantly between conditions (propeller)
propeller(clusters = meta$cell_type, sample = meta$sample,
          group = meta$condition)


# Supplementary Figure 5H - Ntn1 and Unc5b --------------------------------

plot_density(obj.all, c("Ntn1", "Unc5b"), reduction = "umap.unintegrated",
             pal = "viridis", method = "wkde") &
  xlab("UMAP 1") & ylab("UMAP 2")
save.plot("FigS5H_Ntn1_Unc5b", width = 12, height = 6, subdir = fig.dir)


# Supplementary Figure 5F-G - SyS score and ploidy ------------------------

mes.or.tumor <- if (is.null(mes)) tumor else mes
if (is.null(mes))
  message("mesenchymal_filtered.rds not available: Sup. Fig. 5F-G drawn on ",
          "the malignant compartment only (CAFs excluded)")

p.sys <- plot_density(mes.or.tumor, "Sys_Score", reduction = "umap.cca",
                      pal = "viridis") + ggtitle("SyS score")
p.ck  <- DimPlot(mes.or.tumor, reduction = "umap.cca", group.by = "copykat.pred",
                 cols = c(aneuploid = "red", diploid = "darkblue"),
                 na.value = "grey90") + ggtitle("CopyKAT")
p.sys + p.ck
save.plot("FigS5FG_SyS_score_CopyKAT", width = 12, height = 6, subdir = fig.dir)


# Supplementary Figure 5I - Epcam -----------------------------------------

plot_density(tumor, "Epcam", reduction = "umap.cca", pal = "viridis") +
  ggtitle("Epcam expression")
save.plot("FigS5I_Epcam", width = 7, height = 6, subdir = fig.dir)


# Figure 4F - major tumour types ------------------------------------------

DimPlot(tumor, reduction = "umap.cca", group.by = "major.tumor.type",
        cols = tumor.type.colors) + ggtitle("Major tumour type")
save.plot("Fig4F_major_tumour_type", width = 6, height = 6, subdir = fig.dir)


# Figure 4G-H - EMT and MSC scores ----------------------------------------

score.violin <- function(feature, title) {
  VlnPlot(tumor, features = feature, group.by = "major.tumor.type",
          split.by = "condition", pt.size = 0, alpha = 0.1,
          cols = condition.colors) +
    geom_boxplot(width = 0.2, colour = "black", alpha = 0.8,
                 position = position_dodge(width = 0.9)) +
    stat_compare_means(method = "wilcox.test", label = "p.format", size = 4,
                       label.x.npc = "center") +
    labs(x = NULL, title = title) +
    theme(axis.text.x = element_text(angle = 0, size = 14, hjust = 0.5))
}
score.violin("EMT_UCell", "EMT score") / score.violin("MSC_UCell", "MSC score")
save.plot("Fig4GH_EMT_MSC_scores", width = 6, height = 10, subdir = fig.dir)


# Figure 5A - tumour subclusters ------------------------------------------

DimPlot(tumor, reduction = "umap.cca", group.by = "tumor.clusters",
        cols = tumor.cluster.colors, label = TRUE, label.box = TRUE,
        label.size = 6) + ggtitle("Tumour subclusters")
save.plot("Fig5A_tumour_subclusters", width = 7, height = 7, subdir = fig.dir)


# Figure 5B - subcluster proportions --------------------------------------

meta <- tumor[[]]
prop.results <- propeller(clusters = meta$tumor.clusters,
                          sample = meta$sample, group = meta$condition)
prop.results

# subclusters marked with an asterisk in the figure are those with an
# unadjusted propeller P value < 0.05 (T4 and T8)
starred <- rownames(prop.results)[prop.results$P.Value < 0.05]

tab <- as.data.frame(t(table(meta$condition, meta$tumor.clusters)))
colnames(tab) <- c("Cluster", "Condition", "Cells")
cluster.labels <- ifelse(levels(tab$Cluster) %in% starred,
                         paste0(levels(tab$Cluster), " *"),
                         levels(tab$Cluster))
fill.colors <- setNames(tumor.cluster.colors[levels(tab$Cluster)], cluster.labels)
levels(tab$Cluster) <- cluster.labels

ggplot(tab, aes(Condition, Cells, fill = Cluster)) +
  geom_bar(position = "fill", stat = "identity") +
  scale_fill_manual(values = fill.colors) +
  theme_ipsum(base_family = "sans") +
  labs(x = NULL, y = "Proportion of cells", title = "Tumour subcluster proportions")
save.plot("Fig5B_subcluster_proportions", width = 4, height = 6, subdir = fig.dir)


# Supplementary Figure 6A - three scoring methods -------------------------

VlnPlot(tumor,
        features = c("EMT_UCell", "EMT_Seurat", "EMT_AUCell",
                     "MSC_UCell", "MSC_Seurat", "MSC_AUCell"),
        group.by = "major.tumor.type", split.by = "condition",
        pt.size = 0, ncol = 3, cols = condition.colors) &
  geom_boxplot(width = 0.2, colour = "black", alpha = 0.8,
               position = position_dodge(width = 0.9)) &
  stat_compare_means(method = "wilcox.test", label = "p.format", size = 3,
                     label.x.npc = "center") &
  labs(x = NULL)
save.plot("FigS6A_scores_three_methods", width = 15, height = 9, subdir = fig.dir)


# Supplementary Figure 6C - scores per subcluster -------------------------

v1 <- VlnPlot(tumor, "EMT_UCell", group.by = "tumor.clusters", sort = TRUE,
              cols = tumor.cluster.colors, alpha = 0.1) +
  geom_boxplot(width = 0.2, colour = "black", alpha = 0.2) +
  labs(x = NULL, title = "EMT score")
v2 <- VlnPlot(tumor, "MSC_UCell", group.by = "tumor.clusters", sort = TRUE,
              cols = tumor.cluster.colors, alpha = 0.1) +
  geom_boxplot(width = 0.2, colour = "black", alpha = 0.2) +
  labs(x = NULL, title = "MSC score")
v1 / v2
save.plot("FigS6C_scores_by_subcluster", width = 7, height = 10, subdir = fig.dir)


# Supplementary Figure 6D - subcluster proportions per sample -------------

tab <- as.data.frame(t(table(meta$sample, meta$tumor.clusters)))
colnames(tab) <- c("Cluster", "Sample", "Cells")
ggplot(tab, aes(Sample, Cells, fill = Cluster)) +
  geom_bar(position = "fill", stat = "identity") +
  scale_fill_manual(values = tumor.cluster.colors) +
  theme_ipsum(base_family = "sans") +
  labs(x = NULL, y = "Proportion of cells") +
  RotatedAxis()
save.plot("FigS6D_subcluster_proportions_sample", width = 8, height = 5,
          subdir = fig.dir)


# end ---------------------------------------------------------------------
sessionInfo()
