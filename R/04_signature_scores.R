# 04_signature_scores.R ---------------------------------------------------
#
# EMT and mesenchymal stem cell (MSC) scores in the tumour compartment.
#
# Two signatures are used:
#  - EMT: MSigDB mouse Hallmark "EPITHELIAL-MESENCHYMAL-TRANSITION";
#  - MSC: curated marker panel (positive markers must be expressed, lineage
#         markers must be absent), as listed in the Methods.
#
# Three scoring methods are reported to show that the result does not depend
# on the method: UCell (handles +/- markers, used for the main figures),
# Seurat AddModuleScore and AUCell.
#
# Supports: Fig. 4G-H (EMT and MSC score by compartment and condition),
#           Sup. Fig. 6A (three scoring methods),
#           Sup. Fig. 6C (scores per tumour subcluster).
#
# Entry point when starting from the deposited objects: this script runs on
# `tumor_subclusters.rds` (Zenodo) and, if only the all-cell object is
# available, rebuilds the tumour object from it (see read.tumor.subclusters).
# The UCell scores shipped with the deposited object - the ones reported in the
# manuscript - are kept as they are; set RECOMPUTE_UCELL to TRUE to recompute
# them from the MSigDB version currently installed.
#
# Input   : data/objects/tumor_subclusters.rds   (script 03 or Zenodo)
# Output  : data/objects/tumor_scores.rds

source("R/00_config.R")

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(ggpubr)
  library(patchwork)
  library(UCell)
  library(AUCell)
  library(escape)       # getGeneSets()
  library(msigdbr)
})

tumor <- read.tumor.subclusters()
DefaultAssay(tumor) <- "RNA"

out.subdir <- "signatures"

# recompute the published UCell scores only if they are not already stored
RECOMPUTE_UCELL <- !all(c("EMT_UCell", "MSC_UCell") %in% colnames(tumor[[]]))


# 1. signature definitions ------------------------------------------------

## EMT: mouse Hallmark gene set
gene.sets <- getGeneSets(species = "Mus musculus", library = "H")
emt <- gene.sets["HALLMARK-EPITHELIAL-MESENCHYMAL-TRANSITION"]
names(emt) <- "EMT"

## MSC: markers compiled from Pittenger 1999, Dominici 2006, Crisan 2008,
## Lv 2014 and Uccelli 2008; Pdgfra and Ly6a (Sca-1) are mouse-specific.
msc.pos <- intersect(c("Pdgfra", "Atxn1", "Cd44", "Ly6a", "Nes", "Eng",
                       "Nt5e", "Thy1", "Mme", "Anpep", "Itgb1", "Ngfr",
                       "Mcam"), rownames(tumor))
## lineage markers that MSCs must lack
msc.neg <- intersect(c("Ptprc", "Cd34", "Cd14", "Itgam", "Cd19"),
                     rownames(tumor))

list.signatures <- list(
  EMT = emt$EMT,
  MSC = c(paste0(msc.pos, "+"), paste0(msc.neg, "-"))
)
lapply(list.signatures, length)


# 2. scoring --------------------------------------------------------------

## UCell (signed signatures, used for the main figures)
if (RECOMPUTE_UCELL) {
  tumor <- AddModuleScore_UCell(tumor, features = list.signatures,
                                name = "_UCell", ncores = N_CORES)
} else {
  message("EMT_UCell / MSC_UCell already present: keeping the deposited scores")
}

## Seurat AddModuleScore (positive markers only)
tumor <- AddModuleScore(tumor, features = list(EMT = emt$EMT),
                        name = "EMT_Seurat", slot = "data")
tumor <- AddModuleScore(tumor, features = list(MSC = msc.pos),
                        name = "MSC_Seurat", slot = "data")
# AddModuleScore appends the cluster index to the column name
tumor$EMT_Seurat <- tumor$EMT_Seurat1; tumor$EMT_Seurat1 <- NULL
tumor$MSC_Seurat <- tumor$MSC_Seurat1; tumor$MSC_Seurat1 <- NULL

## AUCell (rank-based, positive markers only)
counts <- LayerData(tumor, assay = "RNA", layer = "counts")
auc <- AUCell::getAUC(AUCell_run(counts, list(EMT = emt$EMT, MSC = msc.pos)))
tumor$EMT_AUCell <- auc["EMT", colnames(tumor)]
tumor$MSC_AUCell <- auc["MSC", colnames(tumor)]

saveRDS(tumor, file.path(objects.dir, "tumor_scores.rds"))


# 3. scores by compartment and condition (Fig. 4G-H) ----------------------

plot.score.by.condition <- function(obj, feature, title) {
  VlnPlot(obj, features = feature, group.by = "major.tumor.type",
          split.by = "condition", pt.size = 0, alpha = 0.1,
          cols = condition.colors) +
    geom_boxplot(width = 0.2, colour = "black", alpha = 0.8,
                 position = position_dodge(width = 0.9)) +
    stat_compare_means(method = "wilcox.test", label = "p.format",
                       size = 4, label.x.npc = "center") +
    labs(x = NULL, title = title) +
    theme(axis.text.x = element_text(angle = 0, size = 14, hjust = 0.5))
}

p.emt <- plot.score.by.condition(tumor, "EMT_UCell", "EMT score")
p.msc <- plot.score.by.condition(tumor, "MSC_UCell", "MSC score")
p.emt / p.msc
save.plot("EMT_MSC_by_compartment", width = 6, height = 10, subdir = out.subdir)


# 4. method comparison (Sup. Fig. 6A) -------------------------------------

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
save.plot("EMT_MSC_three_methods", width = 15, height = 9, subdir = out.subdir)


# 5. scores per tumour subcluster (Sup. Fig. 6C) --------------------------

v1 <- VlnPlot(tumor, "EMT_UCell", group.by = "tumor.clusters", sort = TRUE,
              cols = tumor.cluster.colors, alpha = 0.1) +
  geom_boxplot(width = 0.2, colour = "black", alpha = 0.2) +
  labs(x = NULL, title = "EMT score")
v2 <- VlnPlot(tumor, "MSC_UCell", group.by = "tumor.clusters", sort = TRUE,
              cols = tumor.cluster.colors, alpha = 0.1) +
  geom_boxplot(width = 0.2, colour = "black", alpha = 0.2) +
  labs(x = NULL, title = "MSC score")
v1 / v2
save.plot("EMT_MSC_by_subcluster", width = 7, height = 10, subdir = out.subdir)

# EMT and MSC scores are strongly correlated across tumour cells, i.e. the
# subclusters depleted by NP137 (T4, T8) are the most plastic and stem-like
df <- FetchData(tumor, vars = c("EMT_UCell", "MSC_UCell", "tumor.clusters"))
ggplot(df, aes(EMT_UCell, MSC_UCell, colour = tumor.clusters)) +
  geom_point(size = 0.6) +
  scale_colour_manual(values = tumor.cluster.colors) +
  stat_cor(method = "pearson", inherit.aes = FALSE,
           aes(x = EMT_UCell, y = MSC_UCell)) +
  guides(colour = guide_legend(override.aes = list(size = 3))) +
  theme_classic() +
  labs(x = "EMT score [UCell]", y = "MSC score [UCell]", colour = "Cluster",
       title = "Correlation between EMT and MSC scores")
save.plot("EMT_vs_MSC_correlation", width = 7, height = 6, subdir = out.subdir)


# end ---------------------------------------------------------------------
sessionInfo()
