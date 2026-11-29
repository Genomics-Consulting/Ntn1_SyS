# 02_tumor_identification.R -----------------------------------------------
#
# Identification of the malignant compartment:
#   (a) CopyKAT aneuploidy inference, run per sample with immune and
#       endothelial cells as the diploid reference;
#   (b) re-clustering of the mesenchymal mega-cluster after integration;
#   (c) scoring of a published SyS signature (Sun et al. 2022);
#   (d) separation of tumour (mesenchymal / Epcam+ epithelial) from CAFs.
#
# Supports: Fig. 4F (mesenchymal vs epithelial tumour compartments),
#           Sup. Fig. 5F (SyS score), Sup. Fig. 5G (CopyKAT ploidy),
#           Sup. Fig. 5I (Epcam).
#
# Input   : data/objects/all.cells_annotated.rds  (script 01)
# Outputs : data/objects/all.cells_CNV.rds
#           data/objects/mesenchymal_filtered.rds
#           data/objects/all.cells_final.rds  (cell_type used in Fig. 4E)

source("R/00_config.R")

suppressPackageStartupMessages({
  library(Seurat)
  library(stringr)
  library(ggplot2)
  library(copykat)
  library(UCell)
  library(Nebulosa)
})

obj <- readRDS(file.path(objects.dir, "all.cells_annotated.rds"))


# 1. CopyKAT -------------------------------------------------------------

# group the immune compartments and drop the two unassigned clusters
Idents(obj) <- obj$major_celltype
obj <- RenameIdents(obj,
                    "B cells"      = "Lymphoid",
                    "CD8 T cells"  = "Lymphoid",
                    "CD4 T cells"  = "Lymphoid",
                    "Other immune" = "Lymphoid",
                    "Mononuclear"  = "Myeloid",
                    "Granulocytes" = "Myeloid")
obj <- subset(obj, idents = c("Unknown", "Pericyte"), invert = TRUE)
obj$copykat_group <- Idents(obj)

# keep all mesenchymal cells and 100 reference cells per normal type and sample
set.seed(SEED)
ref.types <- c("Myeloid", "Lymphoid", "Endothelial")
ref.cells <- unlist(lapply(levels(factor(obj$sample)), function(s) {
  unlist(lapply(ref.types, function(ct) {
    cells <- colnames(obj)[obj$sample == s & obj$copykat_group == ct]
    sample(cells, min(100, length(cells)))
  }))
}))
cells.keep <- c(colnames(obj)[obj$copykat_group == "Mesenchymal"], ref.cells)
obj.ck <- obj[, cells.keep]

ck.dir <- file.path(results.dir, "CNV")
if (!dir.exists(ck.dir)) dir.create(ck.dir, recursive = TRUE)

# CopyKAT is run one sample at a time (recommended, avoids batch artefacts)
predictions <- list()
for (s in levels(factor(obj.ck$sample))) {
  sc.temp <- subset(obj.ck, subset = sample == s)
  counts.temp <- as.matrix(LayerData(sc.temp, assay = "RNA", layer = "counts"))
  normal.cells <- colnames(sc.temp)[sc.temp$copykat_group %in% ref.types]

  ck <- copykat(rawmat = counts.temp,
                norm.cell.names = normal.cells,
                id.type = "S", genome = "mm10",
                ngene.chr = 5, win.size = 25, KS.cut = 0.1,
                distance = "euclidean",
                sam.name = file.path(ck.dir, paste0("copykat_", s)),
                output.seg = "FALSE", plot.genes = "TRUE",
                n.cores = N_CORES)

  predictions[[s]] <- data.frame(ck$prediction)
  saveRDS(ck, file.path(objects.dir, paste0("copykat_", s, ".rds")))
  rm(sc.temp, counts.temp, ck)
}

# transfer the per-cell ploidy call to the full object
pred <- do.call(rbind, predictions)
rownames(pred) <- sub("^[^.]+\\.", "", rownames(pred))
obj$copykat.pred <- NA
common <- intersect(rownames(pred), colnames(obj))
obj$copykat.pred[common] <- pred[common, "copykat.pred"]
table(obj$copykat.pred, obj$copykat_group, useNA = "ifany")

saveRDS(obj, file.path(objects.dir, "all.cells_CNV.rds"))


# 2. re-clustering of the mesenchymal compartment -------------------------

mes <- subset(obj, subset = copykat_group == "Mesenchymal")
DefaultAssay(mes) <- "RNA"
mes[["RNA"]] <- split(mes[["RNA"]], f = mes$sample)

mes <- NormalizeData(mes)
mes <- FindVariableFeatures(mes)
mes <- ScaleData(mes)
mes <- RunPCA(mes)
mes <- IntegrateLayers(mes, method = CCAIntegration,
                       orig.reduction = "pca",
                       new.reduction = "integrated.cca", verbose = FALSE)
mes <- FindNeighbors(mes, reduction = "integrated.cca", dims = 1:30)
mes <- FindClusters(mes, resolution = 0.8, cluster.name = "cca_clusters")
mes <- RunUMAP(mes, reduction = "integrated.cca", dims = 1:30,
               reduction.name = "umap.cca")
mes <- JoinLayers(mes)

# drop clusters that are not part of the mesenchymal/tumour continuum:
# residual immune cells (13, 15, 16, 18), adipocytes (21) and two
# unassigned clusters (14, 20)
mes <- subset(mes, idents = c("0","1","2","3","4","5","6","7","8","9",
                              "10","11","12","17","19"))
mes$seurat_clusters <- droplevels(factor(mes$seurat_clusters))

mes.cluster.colors <- scPalette(length(levels(mes$seurat_clusters)))
names(mes.cluster.colors) <- levels(mes$seurat_clusters)

DimPlot(mes, reduction = "umap.cca", group.by = "seurat_clusters",
        cols = mes.cluster.colors, label = TRUE, label.box = TRUE,
        label.size = 5) + ggtitle("Mesenchymal subclusters")
save.plot("mesenchymal_clusters_umap", width = 8, height = 7, subdir = "mesenchymal")

# CopyKAT ploidy on the mesenchymal embedding (Sup. Fig. 5G)
DimPlot(mes, reduction = "umap.cca", group.by = "copykat.pred",
        cols = c(aneuploid = "red", diploid = "darkblue"), na.value = "grey90") +
  ggtitle("CopyKAT")
save.plot("mesenchymal_copykat", width = 7, height = 6, subdir = "mesenchymal")


# 3. SyS signature score (Sup. Fig. 5F) -----------------------------------

# differentially expressed genes of human SyS vs adjacent normal tissue
# (Sun et al. 2022, PMID 36118864); human symbols are converted to the mouse
# convention with str_to_title(), top 100 up- and down-regulated genes
SyS <- read.csv(file.path(genelist.dir, "DEGs_Sun.2022.csv"), row.names = 1)
SyS$Symbol <- str_to_title(SyS$Symbol)
SyS <- SyS[SyS$Symbol %in% rownames(mes), ]
sys.up   <- SyS$Symbol[order(SyS$log2FoldChange, decreasing = TRUE)][1:100]
sys.down <- SyS$Symbol[order(SyS$log2FoldChange, decreasing = FALSE)][1:100]

mes <- AddModuleScore_UCell(
  mes,
  features = list(Sys_Score = c(paste0(sys.up, "+"), paste0(sys.down, "-"))),
  name = "", maxRank = 3000, ncores = N_CORES)

plot_density(mes, "Sys_Score", reduction = "umap.cca", pal = "viridis") +
  ggtitle("SyS score (Sun et al. 2022)")
save.plot("mesenchymal_SyS_score", width = 7, height = 6, subdir = "mesenchymal")


# 4. tumour vs CAF assignment (Fig. 4F, Sup. Fig. 5I) ---------------------

# Epcam marks the epithelial component of the biphasic SSM2 tumours
plot_density(mes, "Epcam", reduction = "umap.cca", pal = "viridis") +
  ggtitle("Epcam expression")
save.plot("mesenchymal_Epcam", width = 7, height = 6, subdir = "mesenchymal")

# clusters are assigned to tumour (aneuploid, SyS-score high), epithelial
# tumour (Epcam+, cluster 10) or cancer-associated fibroblasts
Idents(mes) <- mes$seurat_clusters
mes <- RenameIdents(mes,
                    "0"  = "Tumor",       "1"  = "Tumor",
                    "2"  = "Fibroblasts", "3"  = "Tumor",
                    "4"  = "Tumor",       "5"  = "Tumor",
                    "6"  = "Tumor",       "7"  = "Fibroblasts",
                    "8"  = "Tumor",       "9"  = "Tumor",
                    "10" = "Epithelial",  "11" = "Fibroblasts",
                    "12" = "Fibroblasts", "17" = "Tumor",
                    "19" = "Fibroblasts")
mes$tumor.group <- Idents(mes)
table(mes$tumor.group, mes$sample)

DimPlot(mes, reduction = "umap.cca", group.by = "tumor.group",
        cols = scPalette(3), label = TRUE, label.box = TRUE, label.size = 5) +
  ggtitle("Mesenchymal compartments")
save.plot("mesenchymal_compartments", width = 8, height = 7, subdir = "mesenchymal")

saveRDS(mes, file.path(objects.dir, "mesenchymal_filtered.rds"))


# 5. final cell type labels in the all-cell object (Fig. 4E) --------------

# the tumour / CAF distinction obtained on the re-clustered mesenchymal
# compartment is transferred back to the all-cell object
Idents(obj) <- obj$major_celltype
obj <- RenameIdents(obj, "Mesenchymal" = "Tumor", "Mononuclear" = "MNPs")
obj <- SetIdent(obj, cells = colnames(mes)[mes$tumor.group == "Fibroblasts"],
                value = "CAFs")
# fixed level order, so that the compartments keep the same colour everywhere
obj$cell_type <- factor(as.character(Idents(obj)),
                        levels = c("Tumor", "CAFs", "Endothelial", "Pericyte",
                                   "MNPs", "Granulocytes", "B cells",
                                   "CD4 T cells", "CD8 T cells"))
stopifnot(!anyNA(obj$cell_type))
table(obj$cell_type, obj$condition)

# the tumour subcluster labels (T1-T9) and the signature scores are added to
# this object by R/08_prepare_zenodo_objects.R, once scripts 03-04 have run

cell.colors <- scPalette(length(levels(obj$cell_type)))
names(cell.colors) <- levels(obj$cell_type)
saveRDS(cell.colors, file.path(objects.dir, "cell_colors.rds"))

DimPlot(obj, reduction = "umap.unintegrated", group.by = "cell_type",
        cols = cell.colors, label = TRUE, label.box = TRUE,
        label.size = 5, repel = TRUE) +
  ggtitle("Major cell types") + xlab("UMAP 1") + ylab("UMAP 2")
save.plot("major_cell_types", width = 10, height = 8, subdir = "annotation")

saveRDS(obj, file.path(objects.dir, "all.cells_final.rds"))


# end ---------------------------------------------------------------------
sessionInfo()
