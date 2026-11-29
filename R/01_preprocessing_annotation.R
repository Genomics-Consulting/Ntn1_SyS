# 01_preprocessing_annotation.R -------------------------------------------
#
# scRNA-seq of SSM2 mouse synovial sarcoma (SyS) tumours, 10x Genomics
# Fixed RNA Profiling (Chromium Mouse Transcriptome Probe Set v1.0.1,
# 19,059 targeted genes), demultiplexed with cellranger-7.1.0 against
# mm10-2020-A.
#
# 8 samples: 4 vehicle/control antibody ("cont") and 4 NP137.
#
# Steps: QC filtering -> log-normalisation -> CCA integration -> clustering
#        -> cell type annotation (markers + SingleR + ScType) -> proportions.
#
# Supports: Fig. 4E (cell type UMAP), Sup. Fig. 5D (marker UMAPs),
#           Sup. Fig. 5E (cell type proportions), Sup. Fig. 5H (Ntn1/Unc5b).
#
# Output object: data/objects/all.cells_annotated.rds

source("R/00_config.R")

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(stringr)
  library(ggplot2)
  library(patchwork)
  library(hrbrthemes)
  library(Nebulosa)        # plot_density()
  library(SingleR)
  library(celldex)
  library(speckle)         # propeller()
})


# 1. load the filtered barcode matrices -----------------------------------

sample.names <- list.dirs(scrnaseq.dir, recursive = FALSE, full.names = FALSE)
h5.files <- list.files(scrnaseq.dir, pattern = "\\.h5$",
                       recursive = TRUE, full.names = TRUE)
stopifnot(length(h5.files) == length(sample.names), length(h5.files) == 8)

list.samples <- setNames(vector("list", length(h5.files)), sample.names)
for (i in seq_along(h5.files)) {
  counts <- Read10X_h5(h5.files[i])
  list.samples[[i]] <- CreateSeuratObject(counts, project = "Ntn1_SyS")
  list.samples[[i]]$sample <- sample.names[i]
}


# 2. QC filtering ---------------------------------------------------------

# mitochondrial content per cell (the probe panel contains no ribosomal
# probes, so a percent.ribo metric would be 0 for every cell)
list.samples <- lapply(list.samples, PercentageFeatureSet,
                       pattern = "^mt-", col.name = "percent.mt")

# QC thresholds as reported in the Methods: 1000-8000 detected features per
# cell and < 25% mitochondrial counts
list.samples <- lapply(list.samples, subset,
                       subset = nFeature_RNA > 1000 &
                                nFeature_RNA < 8000 &
                                percent.mt < 25)
sapply(list.samples, ncol)

saveRDS(list.samples, file.path(objects.dir, "list.samples.filtered.rds"))


# 3. merge and normalise --------------------------------------------------

obj <- merge(list.samples[[1]], y = list.samples[-1],
             add.cell.ids = names(list.samples), project = "Ntn1_SyS")

# treatment group is encoded in the sample name (e.g. "3317_NP137", "3322_cont")
obj$condition <- gsub("cont", "Control", str_sub(obj$sample, 6, -1))
obj$condition <- factor(obj$condition, levels = CONDITIONS)
table(obj$sample, obj$condition)

# log-normalisation (LogNormalize) is used rather than SCTransform: on this
# probe-based dataset it gave clusters that were consistently represented in
# both treatment groups (see MODIFICATIONS.md, note on normalisation).
obj <- NormalizeData(obj)
obj <- FindVariableFeatures(obj)
obj <- ScaleData(obj)
obj <- RunPCA(obj)

# embedding before integration; kept because the all-cell panels of the
# manuscript are displayed on this reduction
obj <- RunUMAP(obj, dims = 1:30, reduction = "pca",
               reduction.name = "umap.unintegrated")

VlnPlot(obj, c("nFeature_RNA", "nCount_RNA", "percent.mt"),
        group.by = "sample", ncol = 3)
save.plot("QC_violin_by_sample", width = 12, height = 5, subdir = "QC")


# 4. sample integration (anchor-based CCA) --------------------------------

obj <- IntegrateLayers(obj, method = CCAIntegration,
                       orig.reduction = "pca",
                       new.reduction = "integrated.cca",
                       verbose = FALSE)

obj <- FindNeighbors(obj, reduction = "integrated.cca", dims = 1:30)
obj <- FindClusters(obj, resolution = 0.5, cluster.name = "cca_clusters")
obj <- RunUMAP(obj, reduction = "integrated.cca", dims = 1:30,
               reduction.name = "umap.cca")
obj <- JoinLayers(obj)

DimPlot(obj, reduction = "umap.unintegrated", label = TRUE) + NoLegend()
save.plot("clusters_umap", width = 8, height = 7, subdir = "QC")

saveRDS(obj, file.path(objects.dir, "all.cells_integrated.rds"))


# 5. cell type annotation -------------------------------------------------

## 5a. canonical markers
known.markers <- c("Ptprc", "Cd3e", "Cd19", "Cd86", "Cxcr2", "Csf1r",
                   "Pdgfra", "Vim", "Pecam1", "Epcam", "Mki67")
DotPlot(obj, features = known.markers) + RotatedAxis()
save.plot("marker_dotplot", width = 10, height = 8, subdir = "annotation")

## 5b. SingleR against the mouse bulk reference
ref <- celldex::MouseRNAseqData()
pred.main <- SingleR(test = LayerData(obj, layer = "counts"),
                     ref = ref, labels = ref$label.main)
obj$SingleR_main <- pred.main$labels

## 5c. ScType with a muscle / soft tissue marker panel
# ScType functions are sourced from the authors' repository (no CRAN release)
source("https://raw.githubusercontent.com/IanevskiAleksandr/sc-type/master/R/sctype_score_.R")

# CellMarker 2.0 table, see data/README.md for the download link
gs <- read.csv(file.path(genelist.dir, "Cell_marker_All.csv")) |> na.omit()
gs <- gs[gs$Symbol %in% rownames(obj) &
         gs$species == "Mouse" &
         gs$tissue_class %in% c("Muscle", "Skeletal muscle", "Soft tissue",
                                "Articular Cartilage", "Tendon", "Blood"),
         c("cell_name", "Symbol")]
gs <- gs[gs$cell_name %in% names(which(table(gs$cell_name) > 3)), ]
gs.list <- lapply(split(gs$Symbol, gs$cell_name), unique)

# ScType scores z-scaled expression; scaling is restricted to the marker genes
# so that a single 'scale.data' layer is available on the joined object
obj <- ScaleData(obj, features = intersect(unique(unlist(gs.list)), rownames(obj)),
                 verbose = FALSE)
obj <- run.sctype(obj, gs_positive = gs.list, cluster_col = "seurat_clusters")

DimPlot(obj, reduction = "umap.unintegrated", group.by = "ScType",
        label = TRUE, label.box = TRUE, repel = TRUE) + NoLegend()
save.plot("ScType_umap", width = 9, height = 8, subdir = "annotation")

## 5d. manual consolidation of the 31 clusters into major cell types
# NOTE: this mapping is specific to the clustering stored in the object above.
# Cluster numbering is not guaranteed to be identical after a re-run with a
# different Seurat/BLAS version - check the markers before re-using it.
Idents(obj) <- obj$seurat_clusters
obj <- RenameIdents(obj,
                    "0"  = "B cells",      "1"  = "Mesenchymal",
                    "2"  = "Mesenchymal",  "3"  = "Mesenchymal",
                    "4"  = "CD8 T cells",  "5"  = "Mesenchymal",
                    "6"  = "Endothelial",  "7"  = "Mononuclear",
                    "8"  = "B cells",      "9"  = "CD4 T cells",
                    "10" = "Other immune", "11" = "CD4 T cells",
                    "12" = "Other immune", "13" = "Mesenchymal",
                    "14" = "Mononuclear",  "15" = "Mesenchymal",
                    "16" = "Granulocytes", "17" = "Other immune",
                    "18" = "Other immune", "19" = "Mesenchymal",
                    "20" = "Other immune", "21" = "Granulocytes",
                    "22" = "Mononuclear",  "23" = "Other immune",
                    "24" = "Unknown",      "25" = "Pericyte",
                    "26" = "Unknown",      "27" = "Pericyte",
                    "28" = "Mesenchymal",  "29" = "Mononuclear",
                    "30" = "Granulocytes")
obj$major_celltype <- Idents(obj)
table(obj$major_celltype, obj$sample)

# clusters without a consistent annotation (mixed immune signals, no
# distinctive markers) are removed before the reported analyses; the deposited
# object contains the 23 remaining clusters / 66,923 cells
obj <- subset(obj, idents = c("Other immune", "Unknown"), invert = TRUE)
obj$major_celltype  <- droplevels(obj$major_celltype)
obj$seurat_clusters <- droplevels(factor(obj$seurat_clusters))
obj$ScType          <- factor(obj$ScType)
dim(obj)

cell.colors <- scPalette(length(levels(obj$major_celltype)))
names(cell.colors) <- levels(obj$major_celltype)

DimPlot(obj, reduction = "umap.unintegrated", group.by = "major_celltype",
        cols = cell.colors, label = TRUE, label.box = TRUE,
        label.size = 5, repel = TRUE) +
  ggtitle("Major cell types") + xlab("UMAP 1") + ylab("UMAP 2")
save.plot("major_celltypes_umap", width = 10, height = 8, subdir = "annotation")

saveRDS(obj, file.path(objects.dir, "all.cells_annotated.rds"))


# 6. cell type composition (Sup. Fig. 5E) ---------------------------------

meta <- obj[[]]

tab <- as.data.frame(t(table(meta$condition, meta$major_celltype)))
colnames(tab) <- c("Cell_type", "Condition", "Cells")
ggplot(tab, aes(Condition, Cells, fill = Cell_type)) +
  geom_bar(position = "fill", stat = "identity") +
  scale_fill_manual(values = cell.colors) +
  theme_ipsum(base_family = "sans") +
  labs(x = NULL, y = "Proportion of cells", title = "Cell type proportions")
save.plot("celltype_proportions_by_condition", width = 5, height = 5,
          subdir = "proportions")

# proportion test that accounts for the 4 vs 4 biological replicates
prop.results <- propeller(clusters = meta$major_celltype,
                          sample = meta$sample, group = meta$condition)
write.csv(prop.results,
          file.path(results.dir, "proportions", "propeller_major_celltypes.csv"))


# 7. Ntn1 / Unc5b expression (Sup. Fig. 5H) -------------------------------

plot_density(obj, c("Ntn1", "Unc5b"), reduction = "umap.unintegrated",
             pal = "viridis", method = "wkde") &
  xlab("UMAP 1") & ylab("UMAP 2")
save.plot("netrin_genes_density", width = 12, height = 6, subdir = "annotation")


# end ---------------------------------------------------------------------
sessionInfo()
