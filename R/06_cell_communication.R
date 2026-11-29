# 06_cell_communication.R -------------------------------------------------
#
# Cell-cell communication between the broad compartments of the SSM2 tumours
# (tumour cells, CAFs, myeloid, lymphoid and stromal cells), inferred
# separately for vehicle- and NP137-treated samples and then compared.
#
# To avoid a sample or a compartment dominating the inference, the object is
# balanced before running CellChat (at most 50 cells per cell type and per
# sample, as stated in the Methods).
#
# Supports: Fig. 5C (differential interaction strength chord diagram),
#           Sup. Fig. 6E (number of interactions and interaction strength).
#
# Input   : data/objects/all.cells_final.rds   (script 02)
# Outputs : data/objects/cellchat.by.condition.rds, results/cellchat/*

source("R/00_config.R")

suppressPackageStartupMessages({
  library(Seurat)
  library(CellChat)
  library(ggplot2)
  library(patchwork)
})

cc.dir <- file.path(results.dir, "cellchat")
if (!dir.exists(cc.dir)) dir.create(cc.dir, recursive = TRUE)

obj <- readRDS(file.path(objects.dir, "all.cells_final.rds"))


# 1. compartments and cell balancing --------------------------------------

# cell types are grouped into the five compartments of Fig. 5C; clusters
# without a consistent annotation were already removed in script 01
Idents(obj) <- obj$cell_type
drop.idents <- intersect(c("Other immune", "Unknown"), levels(Idents(obj)))
if (length(drop.idents) > 0)
  obj <- subset(obj, idents = drop.idents, invert = TRUE)

obj <- RenameIdents(obj,
                    "MNPs"         = "Myeloid",
                    "Granulocytes" = "Myeloid",
                    "B cells"      = "Lymphoid",
                    "CD8 T cells"  = "Lymphoid",
                    "CD4 T cells"  = "Lymphoid",
                    "Endothelial"  = "Stromal",
                    "Pericyte"     = "Stromal")
obj$cellchat.cat <- factor(as.character(Idents(obj)),
                           levels = c("Tumor", "CAFs", "Stromal",
                                      "Myeloid", "Lymphoid"))
table(obj$cellchat.cat, obj$sample)

sc <- downsample.by.celltype(obj,
                             sample_group_by = "sample",
                             celltype_group_by = "cellchat.cat",
                             max_cells = 50, seed = SEED)
table(sc$cellchat.cat, sc$sample)
saveRDS(sc, file.path(objects.dir, "cellchat_input.rds"))


# 2. CellChat per condition ----------------------------------------------

CellChatDB <- subsetDB(CellChatDB.mouse)      # protein signalling only
options(future.globals.maxSize = 8000 * 1024^2)
future::plan("sequential")                     # reproducible, modest memory

object.list <- list()
for (cond in levels(sc$condition)) {
  sc.temp <- subset(sc, subset = condition == cond)
  sc.temp$cellchat.cat <- droplevels(sc.temp$cellchat.cat)
  Idents(sc.temp) <- sc.temp$cellchat.cat

  cellchat <- createCellChat(sc.temp, group.by = "cellchat.cat", assay = "RNA")
  cellchat@DB <- CellChatDB
  cellchat <- subsetData(cellchat)
  cellchat <- identifyOverExpressedGenes(cellchat)
  cellchat <- identifyOverExpressedInteractions(cellchat)
  cellchat <- computeCommunProb(cellchat)
  cellchat <- filterCommunication(cellchat, min.cells = 50)
  cellchat <- computeCommunProbPathway(cellchat)
  cellchat <- aggregateNet(cellchat)
  cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")

  write.csv(subsetCommunication(cellchat),
            file.path(cc.dir, paste0(cond, "_cellchat_interactions.csv")))
  object.list[[cond]] <- cellchat
}

saveRDS(object.list, file.path(objects.dir, "cellchat.by.condition.rds"))


# 3. comparison between conditions ---------------------------------------

object.list <- readRDS(file.path(objects.dir, "cellchat.by.condition.rds"))
cellchat <- mergeCellChat(object.list, add.names = names(object.list))

## total number of interactions and interaction strength (Sup. Fig. 6E)
gg1 <- compareInteractions(cellchat, show.legend = FALSE, group = c(1, 2),
                           measure = "count", size.text = 14,
                           title.name = "Number of Interactions")
gg2 <- compareInteractions(cellchat, show.legend = FALSE, group = c(1, 2),
                           measure = "weight", size.text = 14,
                           title.name = "Interaction Strength")
save.plot("interactions_count_strength", plot = gg1 + gg2,
          width = 8, height = 4, subdir = "cellchat")

## differential interaction strength (Fig. 5C)
# chord diagrams are base-graphics plots: they are written directly to a pdf
# device. Red edges = stronger in NP137, blue edges = weaker in NP137
# (second vs first dataset of the merged object).
save.diff.chord <- function(file, measure, add.legend = FALSE) {
  pdf(file, width = 7, height = 6)
  on.exit(dev.off(), add = TRUE)
  par(mfrow = c(1, 1), xpd = TRUE)
  netVisual_diffInteraction(cellchat, weight.scale = TRUE, measure = measure,
                            comparison = c(1, 2))
  if (add.legend) {
    # the legend is optional: CellChat may close the plot region itself,
    # depending on the version, and the chord diagram is then self-explanatory
    try(legend("bottomleft", inset = c(0, 0), y.intersp = 1.4,
               legend = c("Stronger in NP137", "Weaker in NP137"),
               col = c("#b2182b", "#2166ac"), pch = 15, pt.cex = 2, bty = "n"),
        silent = TRUE)
  }
  invisible(file)
}
save.diff.chord(file.path(cc.dir, "differential_chord_weight.pdf"),
                measure = "weight", add.legend = TRUE)
save.diff.chord(file.path(cc.dir, "differential_chord_count.pdf"),
                measure = "count")

## heatmaps of the same comparison (quality control)
h1 <- netVisual_heatmap(cellchat, measure = "count", comparison = c(1, 2))
h2 <- netVisual_heatmap(cellchat, measure = "weight", comparison = c(1, 2))
pdf(file.path(cc.dir, "differential_heatmaps.pdf"), width = 10, height = 5)
print(h1 + h2)
dev.off()


# end ---------------------------------------------------------------------
sessionInfo()
