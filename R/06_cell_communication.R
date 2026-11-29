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

# unassigned clusters are not informative for communication inference
Idents(obj) <- obj$cell_type
obj <- subset(obj, idents = c("Other immune", "Unknown"), invert = TRUE)

obj <- RenameIdents(obj,
                    "MNPs"         = "Myeloid",
                    "Granulocytes" = "Myeloid",
                    "B cells"      = "Lymphoid",
                    "CD8 T cells"  = "Lymphoid",
                    "CD4 T cells"  = "Lymphoid",
                    "Endothelial"  = "Stromal",
                    "Pericyte"     = "Stromal")
obj$cellchat.cat <- factor(Idents(obj))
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
gg1 + gg2
save.plot("interactions_count_strength", width = 8, height = 4,
          subdir = "cellchat")

## differential interaction strength (Fig. 5C)
# red = stronger in NP137, blue = weaker in NP137 (second vs first dataset)
pdf(file.path(cc.dir, "differential_chord_weight.pdf"), width = 7, height = 6)
par(mfrow = c(1, 1), xpd = TRUE)
netVisual_diffInteraction(cellchat, weight.scale = TRUE, measure = "weight",
                          comparison = c(1, 2))
legend("topright", inset = c(0.13, 0), y.intersp = 1.8,
       legend = c("Stronger in NP137", "Weaker in NP137"),
       col = c("#b2182b", "#2166ac"), pch = 15, pt.cex = 2, bty = "n")
dev.off()

pdf(file.path(cc.dir, "differential_chord_count.pdf"), width = 7, height = 6)
par(mfrow = c(1, 1), xpd = TRUE)
netVisual_diffInteraction(cellchat, weight.scale = TRUE, measure = "count",
                          comparison = c(1, 2))
dev.off()

## heatmaps of the same comparison (quality control)
pdf(file.path(cc.dir, "differential_heatmaps.pdf"), width = 10, height = 5)
print(netVisual_heatmap(cellchat, measure = "count", comparison = c(1, 2)) +
      netVisual_heatmap(cellchat, measure = "weight", comparison = c(1, 2)))
dev.off()


# end ---------------------------------------------------------------------
sessionInfo()
