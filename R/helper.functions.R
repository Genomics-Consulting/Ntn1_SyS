# helper.functions.R ------------------------------------------------------
#
# Small set of functions used by the Ntn1_SyS scripts.


# colours -----------------------------------------------------------------

#' Discrete palette for single-cell plots (palette taken from CellChat)
#'
#' @param n number of colours required; interpolated when n > 26.
scPalette <- function(n) {
  colorSpace <- c('#E41A1C','#377EB8','#4DAF4A','#984EA3','#F29403','#F781BF',
                  '#BC9DCC','#A65628','#54B0E4','#222F75','#1B9E77','#B2DF8A',
                  '#E3BE00','#FB9A99','#E7298A','#910241','#00CDD1','#A6CEE3',
                  '#CE1261','#5E4FA2','#8CA77B','#00441B','#DEDC00','#DCF0B9',
                  '#8DD3C7','#999999')
  if (n <= length(colorSpace)) colorSpace[1:n]
  else grDevices::colorRampPalette(colorSpace)(n)
}


# cell sampling -----------------------------------------------------------

#' Balance the number of cells per cell type across samples
#'
#' For every cell type, the number of cells kept per sample is set to the
#' smallest number observed for that cell type across samples. Used before
#' cell-cell communication inference so that no sample dominates a compartment.
#'
#' @param seurat_obj Seurat object.
#' @param sample_group_by metadata column holding sample identifiers.
#' @param celltype_group_by metadata column holding cell type labels.
#' @param max_cells optional upper bound of cells kept per sample and cell type.
#' @param seed random seed (sampling is random).
downsample.by.celltype <- function(seurat_obj, sample_group_by, celltype_group_by,
                                   max_cells = NULL, seed = 123) {
  set.seed(seed)
  meta <- seurat_obj[[]]
  stopifnot(all(c(sample_group_by, celltype_group_by) %in% colnames(meta)))

  cells.keep <- character(0)
  for (ct in unique(as.character(meta[[celltype_group_by]]))) {
    idx <- which(as.character(meta[[celltype_group_by]]) == ct)
    counts.per.sample <- table(droplevels(factor(meta[[sample_group_by]][idx])))
    if (length(counts.per.sample) == 0) next
    n.keep <- min(counts.per.sample)
    if (!is.null(max_cells)) n.keep <- min(n.keep, max_cells)
    for (s in names(counts.per.sample)) {
      cells <- rownames(meta)[idx][as.character(meta[[sample_group_by]][idx]) == s]
      cells.keep <- c(cells.keep, sample(cells, min(n.keep, length(cells))))
    }
  }
  message("cells kept after balancing: ", length(unique(cells.keep)))
  subset(seurat_obj, cells = unique(cells.keep))
}


# cell type scoring (ScType) ----------------------------------------------

#' Score clusters with ScType using a custom marker table
#'
#' Wrapper around the ScType functions (Ianevski et al., Nat Commun 2022)
#' sourced from the ScType repository. Marker sets are supplied as a named
#' list of gene symbols; scores are summed per cluster and the top-scoring
#' cell type is assigned, with low-confidence clusters labelled "Unknown"
#' (ScType default: score < ncells/4).
#'
#' @param obj Seurat object with scaled data in the active assay.
#' @param gs_positive named list of positive marker genes per cell type.
#' @param cluster_col metadata column with cluster identities.
#' @return the Seurat object with an added 'ScType' metadata column.
run.sctype <- function(obj, gs_positive, cluster_col = "seurat_clusters") {
  stopifnot(exists("sctype_score"))  # sourced from the ScType repository
  scaled <- as.matrix(SeuratObject::LayerData(obj, layer = "scale.data"))
  rownames(scaled) <- toupper(rownames(scaled))
  gs_positive <- lapply(gs_positive, toupper)

  es.max <- sctype_score(scRNAseqData = scaled, scaled = TRUE,
                         gs = gs_positive, gs2 = NULL)

  clusters <- obj[[cluster_col, drop = TRUE]]
  scores <- do.call(rbind, lapply(unique(clusters), function(cl) {
    cells <- colnames(obj)[clusters == cl]
    s <- sort(rowSums(es.max[, cells, drop = FALSE]), decreasing = TRUE)
    data.frame(cluster = cl, type = names(s)[1], score = s[1],
               ncells = length(cells), row.names = NULL)
  }))
  scores$type[scores$score < scores$ncells / 4] <- "Unknown"

  obj$ScType <- scores$type[match(clusters, scores$cluster)]
  obj
}


# deposited objects ------------------------------------------------------

#' Rebuild the tumour-compartment object from the deposited all-cell object
#'
#' The malignant cells were clustered and embedded within the mesenchymal
#' compartment; that embedding cannot be stored as a `DimReduc` of the
#' all-cell object (a reduction must cover every cell), so it is kept in
#' `Misc(obj, "tumor.umap.cca")`. This function extracts the malignant cells
#' and re-attaches the embedding as the `umap.cca` reduction, giving an object
#' equivalent to `tumor_subclusters.rds`.
#'
#' @param obj.all deposited all-cell Seurat object.
tumor.from.all.cells <- function(obj.all) {
  emb <- SeuratObject::Misc(obj.all, "tumor.umap.cca")
  if (is.null(emb))
    stop("the object does not carry Misc(obj, 'tumor.umap.cca')")
  tumor <- subset(obj.all, cells = rownames(emb))
  tumor[["umap.cca"]] <- SeuratObject::CreateDimReducObject(
    embeddings = emb[colnames(tumor), , drop = FALSE],
    key = "umapcca_", assay = SeuratObject::DefaultAssay(tumor))
  tumor$tumor.clusters   <- droplevels(tumor$tumor.clusters)
  tumor$major.tumor.type <- droplevels(tumor$major.tumor.type)
  tumor$tumor.group      <- droplevels(tumor$tumor.group)
  tumor
}


# pseudobulk --------------------------------------------------------------

#' Sum raw counts per group of cells
#'
#' Replacement for the archived 'Matrix.utils::aggregate.Matrix' used in the
#' working repository: counts are summed over cells sharing the same grouping
#' label, which gives exactly the same integer pseudobulk matrix.
#'
#' @param counts sparse gene x cell count matrix.
#' @param groups character/factor vector of length ncol(counts).
#' @return gene x group matrix of summed counts.
pseudobulk_counts <- function(counts, groups) {
  stopifnot(ncol(counts) == length(groups))
  groups <- factor(groups)
  design <- Matrix::sparse.model.matrix(~ 0 + groups)
  colnames(design) <- levels(groups)
  out <- counts %*% design
  as.matrix(out)
}
