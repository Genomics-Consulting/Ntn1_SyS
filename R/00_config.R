# 00_config.R -------------------------------------------------------------
#
# Shared configuration for the Ntn1_SyS single-cell analysis.
# Sourced at the top of every numbered script; it must NOT run any analysis.
#
# Design rules used throughout this repository:
#  - all paths are RELATIVE to the project root (the folder containing
#    Ntn1_SyS.Rproj). Open the .Rproj in RStudio, or start R in that folder,
#    so that `getwd()` is the project root. No setwd() is used anywhere.
#  - raw inputs are read from data/, intermediate objects are written to
#    data/objects/, all figures/tables are written to results/.
#  - a single random seed is fixed here and re-used by every script.


# paths -------------------------------------------------------------------

data.dir     <- "data"                 # raw input data (not versioned)
genelist.dir <- file.path(data.dir, "genelists")
objects.dir  <- file.path(data.dir, "objects")   # intermediate Seurat objects
results.dir  <- "results"              # figures and tables

# scRNA-seq input: one sub-directory per sample, each containing the
# Cell Ranger (7.1.0) 'sample_filtered_feature_bc_matrix.h5' file.
scrnaseq.dir <- file.path(data.dir, "scRNAseq")

for (d in c(objects.dir, results.dir)) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
}


# reproducibility ---------------------------------------------------------

SEED <- 123
set.seed(SEED)

# number of workers used by the few parallel steps (CopyKAT, UCell, CellChat)
N_CORES <- max(1, min(8, parallel::detectCores() - 1))


# experimental design -----------------------------------------------------

# 8 SSM2 mouse SyS tumours: 4 vehicle (control antibody NP001, "cont")
# and 4 anti-netrin-1 (NP137), collected 10 days after treatment start.
CONDITIONS <- c("Control", "NP137")


# shared colour scales ----------------------------------------------------

condition.colors <- c(Control = "#0075DC", NP137 = "#FF5005")

# tumour subcluster colours (fixed so that T1-T9 keep the same colour in
# every panel of Figures 5A-B and Supplementary Figure 6C-D)
tumor.cluster.colors <- c(
  T1 = "#E41A1C", T2 = "#377EB8", T3 = "#984EA3", T4 = "#F29403",
  T5 = "#F781BF", T6 = "#BC9DCC", T7 = "#54B0E4", T8 = "#A65628",
  T9 = "#4DAF4A"
)

# major tumour compartments (Fig. 4F-H)
tumor.type.colors <- c(Mesenchymal = "#E41A1C", Epithelial = "#377EB8")


# helpers -----------------------------------------------------------------

source("R/helper.functions.R")

#' Read the tumour-compartment object (entry point of script 04)
#'
#' Uses `data/objects/tumor_subclusters.rds` - written by script 03 or
#' downloaded from Zenodo - and falls back to rebuilding it from the deposited
#' all-cell object, which stores the mesenchymal-level UMAP of the malignant
#' cells in `Misc()`.
read.tumor.subclusters <- function() {
  f.tumor <- file.path(objects.dir, "tumor_subclusters.rds")
  if (file.exists(f.tumor)) return(readRDS(f.tumor))

  f.all <- file.path(objects.dir, "all.cells_final.rds")
  if (!file.exists(f.all))
    stop("neither tumor_subclusters.rds nor all.cells_final.rds found in ",
         objects.dir, " - run scripts 01-03 or download the deposited objects")
  message("tumor_subclusters.rds not found: rebuilding the tumour object from ",
          basename(f.all))
  tumor.from.all.cells(readRDS(f.all))
}

# convenience wrapper: save the last ggplot as both png and pdf
save.plot <- function(filename, plot = ggplot2::last_plot(),
                      width = 7, height = 7, dpi = 300, subdir = NULL) {
  out <- if (is.null(subdir)) results.dir else file.path(results.dir, subdir)
  if (!dir.exists(out)) dir.create(out, recursive = TRUE)
  for (ext in c("png", "pdf")) {
    ggplot2::ggsave(file.path(out, paste0(filename, ".", ext)),
                    plot = plot, width = width, height = height,
                    dpi = dpi, bg = "white")
  }
  invisible(file.path(out, filename))
}
