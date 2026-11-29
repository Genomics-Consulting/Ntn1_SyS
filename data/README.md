# Input data

No primary data are versioned in this repository. Two kinds of input exist:

* the **processed Seurat objects** deposited on Zenodo, which are enough to
  reproduce every scRNA-seq result of the manuscript (recommended entry point);
* the **raw 10x matrices**, needed only to re-run the pipeline from scratch
  (scripts 01-02).

Expected layout, **relative to the project root** (the folder containing
`Ntn1_SyS.Rproj`):

```
data/
├── objects/                      # deposited / intermediate Seurat objects
│   ├── all.cells_final.rds       # Zenodo, 66,923 cells  (~1.4 GB)
│   └── tumor_subclusters.rds     # Zenodo, 21,954 cells  (~0.6 GB)
├── scRNAseq/                     # raw matrices, one directory per sample
│   ├── 3317_NP137/sample_filtered_feature_bc_matrix.h5
│   ├── 3318_cont/sample_filtered_feature_bc_matrix.h5
│   └── ...                       # 4 "_NP137" and 4 "_cont" samples
└── genelists/                    # external gene lists (see below)
```

The treatment group is parsed from the sample directory / `sample` label
(`*_NP137` -> NP137, `*_cont` -> Control), so keep that naming convention.

---

## 1. Deposited Seurat objects (Zenodo)

Both objects were produced with Seurat v5, carry the `RNA` assay with the
`counts` (raw UMI/probe counts) and `data` (log-normalised) layers, and a
`Misc()` provenance entry (`Misc(obj, "provenance")`). Scaled data and
nearest-neighbour graphs were removed: they are recomputed in seconds when a
script needs them.

### `all.cells_final.rds` — all cells

66,923 cells x 19,059 genes, 8 samples. QC-filtered, log-normalised,
integrated with anchor-based CCA, clustered at resolution 0.5 and annotated.
Clusters without a consistent annotation ("Other immune", "Unknown") were
removed, leaving 23 clusters.

Reductions: `pca`, `umap.unintegrated` (computed before integration — this is
the embedding shown in the all-cell panels of the manuscript),
`integrated.cca`, `umap.cca`.

| Metadata column | Content |
| --- | --- |
| `nCount_RNA`, `nFeature_RNA`, `percent.mt` | QC metrics per cell |
| `sample` | 8 tumours (`3317_NP137` … `3324_cont`) |
| `condition` | `Control` (vehicle / NP001) or `NP137` |
| `seurat_clusters` | CCA clusters, resolution 0.5 (23 levels) |
| `major_celltype` | first-level annotation (markers + SingleR + ScType) |
| `ScType` | automated ScType call per cluster |
| `cell_type` | compartments used in Fig. 4E and for CellChat: `Tumor`, `CAFs`, `Endothelial`, `Pericyte`, `MNPs`, `Granulocytes`, `B cells`, `CD4 T cells`, `CD8 T cells` |
| `tumor.group` | mesenchymal compartment split: `Tumor`, `Epithelial`, `Fibroblasts`; `NA` elsewhere |
| `tumor.clusters` | tumour subclusters `T1`–`T9`; `NA` outside the malignant compartment |
| `major.tumor.type` | `Mesenchymal` (T1–T8) or `Epithelial` (T9); `NA` elsewhere |
| `copykat.pred` | CopyKAT call (`aneuploid` / `diploid`); `NA` for cells not submitted to CopyKAT (immune/endothelial cells outside the 100-cell reference sets) |
| `Sys_Score`, `EMT_UCell`, `MSC_UCell` | UCell scores reported in the manuscript; `NA` outside the malignant compartment |

`Misc(obj, "tumor.umap.cca")` stores the mesenchymal-level UMAP coordinates of
the 21,954 malignant cells. A Seurat reduction must cover every cell of an
object, so this embedding is kept as a matrix and re-attached by
`tumor.from.all.cells()` (`R/helper.functions.R`) when the tumour object is
not available.

### `tumor_subclusters.rds` — malignant compartment

21,954 cells, i.e. the cells with a `tumor.clusters` label above, re-clustered
and re-embedded **within the mesenchymal compartment** (`pca`,
`integrated.cca`, `umap.cca`). This is the object used for Fig. 4F–H, Fig. 5A–B
and Sup. Fig. 6A–D; `seurat_clusters` holds the mesenchymal clustering
(resolution 0.8) from which `T1`–`T9` were named.

Metadata: `nCount_RNA`, `nFeature_RNA`, `percent.mt`, `sample`, `condition`,
`seurat_clusters`, `tumor.group`, `tumor.clusters`, `major.tumor.type`,
`copykat.pred`, `Sys_Score`, `EMT_UCell`, `MSC_UCell`.

### Which script needs which object

| Script | Needs |
| --- | --- |
| 01, 02 | raw matrices (`data/scRNAseq/`) + gene lists |
| 03 | `mesenchymal_filtered.rds` (written by script 02) |
| 04 | `tumor_subclusters.rds` (or `all.cells_final.rds`, from which the tumour object is rebuilt) |
| 05 | `tumor_scores.rds` (written by script 04) |
| 06 | `all.cells_final.rds` |
| 07 | `all.cells_final.rds` + `tumor_scores.rds` (+ `mesenchymal_filtered.rds` if available, for Sup. Fig. 5F–G with the CAFs) |

---

## 2. Raw scRNA-seq matrices

10x Genomics Chromium Fixed RNA Profiling (Mouse Transcriptome Probe Set
v1.0.1, 19,059 targeted genes), demultiplexed with `cellranger-7.1.0` against
`mm10-2020-A`. The filtered feature-barcode matrices will be available from
GEO upon publication (accession to be added here).

Note that the probe panel contains no ribosomal probes, so a `percent.ribo`
QC metric is 0 for every cell and is not computed.

## 3. Gene lists (`data/genelists/`)

| File | Content | Source |
| --- | --- | --- |
| `DEGs_Sun.2022.csv` | DEGs of human SyS vs adjacent normal tissue; columns `Symbol`, `log2FoldChange`. Used for the SyS score (Sup. Fig. 5F). | Sun et al. 2022, PMID 36118864 (supplementary table) |
| `Cell_marker_All.csv` | CellMarker 2.0 marker table used by ScType; columns `species`, `tissue_class`, `cell_name`, `Symbol`. | http://117.50.127.228/CellMarker/ |

The EMT signature is retrieved at run time from MSigDB (mouse Hallmark
collection, through `escape`/`msigdbr`); the MSC marker panel is defined
inline in `R/04_signature_scores.R`.

## 4. Spatial transcriptomics

The Xenium analyses (Fig. 5D–H, Sup. Fig. 7–8) were performed in Python
(Scanpy, Squidpy, BANKSY, Harmony) and are **not** part of this repository.
