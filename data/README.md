# Input data

No primary data are versioned in this repository. The scripts expect the
following layout **relative to the project root** (the folder containing
`Ntn1_SyS.Rproj`):

```
data/
├── scRNAseq/                     # one sub-directory per sample (n = 8)
│   ├── 3317_NP137/sample_filtered_feature_bc_matrix.h5
│   ├── 3318_cont/sample_filtered_feature_bc_matrix.h5
│   └── ...                       # 4 "_NP137" and 4 "_cont" samples
├── genelists/                    # external gene lists (see below)
└── objects/                      # intermediate objects written by the scripts
```

The treatment group is parsed from the sample directory name
(`*_NP137` -> NP137, `*_cont` -> Control), so keep that naming convention.

## scRNA-seq matrices

10x Genomics Chromium Fixed RNA Profiling (Mouse Transcriptome Probe Set
v1.0.1), demultiplexed with `cellranger-7.1.0` against `mm10-2020-A`.
The filtered feature-barcode matrices will be available from GEO upon
publication (accession to be added here).

## Gene lists (`data/genelists/`)

| File | Content | Source |
| --- | --- | --- |
| `DEGs_Sun.2022.csv` | Differentially expressed genes of human SyS vs adjacent normal tissue; columns `Symbol`, `log2FoldChange`. Used for the SyS score (Sup. Fig. 5F). | Sun et al. 2022, PMID 36118864 (supplementary table) |
| `Cell_marker_All.csv` | CellMarker 2.0 marker table used by ScType for cluster annotation; columns `species`, `tissue_class`, `cell_name`, `Symbol`. | http://117.50.127.228/CellMarker/ |

The EMT signature is downloaded at run time from MSigDB through
`msigdbr`/`escape` (mouse Hallmark collection); the MSC signature is defined
inline in `R/04_signature_scores.R`.

## Spatial transcriptomics

The Xenium analyses (Fig. 5D-H, Sup. Fig. 7-8) were performed in Python
(Scanpy, Squidpy, BANKSY, Harmony) and are **not** part of this repository.
