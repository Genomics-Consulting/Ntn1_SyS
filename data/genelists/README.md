# External gene lists

Place the two files below in this directory before running the scripts
(they are not redistributed here for licensing reasons).

| File | Used by | Required columns | Source |
| --- | --- | --- | --- |
| `DEGs_Sun.2022.csv` | `R/02_tumor_identification.R` (SyS score, Sup. Fig. 5F) | `Symbol`, `log2FoldChange` | Sun et al. 2022, PMID 36118864, supplementary DEG table (SyS tumour vs adjacent normal tissue) |
| `Cell_marker_All.csv` | `R/01_preprocessing_annotation.R` (ScType annotation) | `species`, `tissue_class`, `cell_name`, `Symbol` | CellMarker 2.0, http://117.50.127.228/CellMarker/ |

The Hallmark EMT gene set is retrieved at run time from MSigDB (`escape`/`msigdbr`); the MSC
marker panel is defined inline in `R/04_signature_scores.R`.
