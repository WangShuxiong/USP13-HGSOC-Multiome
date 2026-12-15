# USP13-HGSOC-Multiome

Source code for single-cell multiome (scRNA-seq and scATAC-seq) analysis associated with the manuscript:

**USP13-Overexpressing Fallopian Tube-Origin Model Reveals Lineage Plastic Cancer Cell States Associated with Human HGSOC**

## Analysis workflow

| File | Description |
| --- | --- |
| `01_cellranger.sh` | Process 10x Genomics Multiome sequencing data using Cell Ranger ARC. |
| `01_OPTUASPool_Multiome_mm_library.csv` | Gene expression and chromatin accessibility library configuration. |
| `01_qc.R` | Quality control, cell filtering, normalization, and feature selection. |
| `02_seurat_analysis.R` | Dimensionality reduction, weighted nearest neighbor (WNN) integration, clustering, and gene activity analysis. |
| `03_pseudotime_analysis.R` | Slingshot trajectory inference and pseudotime-associated gene expression and transcription factor motif activity analysis. |

## Requirements

- Cell Ranger ARC v2.0.2 and mouse mm10 reference (`refdata-cellranger-arc-mm10-2020-A-2.0.0`).
- R packages: `Seurat`, `Signac`, `scop`, `GenomeInfoDb`, `EnsDb.Mmusculus.v79`, `ggplot2`, `ComplexHeatmap`, `magick`, and `scales`.

## Usage

Run the scripts in numerical order from the repository root. Update input paths and computational resource settings as needed.

The trajectory analysis requires an annotated Seurat object with cell-type labels, the intended UMAP reduction, a precomputed chromVAR assay, and the selected motif list (`motifs_use`). These intermediate preparation steps are not included in this repository.

The scripts are provided as research source code and may require adaptation before execution.

## Citation

If you use this code, please cite the associated manuscript. Full citation and DOI will be added upon publication.
