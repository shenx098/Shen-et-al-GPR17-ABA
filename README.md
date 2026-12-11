# Transcriptomic analysis of activity-based anorexia

Companion R workflows for Shen et al., *Testosterone–GPR17 signaling in arcuate OPCs mediates activity-based anorexia*. The repository covers Visium HD spatial transcriptomics and reanalysis of the public HypoMap single-cell atlas. The sorted-OPC bulk RNA-seq workflow (Figures 2B–2C) is separate and is not included.

## Data availability

- **Visium HD:** NGDC BioProject PRJCA079667 (accession reported in the manuscript). Use the 16-µm filtered feature-barcode matrices from the study and the corresponding anatomical region selections.
- **HypoMap:** [University of Cambridge Apollo repository](https://doi.org/10.17863/CAM.87955); the original murine hypothalamus Seurat object is required.
- **Anatomical selections:** the original regional barcode-coordinate tables are additional study data. They define the ARC, DM, LH, PVN and VMH regions and cannot be recovered from expression matrices alone. Obtain them together with the study matrices under the data availability arrangements described in the article.

No sequencing reads, expression matrices, experimental observations or computed study results are bundled with the code. The input layout is:

```text
data/
  hypoMap.rds
  ctrl16/
    filtered_feature_bc_matrix.h5
    5area barcode/
      Ctrl_ARC.csv
      Ctrl_DM.csv
      Ctrl_LH.csv
      Ctrl_PVN.csv
      Ctrl_VMH.csv
  aba16/
    filtered_feature_bc_matrix.h5
    5area barcode/
      ABA_ARC.csv
      ABA_DM.csv
      ABA_LH.csv
      ABA_PVN.csv
      ABA_VMH.csv
```

The paths in `config/spatial_samples.csv` identify the two recorded source datasets. `sample_id` identifies an input dataset or section, not necessarily a biological replicate. If sample-level metadata are available, an `animal_id` column may be included. Regional CSV files must contain `Barcode`, `X.Coordinate` and `Y.Coordinate`; the final filename component must identify the region. The analysis validates barcode uniqueness and alignment with the count matrix.

## Software environment

The manuscript records R 4.4.1, Seurat 5.3.0 and SeuratObject 5.1.0. These versions are the starting environment specification. Install the additional dependencies below using the original package releases where available. In particular, use the original [`dmcable/spacexr`](https://github.com/dmcable/spacexr) implementation exposing `Reference`, `SpatialRNA`, `create.RCTD` and `run.RCTD`, rather than the Bioconductor interface with different function signatures.

| Module | Dependencies |
| --- | --- |
| Both | Seurat, SeuratObject, Matrix, ggplot2, scales, uwot, svglite |
| Spatial | hdf5r, glmGamPoi, sctransform, spacexr, irlba, Rtsne, dplyr, tidyr, clusterProfiler, org.Mm.eg.db, ggalluvial, pheatmap |

The code does not install packages or modify the R library. The package versions and remote Git commit identifiers, where available in package metadata, are recorded during execution. See `software_resources.tsv` for software references.

## Execution

From the repository root:

```sh
Rscript validate.R
Rscript validate.R --dependencies
Rscript run.R spatial results_spatial
Rscript run.R singlecell results_hypomap
```

Alternatively, run both modules with `Rscript run.R all results_all`. Use a new output directory for every invocation. The validation script checks R parsing, count normalization, RCTD call interpretation and GO category classification on small, non-study inputs. It does not validate biological results. The main scripts record input and code checksums, analysis settings, package versions, session information, and run status. Raw input files are read-only.

## Analysis workflow

### Spatial transcriptomics

1. Match region barcodes to 16-µm expression bins and filter zero-count bins, bins with ≤1,000 or ≥2,500 detected genes, and bins with mitochondrial content ≥8%.
2. Fit SCTransform separately for each input dataset using `glmGamPoi`. No cross-condition integration or batch correction is applied. Estimate a common PCA basis from shared SCT residual features.
3. Sample the HypoMap reference by `Author_Class_Curated` using seed 42, with up to 100 neuronal and 200 non-neuronal cells per annotation class. Run RCTD in doublet mode with one core using raw counts and spatial coordinates.
4. Retain the unmodified model outputs. Assign the confident first cell type to singlets and uncertain doublets, and the higher-weight type to confident doublets; exclude rejected bins from cell-type comparisons. These are dominant predicted bin labels, not single-cell identities.
5. Generate t-SNE and UMAP embeddings, descriptive distances between depth-normalized expression profiles, exploratory bin-level Wilcoxon tests (BH correction within each region–cell-type comparison), and counts of genes meeting absolute log2 fold change >1 and FDR <0.05. The normalized means use a scale factor of 10,000 and fold changes use a pseudocount of 0.001. Raw-count summary measures are exported separately for comparison. Bin-level tests do not constitute independent animal-level inference.
6. Perform GO over-representation analysis of selected genes against the detected/tested gene universe. All GO ontologies are considered, with BH-adjusted P values. Export all available enrichment results and the exact displayed subset. The default alluvial display uses the five lowest adjusted-P terms per region–cell-type combination and up to 25 terms overall, ranked by summed gene-overlap count. Functional categories are assigned by explicit term-description rules. An archived GO mapping can instead be supplied as `data/annotations/go_term_map.csv` with columns `go_id` and `category`; only significant matching terms are displayed. No enrichment result is altered to meet a target pattern.

### HypoMap single-cell atlas

1. Use the stored `umap_scvi` coordinates and original `C7_named` broad-population labels. Preserve the RNA data layer if present, otherwise apply LogNormalize at a scale factor of 10,000.
2. Extract the C7-4 oligodendrocyte-lineage population; re-normalize and identify 3,000 variable genes. Compute 50 PCs, construct the SNN graph with five PCs and 30 neighbors, and apply Louvain clustering at resolution 0.005. Generate the UMAP using five PCs, 80 neighbors, minimum distance 0.35 and cosine metric (seed 1234).
3. Annotate the resulting clusters with independent lineage-stage marker scores, excluding `Gpr17` from the score. A recorded original mapping, if available, can be supplied as `data/annotations/oligo_cluster_map.csv` with columns `cluster` and `subpopulation` (OPC, NFOL, MFOL or MOL). The numeric clusters, marker scores and final assignments are exported. If the four reported stages cannot be recovered, execution stops rather than forcing an annotation.
4. Export major-population UMAP, gene feature and violin plots, lineage-subpopulation UMAP, and the 27-marker dot plot corresponding to Figure S5A.

## Figure correspondence

| Panel | Script | Primary data output |
| --- | --- | --- |
| 1H | `R/01_spatial.R` | `spatial_bin_metadata.csv` (the schematic is not generated by R) |
| 1I | `R/01_spatial.R` | `Fig1I_tsne_source.csv` (default); the alternative embedding is labeled as a sensitivity output |
| 1J | `R/02_spatial_expression.R` | `Fig1JK_comparison_summary.csv` |
| 1K | `R/02_spatial_expression.R` | `Fig1K_exploratory_gene_tests.csv`, `Fig1K_heatmap_matrix.csv` |
| 1L | `R/03_spatial_enrichment.R` | `Fig1L_all_GO_results.csv`, `Fig1L_alluvial_source.csv` |
| 2D–2G | `R/04_hypomap.R` | `Fig2D_G_major_population_source.csv` |
| 2H–2K | `R/04_hypomap.R` | `Fig2H_K_S5A_oligodendrocyte_source.csv` |
| S5A | `R/04_hypomap.R` | `FigS5A_dotplot_source.csv` |

An empty enrichment result is reported explicitly and does not generate a populated plot. The scope and provenance of the consolidated workflow, including distinctions from historical analysis branches, are documented in [ANALYSIS_PROVENANCE.md](ANALYSIS_PROVENANCE.md). Exact concordance with the study figures requires the archived input data, annotation decisions, software environment, and figure source tables.

## References

- Steuernagel et al. (2022). HypoMap—a unified single-cell gene expression atlas of the murine hypothalamus. *Nature Metabolism*. https://doi.org/10.1038/s42255-022-00657-y
- Hao et al. (2024). Dictionary learning for integrative, multimodal and scalable single-cell analysis. *Nature Biotechnology* 42, 293–304. https://doi.org/10.1038/s41587-023-01767-y
- Cable et al. (2022). Robust decomposition of cell type mixtures in spatial transcriptomics. *Nature Biotechnology* 40, 517–526. https://doi.org/10.1038/s41587-021-00830-w
- Additional software resources are listed in `software_resources.tsv`.
