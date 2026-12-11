# Analysis provenance

This repository is a consolidated implementation of the recorded spatial and public single-cell atlas analysis workflows for Shen et al. The code preserves available analysis parameters and explicitly identifies reconstructed steps for which the historical records do not uniquely specify the final procedure. It does not represent an independently validated archive of the exact scripts executed to generate the manuscript figures.

## Spatial transcriptomics

| Component | Recorded workflow and consolidated implementation |
| --- | --- |
| Anatomical selection and QC | Region-specific barcode-coordinate tables and filtered 16-µm matrices are required. Earlier recorded QC branches used minimum detected-feature thresholds of 200 or 1,000. The present workflow uses the manuscript specification: >1,000, <2,500 and mitochondrial content <8%. |
| Reference construction | Earlier branches used different sampling counts and RCTD full or doublet modes. The manuscript specifies up to 100 neuronal and 200 non-neuronal reference cells per curated class, seed 42 and doublet mode. This implementation uses these settings, excludes classes below the RCTD minimum reference size, and exports sampled identifiers. |
| RCTD outputs | A historical analysis branch capped neuronal and astrocyte weights at 28%, redistributed the remainder to other classes and overwrote the fitted weights. This branch is not used here. Unmodified model outputs and confident dominant-type assignments are retained. Whether that historical branch contributed to the manuscript figures is not established. |
| Embedding | The recorded workflow includes PCA followed by UMAP (50 PCs, 15 neighbors, minimum distance 0.1, spread 1.5, cosine metric). The Figure 1I legend instead specifies t-SNE. The consolidated workflow generates both embeddings and designates t-SNE as the default figure output, using up to 50 PCs and perplexity 30 (reduced if required by sample size). The t-SNE settings are reconstructed, rather than recovered historical parameters. |
| Expression comparisons | Some historical branches calculated Euclidean distance from mean raw counts and counted genes with absolute log2 fold change >1 without significance testing. The manuscript specifies exploratory Wilcoxon/BH tests. This implementation computes depth-normalized expression distances and fold changes, reports bin-level Wilcoxon/BH results, and separately retains the raw-count summary measures. |
| GO analysis | Recorded branches include BP enrichment and several alluvial display procedures, with an intermediate term-category object not fully defined. The present implementation uses an explicit tested-gene background, all GO ontologies, BH adjustment and a deterministic display rule. These are reconstructed specifications. An original GO term mapping can be supplied as input. |

## HypoMap

| Component | Recorded workflow and consolidated implementation |
| --- | --- |
| Broad atlas populations | The historical plot code uses `C7_named` or `C7` with `umap_scvi`. The broad-population manuscript description names `Author_Class_Curated` instead. This implementation uses `C7_named` and preserves composite labels such as Astro-Ependymal, Immune and Vascular rather than treating the entire composite classes as purified astrocytes, microglia or endothelial cells. |
| Lineage analysis | The recorded reclustering workflow ultimately uses five PCs, 30 neighbors, resolution 0.005, 3,000 variable features, LogNormalize (10,000) and seed 1234. UMAP uses 80 neighbors, minimum distance 0.35 and cosine metric. The present workflow uses these parameters. |
| Cluster-stage annotation | The original final numeric-cluster-to-stage mapping is not present in the available record. An independent marker-score rule, excluding Gpr17 from annotation, provides a reproducible assignment. Original curated assignments can be supplied as an input table. The script does not force the four reported stage labels when the data do not support them. |
| Marker visualization | The Figure S5A marker set comprises 27 genes and four displayed lineage stages. The script exports the complete dot-plot data and uses scaled mean expression and the fraction of expressing cells. |

## Reproducibility status

The archived count matrices, regional selection tables, original HypoMap RDS, final figure-generation objects and historical R session records are external inputs. No numerical comparison against the manuscript figures has been completed in preparing this consolidated code. Before treating it as the exact figure-generating release, compare the outputs with archived figure source data, in particular the RCTD assignments, spatial embedding, differential-expression counts, GO terms, and oligodendrocyte lineage mapping. Changes in the results require corresponding updates to the figures and scientific claims. The code does not regenerate or invent missing experimental observations.
