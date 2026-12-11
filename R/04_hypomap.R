# Public HypoMap atlas: major populations and oligodendrocyte-lineage analysis.
singlecell_packages <- c('Seurat', 'SeuratObject', 'Matrix', 'ggplot2', 'scales', 'uwot', 'svglite')

major_population_labels <- c('C7-1: GLU' = 'GLU', 'C7-2: GABA' = 'GABA',
  'C7-3: Astro-Ependymal' = 'Astro-Ependymal', 'C7-4: Oligo+Precursor' = 'Oligo',
  'C7-5: Immune' = 'Immune', 'C7-6: ParsTuber' = 'Pars tuberalis', 'C7-7: Vascular' = 'Vascular')
major_palette <- setNames(c('#4F86B5', '#D8A24A', '#54A3A0', '#916BB3', '#D96F68', '#A19AA9', '#77A56D'),
                          unname(major_population_labels))

marker_panel <- list(
  Lineage = c('Sox10', 'Olig1', 'Olig2'),
  OPC = c('Pdgfra', 'Cspg4', 'Vcan', 'Ptprz1', 'Sox6'),
  Differentiating = c('Gpr17', 'Bcas1', 'Enpp6', 'Tcf7l2', 'Itpr2'),
  NFOL = c('Myrf', 'Klk6'),
  MFOL = c('Mbp', 'Plp1', 'Cnp', 'Mag', 'Ugt8a', 'Fa2h'),
  MOL = c('Mog', 'Mobp', 'Opalin', 'Mal', 'Cldn11', 'Aspa')
)

population_plot <- function(d, palette) {
  ggplot2::ggplot(d, ggplot2::aes(UMAP_1, UMAP_2, colour = population)) +
    ggplot2::geom_point(size = 0.15, alpha = 0.85) +
    ggplot2::scale_colour_manual(values = palette, name = NULL,
      guide = ggplot2::guide_legend(override.aes = list(size = 2.5, alpha = 1))) +
    ggplot2::coord_fixed() + ggplot2::labs(x = 'UMAP 1', y = 'UMAP 2') + publication_theme() +
    ggplot2::theme(axis.text = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank())
}

# Marker-based candidate annotation is independent of Gpr17 expression.
annotate_oligo <- function(obj, cfg, out) {
  cluster <- as.character(SeuratObject::Idents(obj))
  names(cluster) <- colnames(obj)
  x <- matrix_layer(obj, 'RNA', 'data')
  markers <- unique(unlist(marker_panel, use.names = FALSE))
  genes <- intersect(markers, rownames(x))
  write_table(data.frame(gene = markers, present = markers %in% genes), file.path(out, 'oligo_marker_availability.csv'))
  clusters <- sort(unique(cluster))
  mean_expr <- sapply(clusters, function(cl) Matrix::rowMeans(x[genes, names(cluster)[cluster == cl], drop = FALSE]))
  mean_expr <- matrix(mean_expr, nrow = length(genes), dimnames = list(genes, clusters))
  z <- t(scale(t(mean_expr)))
  z[!is.finite(z)] <- 0
  signatures <- list(OPC = marker_panel$OPC,
    NFOL = c('Bcas1', 'Enpp6', 'Tcf7l2', 'Itpr2', 'Myrf'),
    MFOL = marker_panel$MFOL, MOL = marker_panel$MOL)
  scores <- sapply(signatures, function(g) {
    keep <- intersect(g, rownames(z))
    if (length(keep) < 2L) stop('Insufficient stage markers for annotation')
    colMeans(z[keep, , drop = FALSE])
  })
  scores <- matrix(scores, nrow = length(clusters), dimnames = list(clusters, names(signatures)))
  proposed <- colnames(scores)[max.col(scores, ties.method = 'first')]
  score_table <- data.frame(cluster = clusters, proposed_label = proposed, scores, check.names = FALSE)
  write_table(score_table, file.path(out, 'oligo_cluster_marker_scores.csv'))
  mapping <- optional_table(cfg$oligo_cluster_map, c('cluster', 'subpopulation'))
  if (!is.null(mapping)) {
    mapping$cluster <- as.character(mapping$cluster)
    if (anyDuplicated(mapping$cluster) || !setequal(mapping$cluster, clusters) ||
        !all(mapping$subpopulation %in% names(signatures))) stop('Invalid oligodendrocyte cluster map')
    assigned <- setNames(mapping$subpopulation, mapping$cluster)
    method <- 'Supplied cluster annotation map'
  } else {
    assigned <- setNames(proposed, clusters)
    method <- 'Marker-score annotation (independent of Gpr17)'
  }
  out_map <- data.frame(cluster = clusters, subpopulation = unname(assigned[clusters]), method = method)
  write_table(out_map, file.path(out, 'oligo_cluster_annotation.csv'))
  writeLines(c(method, paste('Observed subpopulations:', paste(sort(unique(assigned)), collapse = ', '))),
             file.path(out, 'oligo_annotation_status.txt'))
  if (!setequal(unique(assigned), names(signatures))) {
    stop('The four reported lineage stages were not recovered. Inspect the exported marker scores and supply the original cluster annotation map; no labels have been forced.')
  }
  obj$subpopulation <- factor(unname(assigned[cluster]), levels = c('MOL', 'OPC', 'MFOL', 'NFOL'))
  obj
}

run_hypomap <- function(cfg, out) {
  require_packages(singlecell_packages)
  out <- new_output(out)
  if (!file.exists(cfg$reference)) stop('HypoMap RDS not found: ', cfg$reference)
  inputs <- cfg$reference
  if (file.exists(cfg$oligo_cluster_map)) inputs <- c(inputs, cfg$oligo_cluster_map)
  record_inputs(inputs, out)
  save_versions(singlecell_packages, out)
  set.seed(cfg$oligo_seed)
  atlas <- readRDS(cfg$reference)
  atlas <- join_assay(atlas, 'RNA')
  SeuratObject::DefaultAssay(atlas) <- 'RNA'
  m <- atlas[[]]
  assert_columns(m, 'C7_named', 'HypoMap metadata')
  if (!'umap_scvi' %in% SeuratObject::Reductions(atlas)) stop('Original HypoMap umap_scvi reduction not found')
  original <- as.character(m$C7_named)
  if (!all(names(major_population_labels) %in% original)) stop('Expected C7 population labels are absent')
  labels <- setNames(unname(major_population_labels[original]), rownames(m))
  atlas$major_population <- factor(unname(labels[colnames(atlas)]), levels = unname(major_population_labels))
  # Preserve the source atlas RNA data layer when present.
  expression <- tryCatch(matrix_layer(atlas, 'RNA', 'data'), error = function(e) NULL)
  if (is.null(expression) || !nrow(expression) || !ncol(expression)) {
    atlas <- Seurat::NormalizeData(atlas, assay = 'RNA', normalization.method = 'LogNormalize',
                                  scale.factor = cfg$scale_factor, verbose = FALSE)
    expression <- matrix_layer(atlas, 'RNA', 'data')
  }
  embedding <- SeuratObject::Embeddings(atlas, reduction = 'umap_scvi')
  embedding <- embedding[!is.na(labels[rownames(embedding)]), 1:2, drop = FALSE]
  major_genes <- c('Cspg4', 'Gpr17', 'Grin2b', 'Ntsr2', 'Sox10', 'Tmem119', 'Tshb', 'Sox14', 'Pecam1')
  d <- feature_table(embedding, expression, major_genes, labels)
  d$population <- factor(d$population, levels = unname(major_population_labels))
  write_table(d, file.path(out, 'Fig2D_G_major_population_source.csv'))
  d <- d[sample.int(nrow(d)), , drop = FALSE]
  save_plot(population_plot(d, major_palette), file.path(out, 'Fig2D_HypoMap_C7'))
  positive <- c(d$Cspg4[d$Cspg4 > 0], d$Gpr17[d$Gpr17 > 0])
  upper <- if (length(positive)) as.numeric(stats::quantile(positive, 0.99)) else 1
  save_plot(feature_plot(d, 'Cspg4', upper), file.path(out, 'Fig2E_Cspg4'))
  save_plot(feature_plot(d, 'Gpr17', upper), file.path(out, 'Fig2F_Gpr17'))
  genes <- c('Sox10', 'Grin2b', 'Ntsr2', 'Gpr17', 'Tmem119', 'Tshb', 'Sox14', 'Pecam1')
  atlas_plot <- subset(atlas, cells = rownames(embedding))
  pv <- Seurat::VlnPlot(atlas_plot, features = genes, assay = 'RNA', layer = 'data',
    group.by = 'major_population', stack = TRUE, flip = TRUE, pt.size = 0, fill.by = 'feature', add.noise = FALSE) +
    ggplot2::theme_classic(base_size = 11)
  save_plot(pv, file.path(out, 'Fig2G_major_population_violin'), width = 10, height = 10)
  cells <- rownames(m)[!is.na(original) & grepl('^C7-4:', original)]
  if (!length(cells)) stop('No C7-4 oligodendrocyte-lineage cells found')
  oligo <- subset(atlas, cells = cells)
  rm(atlas, atlas_plot, expression, d, m, embedding, pv)
  gc()
  SeuratObject::DefaultAssay(oligo) <- 'RNA'
  oligo <- Seurat::NormalizeData(oligo, normalization.method = 'LogNormalize', scale.factor = cfg$scale_factor, verbose = FALSE)
  oligo <- Seurat::FindVariableFeatures(oligo, selection.method = 'vst', nfeatures = 3000, verbose = FALSE)
  oligo <- Seurat::ScaleData(oligo, features = SeuratObject::VariableFeatures(oligo), verbose = FALSE)
  oligo <- Seurat::RunPCA(oligo, features = SeuratObject::VariableFeatures(oligo), npcs = 50,
    reduction.name = 'pca_oligo', reduction.key = 'OligoPC_', seed.use = cfg$oligo_seed, verbose = FALSE)
  oligo <- Seurat::FindNeighbors(oligo, reduction = 'pca_oligo', dims = seq_len(cfg$oligo_pcs),
    k.param = cfg$oligo_k, prune.SNN = 1/15, graph.name = c('oligo_nn', 'oligo_snn'), verbose = FALSE)
  oligo <- Seurat::FindClusters(oligo, graph.name = 'oligo_snn', resolution = cfg$oligo_resolution,
    algorithm = 1, random.seed = cfg$oligo_seed, verbose = FALSE)
  oligo$cluster_id <- as.character(SeuratObject::Idents(oligo))
  oligo <- Seurat::RunUMAP(oligo, reduction = 'pca_oligo', dims = seq_len(cfg$oligo_pcs),
    n.neighbors = cfg$oligo_umap_neighbors, min.dist = cfg$oligo_umap_min_dist, spread = 1,
    metric = 'cosine', reduction.name = 'umap_oligo', reduction.key = 'OligoUMAP_',
    seed.use = cfg$oligo_seed, verbose = FALSE)
  saveRDS(oligo, file.path(out, 'HypoMap_oligodendrocyte_clusters.rds'))
  oligo <- annotate_oligo(oligo, cfg, out)
  saveRDS(oligo, file.path(out, 'HypoMap_oligodendrocyte_lineage.rds'))
  e <- SeuratObject::Embeddings(oligo, 'umap_oligo')
  x <- matrix_layer(oligo, 'RNA', 'data')
  subtype <- setNames(as.character(oligo$subpopulation), colnames(oligo))
  genes <- unique(c('Cspg4', 'Mog', 'Gpr17', unlist(marker_panel, use.names = FALSE)))
  genes <- intersect(genes, rownames(x))
  stopifnot(all(c('Cspg4', 'Mog', 'Gpr17') %in% genes))
  od <- feature_table(e, x, genes, subtype)
  od$cluster <- oligo[[]][od$cell_id, 'cluster_id']
  write_table(od, file.path(out, 'Fig2H_K_S5A_oligodendrocyte_source.csv'))
  palette <- c(MOL = '#4E79A7', OPC = '#E15759', MFOL = '#59A14F', NFOL = '#F28E2B')
  save_plot(population_plot(od, palette), file.path(out, 'Fig2H_oligodendrocyte_subpopulations'))
  for (g in c('Cspg4', 'Mog', 'Gpr17')) {
    panel <- c(Cspg4 = 'I', Mog = 'J', Gpr17 = 'K')[[g]]
    save_plot(feature_plot(od, g), file.path(out, paste0('Fig2', panel, '_', g)))
  }
  marker_order <- c('Sox10', 'Olig1', 'Olig2', 'Pdgfra', 'Cspg4', 'Vcan', 'Ptprz1', 'Sox6',
    'Gpr17', 'Bcas1', 'Enpp6', 'Tcf7l2', 'Itpr2', 'Myrf', 'Klk6', 'Mbp', 'Plp1', 'Cnp',
    'Mag', 'Ugt8a', 'Fa2h', 'Mog', 'Mobp', 'Opalin', 'Mal', 'Cldn11', 'Aspa')
  if (!all(marker_order %in% rownames(x))) stop('Missing Figure S5A marker(s): ', paste(setdiff(marker_order, rownames(x)), collapse = ', '))
  dot <- Seurat::DotPlot(oligo, features = marker_order, group.by = 'subpopulation', assay = 'RNA', scale = TRUE)
  write_table(dot$data, file.path(out, 'FigS5A_dotplot_source.csv'))
  dd <- dot$data
  dd$features.plot <- factor(dd$features.plot, levels = rev(marker_order))
  dd$id <- factor(dd$id, levels = c('MOL', 'OPC', 'MFOL', 'NFOL'))
  p <- ggplot2::ggplot(dd, ggplot2::aes(id, features.plot, size = pct.exp, colour = avg.exp.scaled)) +
    ggplot2::geom_point() + ggplot2::scale_size_area(max_size = 8, limits = c(0, 100), name = 'Percent expressed') +
    ggplot2::scale_colour_gradient2(low = '#5C8DB8', mid = '#FFF1BC', high = '#E64B17',
      midpoint = 0, limits = c(-2.5, 2.5), oob = scales::squish, name = 'Scaled average expression') +
    ggplot2::labs(x = 'Clusters', y = NULL, title = 'Oligodendrocyte markers') +
    ggplot2::theme_bw(base_size = 12)
  save_plot(p, file.path(out, 'FigS5A_oligodendrocyte_markers'), width = 9, height = 10)
  save_versions(singlecell_packages, out)
}
