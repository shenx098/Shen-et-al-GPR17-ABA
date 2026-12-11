# Visium HD regional preprocessing and RCTD deconvolution.
spatial_packages <- c('Seurat', 'SeuratObject', 'Matrix', 'hdf5r', 'glmGamPoi',
                      'spacexr', 'ggplot2', 'dplyr', 'tidyr', 'clusterProfiler',
                      'org.Mm.eg.db', 'ggalluvial', 'pheatmap', 'scales', 'Rtsne', 'sctransform', 'uwot', 'svglite', 'irlba')

read_regions <- function(directory) {
  files <- sort(list.files(directory, pattern = '\\.csv$', full.names = TRUE, ignore.case = TRUE))
  if (!length(files)) stop('No regional barcode CSVs found in ', directory)
  allowed <- c('ARC', 'DM', 'LH', 'PVN', 'VMH')
  regions <- lapply(files, function(path) {
    label <- toupper(sub('^.*[-_ ]', '', tools::file_path_sans_ext(basename(path))))
    if (!label %in% allowed) stop('Unrecognized region in filename: ', path)
    d <- read_required(path)
    assert_columns(d, c('Barcode', 'X.Coordinate', 'Y.Coordinate'), path)
    data.frame(barcode = as.character(d$Barcode), x = as.numeric(d$X.Coordinate),
      y = as.numeric(d$Y.Coordinate), region = label)
  })
  m <- unique(do.call(rbind, regions))
  if (anyNA(m) || any(!is.finite(m$x) | !is.finite(m$y)) || any(!nzchar(m$barcode))) stop('Invalid spatial metadata')
  if (anyDuplicated(m$barcode)) stop('A barcode has conflicting coordinates or region assignments in ', directory)
  if (!setequal(m$region, allowed)) stop('Five anatomical regions are required: ', directory)
  m
}

load_spatial_sample <- function(record, cfg, out) {
  if (!file.exists(record$h5)) stop('HDF5 input not found: ', record$h5)
  m <- read_regions(record$region_dir)
  x <- Seurat::Read10X_h5(record$h5)
  if (is.list(x)) x <- x[['Gene Expression']]
  if (is.null(x)) stop('Gene Expression matrix not found')
  check_counts(x)
  m$matched <- m$barcode %in% colnames(x)
  write_table(m, file.path(out, paste0(record$sample_id, '_region_barcode_match.csv')))
  m <- m[m$matched, , drop = FALSE]
  if (!nrow(m)) stop('No matching regional barcodes: ', record$sample_id)
  if (length(unique(m$region)) != 5L) stop('At least one region has no matching barcodes')
  x <- x[, m$barcode, drop = FALSE]
  id <- paste(record$sample_id, m$barcode, sep = '__')
  colnames(x) <- id
  rownames(m) <- id
  m$sample_id <- record$sample_id
  m$group <- record$group
  m$animal_id <- if ('animal_id' %in% names(record)) as.character(record$animal_id) else NA_character_
  m$spot_id <- id
  m$nCount_Spatial <- Matrix::colSums(x)
  m$nFeature_Spatial <- Matrix::colSums(x > 0)
  mt <- grepl('^mt-', rownames(x))
  if (!any(mt)) stop('No mitochondrial gene symbols matched ^mt-')
  m$percent.mt <- ifelse(m$nCount_Spatial > 0, 100 * Matrix::colSums(x[mt, , drop = FALSE]) / m$nCount_Spatial, NA_real_)
  m$retained <- with(m, nCount_Spatial > 0 & nFeature_Spatial > cfg$min_features &
                        nFeature_Spatial < cfg$max_features & percent.mt < cfg$max_mt)
  m$retained[is.na(m$retained)] <- FALSE
  write_table(m, file.path(out, paste0(record$sample_id, '_QC.csv')))
  m <- m[m$retained, , drop = FALSE]
  if (!nrow(m)) stop('No bins retained after QC: ', record$sample_id)
  obj <- Seurat::CreateSeuratObject(x[, rownames(m), drop = FALSE], assay = 'Spatial',
                                    project = record$sample_id, meta.data = m)
  set.seed(cfg$spatial_seed)
  obj <- Seurat::SCTransform(obj, assay = 'Spatial', method = 'glmGamPoi',
                              seed.use = cfg$spatial_seed, verbose = FALSE)
  obj
}

build_reference <- function(cfg, out) {
  atlas <- readRDS(cfg$reference)
  atlas <- join_assay(atlas, 'RNA')
  m <- atlas[[]]
  assert_columns(m, 'Author_Class_Curated', 'HypoMap metadata')
  labels <- as.character(m$Author_Class_Curated)
  keep <- !is.na(labels) & nzchar(labels)
  cells_by_type <- split(rownames(m)[keep], labels[keep])
  set.seed(cfg$spatial_seed)
  selected <- lapply(names(cells_by_type), function(label) {
    cells <- cells_by_type[[label]]
    is_neuron <- grepl(cfg$neuronal_pattern, label, ignore.case = TRUE)
    target <- if (is_neuron) cfg$reference_neuron_n else cfg$reference_other_n
    data.frame(cell_id = sample(cells, min(length(cells), target)),
      original_class = label, neuronal = is_neuron, available = length(cells), target = target)
  })
  selected <- do.call(rbind, selected)
  if (!any(selected$neuronal)) stop('No neuronal reference classes identified')
  x <- matrix_layer(atlas, 'RNA', 'counts')[, selected$cell_id, drop = FALSE]
  check_counts(x)
  selected <- selected[Matrix::colSums(x) > 0, , drop = FALSE]
  # RCTD requires sufficient reference cells per class; report exclusions.
  n <- table(selected$original_class)
  selected$retained <- as.integer(n[selected$original_class]) >= 25L
  selected$rctd_class <- gsub('[^A-Za-z0-9_]', '_', selected$original_class)
  if (anyDuplicated(unique(selected[, c('original_class', 'rctd_class')])$rctd_class)) stop('Reference class names collide after sanitization')
  write_table(selected, file.path(out, 'reference_cell_selection.csv'))
  selected <- selected[selected$retained, , drop = FALSE]
  if (length(unique(selected$rctd_class)) < 2L) stop('Insufficient reference classes')
  x <- x[, selected$cell_id, drop = FALSE]
  f <- factor(selected$rctd_class)
  names(f) <- selected$cell_id
  ref <- spacexr::Reference(counts = x, cell_types = f, nUMI = Matrix::colSums(x))
  list(reference = ref, map = unique(selected[, c('original_class', 'rctd_class')]))
}

run_spatial <- function(cfg, out) {
  require_packages(spatial_packages)
  if (!all(c('Reference', 'SpatialRNA', 'create.RCTD', 'run.RCTD') %in% getNamespaceExports('spacexr'))) {
    stop('The original dmcable/spacexr API is required; see README.md')
  }
  out <- new_output(out)
  if (!file.exists(cfg$reference)) stop('HypoMap RDS not found: ', cfg$reference)
  manifest <- read_required(cfg$spatial_manifest)
  required <- c('sample_id', 'group', 'h5', 'region_dir')
  assert_columns(manifest, required, 'Spatial manifest')
  if (anyNA(manifest[, required]) || anyDuplicated(manifest$sample_id) ||
      any(!grepl('^[A-Za-z0-9_-]+$', manifest$sample_id)) || !setequal(manifest$group, c('Ctrl', 'ABA'))) stop('Invalid sample identifiers or groups')
  write_table(manifest, file.path(out, 'spatial_manifest.csv'))
  inputs <- c(cfg$reference, cfg$spatial_manifest, manifest$h5, unlist(lapply(manifest$region_dir, list.files, pattern = '\\.csv$', full.names = TRUE, ignore.case = TRUE)))
  if (file.exists(cfg$go_term_map)) inputs <- c(inputs, cfg$go_term_map)
  record_inputs(inputs, out)
  save_versions(spatial_packages, out)
  objs <- lapply(seq_len(nrow(manifest)), function(i) load_spatial_sample(manifest[i, ], cfg, out))
  names(objs) <- manifest$sample_id
  counts <- lapply(objs, matrix_layer, assay = 'Spatial', layer = 'counts')
  common_genes <- Reduce(intersect, lapply(counts, rownames))
  if (!length(common_genes)) stop('No shared genes across spatial samples')
  raw <- do.call(cbind, lapply(counts, function(x) x[common_genes, , drop = FALSE]))
  meta <- do.call(rbind, unname(lapply(objs, function(o) o[[]])))
  meta <- meta[colnames(raw), , drop = FALSE]
  stopifnot(identical(rownames(meta), colnames(raw)))
  ref <- build_reference(cfg, out)
  coords <- meta[, c('x', 'y'), drop = FALSE]
  sp <- spacexr::SpatialRNA(coords = coords, counts = raw, nUMI = setNames(meta$nCount_Spatial, rownames(meta)))
  set.seed(cfg$spatial_seed)
  fit <- spacexr::create.RCTD(sp, ref$reference, max_cores = 1)
  fit <- spacexr::run.RCTD(fit, doublet_mode = 'doublet')
  saveRDS(fit, file.path(out, 'RCTD_unmodified.rds'))
  calls <- as.data.frame(fit@results$results_df)
  w <- as.data.frame(as.matrix(fit@results$weights_doublet))
  assert_columns(calls, c('spot_class', 'first_type', 'second_type'), 'RCTD results')
  assert_columns(w, c('first_type', 'second_type'), 'RCTD doublet weights')
  if (!all(rownames(calls) %in% rownames(w))) stop('Unexpected doublet weights structure')
  w <- w[rownames(calls), c('first_type', 'second_type'), drop = FALSE]
  if (!is.null(fit@results$weights)) {
    ww <- as.data.frame(as.matrix(fit@results$weights))
    write_table(data.frame(spot_id = rownames(ww), ww, check.names = FALSE), file.path(out, 'RCTD_unconstrained_weights.csv'))
  }
  write_table(data.frame(spot_id = rownames(calls), calls), file.path(out, 'RCTD_calls.csv'))
  write_table(data.frame(spot_id = rownames(w), w), file.path(out, 'RCTD_doublet_weights.csv'))
  dominant <- dominant_rctd_type(calls, w)
  dominant <- setNames(ref$map$original_class[match(dominant, ref$map$rctd_class)], rownames(calls))
  meta$cell_type <- unname(dominant[rownames(meta)])
  meta$spot_class <- as.character(calls$spot_class[match(rownames(meta), rownames(calls))])
  write_table(meta, file.path(out, 'spatial_bin_metadata.csv'))
  qc_summary <- as.data.frame(table(meta$sample_id, meta$region, is.na(meta$cell_type)))
  names(qc_summary) <- c('sample_id', 'region', 'unassigned', 'n_bins')
  write_table(qc_summary, file.path(out, 'RCTD_assignment_summary.csv'))
  # A common PCA basis is estimated from the shared residual features of separately fitted SCT models.
  residuals <- lapply(objs, matrix_layer, assay = 'SCT', layer = 'scale.data')
  genes <- Reduce(intersect, lapply(residuals, rownames))
  if (length(genes) < 3L) stop('Insufficient common SCT residual features')
  z <- do.call(cbind, lapply(residuals, function(x) x[genes, , drop = FALSE]))
  z <- z[, colnames(raw), drop = FALSE]
  npcs <- min(cfg$spatial_pcs, nrow(z) - 1L, ncol(z) - 1L)
  if (ncol(z) < 10L || npcs < 2L) stop('Too few spatial bins or features for embedding')
  set.seed(cfg$spatial_seed)
  pc <- irlba::prcomp_irlba(t(z), n = npcs, center = TRUE, scale. = FALSE)
  rownames(pc$x) <- colnames(raw)
  colnames(pc$x) <- paste0('PC_', seq_len(npcs))
  merged <- Seurat::CreateSeuratObject(raw, assay = 'Spatial', meta.data = meta)
  merged[['pca']] <- SeuratObject::CreateDimReducObject(embeddings = pc$x, key = 'PC_', assay = 'Spatial', stdev = pc$sdev)
  perp <- min(cfg$tsne_perplexity, floor((ncol(merged) - 2) / 3))
  merged <- Seurat::RunTSNE(merged, dims = seq_len(npcs), perplexity = perp,
                             seed.use = cfg$spatial_seed, check_duplicates = FALSE, verbose = FALSE)
  merged <- Seurat::RunUMAP(merged, dims = seq_len(npcs), n.neighbors = min(15L, ncol(merged) - 1L),
    min.dist = 0.1, spread = 1.5, metric = 'cosine', repulsion.strength = 1.2,
    seed.use = cfg$spatial_seed, verbose = FALSE)
  saveRDS(merged, file.path(out, 'spatial_annotated.rds'))
  write_table(data.frame(gene = genes), file.path(out, 'spatial_pca_features.csv'))
  write_table(data.frame(npcs = npcs, tsne_perplexity = perp, seed = cfg$spatial_seed), file.path(out, 'spatial_embedding_parameters.csv'))
  for (red in c('tsne', 'umap')) {
    e <- SeuratObject::Embeddings(merged, reduction = red)
    df <- data.frame(spot_id = rownames(e), dim1 = e[, 1], dim2 = e[, 2],
                     cell_type = meta[rownames(e), 'cell_type'], group = meta[rownames(e), 'group'])
    prefix <- if (red == cfg$spatial_embedding) 'Fig1I_' else 'Sensitivity_Embedding_'
    write_table(df, file.path(out, paste0(prefix, red, '_source.csv')))
    d <- df[!is.na(df$cell_type), , drop = FALSE]
    p <- ggplot2::ggplot(d, ggplot2::aes(dim1, dim2, colour = cell_type)) +
      ggplot2::geom_point(size = 0.25, alpha = 0.8) + ggplot2::coord_fixed() +
      ggplot2::labs(x = paste(red, '1'), y = paste(red, '2'), colour = 'Predicted cell type') + publication_theme()
    save_plot(p, file.path(out, paste0(prefix, red)))
  }
  comparison <- analyze_spatial_expression(raw, meta, cfg, out)
  analyze_spatial_enrichment(comparison, cfg, out)
  save_versions(spatial_packages, out)
}
