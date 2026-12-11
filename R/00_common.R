require_packages <- function(packages) {
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop('Missing packages: ', paste(missing, collapse = ', '))
}

write_table <- function(x, path) {
  utils::write.csv(x, path, row.names = FALSE, na = '')
}

read_required <- function(path) {
  if (!file.exists(path)) stop('Input not found: ', path)
  utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE, na.strings = c('', 'NA'))
}

assert_columns <- function(x, cols, label) {
  missing <- setdiff(cols, colnames(x))
  if (length(missing)) stop(label, ': missing columns ', paste(missing, collapse = ', '))
}

matrix_layer <- function(object, assay, layer) {
  a <- object[[assay]]
  if (inherits(a, 'Assay5')) {
    available <- SeuratObject::Layers(a, search = paste0('^', layer, '($|\\.)'))
    if (length(available) != 1L || available != layer) {
      stop('Expected one joined ', layer, ' layer in assay ', assay)
    }
    SeuratObject::LayerData(a, layer = layer)
  } else {
    SeuratObject::GetAssayData(object, assay = assay, layer = layer)
  }
}

join_assay <- function(object, assay) {
  if (inherits(object[[assay]], 'Assay5')) object <- SeuratObject::JoinLayers(object, assay = assay)
  object
}

check_counts <- function(x) {
  if (is.null(rownames(x)) || is.null(colnames(x)) || anyNA(rownames(x)) || anyNA(colnames(x)) ||
      any(!nzchar(rownames(x))) || any(!nzchar(colnames(x)))) stop('Complete matrix identifiers required')
  if (anyDuplicated(rownames(x)) || anyDuplicated(colnames(x))) stop('Duplicate matrix identifiers')
  vals <- if (inherits(x, 'sparseMatrix')) x@x else as.vector(x)
  if (any(!is.finite(vals) | vals < 0 | abs(vals - round(vals)) > 1e-8)) stop('Raw integer counts required')
  invisible(TRUE)
}

normalize_linear <- function(x, scale_factor) {
  totals <- Matrix::colSums(x)
  if (any(totals <= 0)) stop('Zero-count columns are not valid for normalization')
  y <- x %*% Matrix::Diagonal(x = scale_factor / totals)
  dimnames(y) <- dimnames(x)
  y
}

log_normalize <- function(x, scale_factor) {
  y <- methods::as(normalize_linear(x, scale_factor), 'dgCMatrix')
  y@x <- log1p(y@x)
  y
}

publication_theme <- function() {
  ggplot2::theme_classic(base_size = 12) +
    ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5),
                   legend.title = ggplot2::element_text(size = 10))
}

save_plot <- function(p, stem, width = 8, height = 6) {
  ggplot2::ggsave(paste0(stem, '.pdf'), p, width = width, height = height, limitsize = FALSE)
  ggplot2::ggsave(paste0(stem, '.png'), p, width = width, height = height, dpi = 300, limitsize = FALSE)
  if (requireNamespace('svglite', quietly = TRUE)) {
    ggplot2::ggsave(paste0(stem, '.svg'), p, device = svglite::svglite, width = width, height = height, limitsize = FALSE)
  }
}

save_versions <- function(packages, out) {
  versions <- data.frame(package = packages,
    version = vapply(packages, function(x) as.character(utils::packageVersion(x)), character(1)),
    stringsAsFactors = FALSE)
  versions$remote_sha <- vapply(packages, function(x) {
    d <- utils::packageDescription(x)
    if (is.null(d$RemoteSha)) '' else as.character(d$RemoteSha)
  }, character(1))
  versions$source <- vapply(packages, function(x) {
    d <- utils::packageDescription(x)
    if (is.null(d$RemoteRepo)) if (is.null(d$Repository)) '' else d$Repository else paste(d$RemoteUsername, d$RemoteRepo, sep = '/')
  }, character(1))
  write_table(versions, file.path(out, 'package_versions.csv'))
  writeLines(capture.output(utils::sessionInfo()), file.path(out, 'sessionInfo.txt'))
}

new_output <- function(path) {
  if (dir.exists(path) || file.exists(path)) stop('Output already exists; choose a new output directory: ', path)
  dir.create(path, recursive = TRUE)
  normalizePath(path, mustWork = TRUE)
}

feature_table <- function(embedding, expression, genes, metadata = NULL) {
  cells <- rownames(embedding)
  if (!all(genes %in% rownames(expression))) stop('Missing genes: ', paste(setdiff(genes, rownames(expression)), collapse = ', '))
  if (!all(cells %in% colnames(expression))) stop('Embedding and expression identifiers do not match')
  ans <- data.frame(cell_id = cells, UMAP_1 = embedding[, 1], UMAP_2 = embedding[, 2],
                    t(as.matrix(expression[genes, cells, drop = FALSE])), check.names = FALSE)
  if (!is.null(metadata)) ans$population <- metadata[cells]
  ans
}

feature_plot <- function(df, gene, max_value = NULL) {
  d <- data.frame(UMAP_1 = df$UMAP_1, UMAP_2 = df$UMAP_2, expression = df[[gene]])
  d <- d[order(d$expression), , drop = FALSE]
  pos <- d$expression[d$expression > 0]
  if (is.null(max_value)) max_value <- if (length(pos)) as.numeric(stats::quantile(pos, 0.99)) else 1
  ggplot2::ggplot(d, ggplot2::aes(UMAP_1, UMAP_2, colour = expression)) +
    ggplot2::geom_point(size = 0.15) +
    ggplot2::scale_colour_gradientn(colours = c('#E1E1E1', '#F6D8D1', '#E99688', '#C43D4C', '#7D1436'),
      limits = c(0, max_value), oob = scales::squish, name = 'Expression') +
    ggplot2::coord_fixed() + ggplot2::labs(title = gene, x = 'UMAP 1', y = 'UMAP 2') + publication_theme() +
    ggplot2::theme(axis.text = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank())
}

# Optional annotation inputs preserve the archived mapping when available.
optional_table <- function(path, columns) {
  if (!file.exists(path)) return(NULL)
  tab <- read_required(path)
  assert_columns(tab, columns, path)
  if (!nrow(tab) || anyNA(tab[, columns, drop = FALSE])) stop('Empty or incomplete annotation table: ', path)
  tab
}

record_inputs <- function(paths, out) {
  paths <- unique(paths)
  if (any(!file.exists(paths))) stop('Missing input: ', paste(paths[!file.exists(paths)], collapse = ', '))
  write_table(data.frame(file = paths, md5 = unname(tools::md5sum(paths))), file.path(out, 'input_checksums.csv'))
}

# Retain the confident first type for uncertain doublets; exclude rejected bins.
dominant_rctd_type <- function(calls, weights) {
  assert_columns(calls, c('spot_class', 'first_type', 'second_type'), 'RCTD calls')
  assert_columns(weights, c('first_type', 'second_type'), 'RCTD weights')
  if (!identical(rownames(calls), rownames(weights))) stop('RCTD bin order mismatch')
  classes <- as.character(calls$spot_class)
  if (any(!is.na(classes) & !classes %in% c('singlet', 'doublet_certain', 'doublet_uncertain', 'reject'))) stop('Unexpected RCTD spot class')
  result <- as.character(calls$first_type)
  take_second <- classes == 'doublet_certain' & is.finite(weights$first_type) &
    is.finite(weights$second_type) & weights$second_type > weights$first_type
  take_second[is.na(take_second)] <- FALSE
  result[take_second] <- as.character(calls$second_type[take_second])
  result[is.na(classes) | classes == 'reject'] <- NA_character_
  result
}
