# Regional comparisons use depth-normalized expression from the retained bins.
# Bin-level tests are exploratory and do not establish animal-level effects.
analyze_spatial_expression <- function(raw, meta, cfg, out) {
  stopifnot(identical(colnames(raw), rownames(meta)))
  eligible <- !is.na(meta$cell_type)
  if (!any(eligible)) stop('No accepted RCTD assignments')
  x <- normalize_linear(raw, cfg$scale_factor)
  m <- meta[eligible, , drop = FALSE]
  combinations <- unique(m[, c('region', 'cell_type')])
  combinations <- combinations[order(combinations$region, combinations$cell_type), , drop = FALSE]
  all_stats <- vector('list', nrow(combinations))
  all_summary <- vector('list', nrow(combinations))
  for (i in seq_len(nrow(combinations))) {
    region <- combinations$region[i]
    ct <- combinations$cell_type[i]
    a <- rownames(m)[m$region == region & m$cell_type == ct & m$group == 'Ctrl']
    b <- rownames(m)[m$region == region & m$cell_type == ct & m$group == 'ABA']
    n_ctrl <- length(a)
    n_aba <- length(b)
    row <- data.frame(region = region, cell_type = ct, n_ctrl_bins = n_ctrl, n_aba_bins = n_aba,
                      euclidean = NA_real_, euclidean_raw_counts = NA_real_, n_DEG = NA_integer_,
                      n_large_raw_fold_changes = NA_integer_)
    if (min(n_ctrl, n_aba) < cfg$min_spots) {
      all_summary[[i]] <- row
      next
    }
    xa <- x[, a, drop = FALSE]
    xb <- x[, b, drop = FALSE]
    ma <- Matrix::rowMeans(xa)
    mb <- Matrix::rowMeans(xb)
    ra <- Matrix::rowMeans(raw[, a, drop = FALSE])
    rb <- Matrix::rowMeans(raw[, b, drop = FALSE])
    row$euclidean <- sqrt(sum((mb - ma)^2))
    row$euclidean_raw_counts <- sqrt(sum((rb - ra)^2))
    raw_fc <- log2((rb + cfg$fold_pseudocount) / (ra + cfg$fold_pseudocount))
    row$n_large_raw_fold_changes <- sum(abs(raw_fc) > cfg$logfc_threshold)
    observed <- (ma + mb) > 0
    genes <- rownames(x)[observed]
    p <- vapply(genes, function(gene) {
      v1 <- as.numeric(xa[gene, ])
      v2 <- as.numeric(xb[gene, ])
      if (length(unique(c(v1, v2))) == 1L) return(1)
      suppressWarnings(stats::wilcox.test(v2, v1, exact = FALSE)$p.value)
    }, numeric(1))
    p[!is.finite(p)] <- 1
    d <- data.frame(region = region, cell_type = ct, gene = genes,
      n_ctrl_bins = n_ctrl, n_aba_bins = n_aba,
      mean_ctrl = unname(ma[genes]), mean_aba = unname(mb[genes]),
      log2FC = unname(log2((mb[genes] + cfg$fold_pseudocount) / (ma[genes] + cfg$fold_pseudocount))),
      p_value = unname(p), FDR = unname(stats::p.adjust(p, method = 'BH')),
      raw_count_log2FC = unname(raw_fc[genes]))
    d$selected <- abs(d$log2FC) > cfg$logfc_threshold & d$FDR < cfg$fdr_threshold
    all_stats[[i]] <- d
    row$n_DEG <- sum(d$selected)
    all_summary[[i]] <- row
  }
  summary <- do.call(rbind, all_summary)
  stats <- dplyr::bind_rows(all_stats)
  if (!nrow(stats)) stop('No region and cell-type comparison has sufficient bins in both groups')
  write_table(summary, file.path(out, 'Fig1JK_comparison_summary.csv'))
  write_table(stats, file.path(out, 'Fig1K_exploratory_gene_tests.csv'))
  valid <- summary[is.finite(summary$euclidean), , drop = FALSE]
  p <- ggplot2::ggplot(valid, ggplot2::aes(region, cell_type, size = euclidean, colour = euclidean)) +
    ggplot2::geom_point() + ggplot2::scale_colour_gradient(low = 'skyblue', high = 'darkred') +
    ggplot2::scale_size_continuous(range = c(1, 10)) +
    ggplot2::labs(x = 'Region', y = 'Predicted cell type', size = 'Euclidean distance', colour = 'Euclidean distance') +
    publication_theme()
  save_plot(p, file.path(out, 'Fig1J_euclidean_distance'))
  heat <- tidyr::pivot_wider(summary[, c('cell_type', 'region', 'n_DEG')],
                             names_from = 'region', values_from = 'n_DEG')
  mat <- as.matrix(heat[, setdiff(colnames(heat), 'cell_type'), drop = FALSE])
  rownames(mat) <- heat$cell_type
  utils::write.csv(mat, file.path(out, 'Fig1K_heatmap_matrix.csv'), na = '')
  grDevices::pdf(file.path(out, 'Fig1K_exploratory_DEG_heatmap.pdf'), width = 8, height = 7)
  pheatmap::pheatmap(mat, cluster_rows = FALSE, cluster_cols = FALSE, na_col = 'grey85',
    color = grDevices::colorRampPalette(c('skyblue', 'firebrick'))(100),
    breaks = seq(0, max(1, max(mat, na.rm = TRUE)), length.out = 101),
    main = 'Number of exploratory differentially expressed genes')
  grDevices::dev.off()
  list(summary = summary, stats = stats)
}
