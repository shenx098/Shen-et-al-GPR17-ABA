# GO enrichment and alluvial visualization of selected enriched terms.
classify_term <- function(term) {
  term <- tolower(term)
  if (grepl('androgen|testosterone|steroid|hormone', term)) return('Hormone binding and metabolism')
  if (grepl('cyclic amp|camp|protein kinase a|adenylate cyclase|adenylyl cyclase', term)) return('cAMP/PKA signaling')
  if (grepl('g.protein.coupled|gpcr|heterotrimeric g.protein', term)) return('GPCR signaling')
  if (grepl('inflamm|immune|cytokine|interleukin|chemokine', term)) return('Inflammatory responses')
  'Other enriched processes'
}

analyze_spatial_enrichment <- function(comparison, cfg, out) {
  stats <- comparison$stats
  groups <- split(stats, interaction(stats$region, stats$cell_type, drop = TRUE))
  all_go <- lapply(groups, function(d) {
    universe <- unique(d$gene)
    selected <- unique(d$gene[d$selected])
    if (length(selected) < 10L) return(NULL)
    # SYMBOL identifiers are retained in the output for gene-level traceability.
    e <- suppressMessages(clusterProfiler::enrichGO(gene = selected, universe = universe,
      OrgDb = org.Mm.eg.db::org.Mm.eg.db, keyType = 'SYMBOL', ont = 'ALL', pool = TRUE,
      pAdjustMethod = 'BH', pvalueCutoff = 1, qvalueCutoff = 1, readable = FALSE))
    if (is.null(e)) return(NULL)
    z <- as.data.frame(e)
    if (!nrow(z)) return(NULL)
    z$region <- d$region[1]
    z$cell_type <- d$cell_type[1]
    z
  })
  go <- dplyr::bind_rows(all_go)
  if (!nrow(go)) {
    write_table(data.frame(status = 'No eligible GO enrichment results'), file.path(out, 'Fig1L_enrichment_status.csv'))
    return(invisible(NULL))
  }
  write_table(go, file.path(out, 'Fig1L_all_GO_results.csv'))
  significant <- go[!is.na(go$p.adjust) & go$p.adjust < cfg$fdr_threshold, , drop = FALSE]
  if (!nrow(significant)) {
    write_table(data.frame(status = 'No GO terms pass the adjusted P-value threshold'), file.path(out, 'Fig1L_enrichment_status.csv'))
    return(invisible(NULL))
  }
  write_table(significant, file.path(out, 'Fig1L_significant_GO_terms.csv'))
  significant$category <- vapply(significant$Description, classify_term, character(1))
  term_map <- optional_table(cfg$go_term_map, c('go_id', 'category'))
  write_table(significant, file.path(out, 'Fig1L_classified_GO_terms.csv'))
  if (!is.null(term_map)) {
    if (anyDuplicated(term_map$go_id) || anyNA(term_map)) stop('Invalid GO term map')
    significant$category <- term_map$category[match(significant$ID, term_map$go_id)]
    significant <- significant[!is.na(significant$category), , drop = FALSE]
    top <- significant
  } else {
    top <- significant |>
      dplyr::arrange(p.adjust, ID) |>
      dplyr::group_by(region, cell_type) |>
      dplyr::slice_head(n = cfg$go_top_per_combination) |>
      dplyr::ungroup()
  }
  if (!nrow(top)) {
    write_table(data.frame(status = 'No significant GO terms matched the display mapping'), file.path(out, 'Fig1L_enrichment_status.csv'))
    return(invisible(NULL))
  }
  edges <- top |>
    dplyr::mutate(overlap = lengths(strsplit(geneID, '/', fixed = TRUE))) |>
    dplyr::group_by(cell_type, ID, Description, category) |>
    dplyr::summarise(value = sum(overlap), .groups = 'drop')
  if (is.null(term_map)) {
    totals <- edges |>
      dplyr::group_by(ID) |>
      dplyr::summarise(total = sum(value), .groups = 'drop') |>
      dplyr::arrange(dplyr::desc(total), ID) |>
      dplyr::slice_head(n = cfg$go_top_terms)
    edges <- edges[edges$ID %in% totals$ID, , drop = FALSE]
  }
  edges$pathway <- vapply(edges$Description, function(s) paste(strwrap(s, width = 36), collapse = '\n'), character(1))
  top <- top[top$ID %in% edges$ID, , drop = FALSE]
  write_table(top, file.path(out, 'Fig1L_selected_region_terms.csv'))
  write_table(edges, file.path(out, 'Fig1L_alluvial_source.csv'))
  p <- ggplot2::ggplot(edges, ggplot2::aes(axis1 = cell_type, axis2 = pathway, y = value)) +
    ggalluvial::geom_alluvium(ggplot2::aes(fill = category), width = 1/20, alpha = 0.85) +
    ggalluvial::geom_stratum(width = 1/14, fill = 'grey97', colour = 'grey65') +
    ggalluvial::stat_stratum(geom = 'text', mapping = ggplot2::aes(label = ggplot2::after_stat(stratum)), size = 2.5) +
    ggplot2::scale_x_discrete(limits = c('Predicted cell type', 'GO term'), expand = c(0.12, 0.12)) +
    ggplot2::labs(x = NULL, y = 'Sum of overlapping gene counts', fill = 'Functional category') +
    ggplot2::theme_void(base_size = 11) + ggplot2::theme(legend.position = 'bottom')
  save_plot(p, file.path(out, 'Fig1L_GO_alluvial'), width = 14, height = 12)
  invisible(edges)
}
