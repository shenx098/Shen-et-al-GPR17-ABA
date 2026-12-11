# Data-independent syntax and utility checks.
files <- c('run.R', 'validate.R', 'config/settings.R', list.files('R', pattern = '\\.R$', full.names = TRUE))
for (f in files) {
  parse(file = f)
  message('Parsed: ', f)
}
source('R/00_common.R')
source('R/01_spatial.R')
source('R/04_hypomap.R')
source('R/03_spatial_enrichment.R')
require_packages('Matrix')
x <- Matrix::Matrix(matrix(c(1, 3, 0, 4), nrow = 2,
  dimnames = list(c('gene1', 'gene2'), c('bin1', 'bin2'))), sparse = TRUE)
check_counts(x)
y <- normalize_linear(x, 10000)
stopifnot(all(abs(Matrix::colSums(y) - 10000) < 1e-8), identical(dimnames(x), dimnames(y)))
z <- log_normalize(x, 10000)
stopifnot(isTRUE(all.equal(as.matrix(z), log1p(as.matrix(y)), tolerance = 1e-10)))
calls <- data.frame(spot_class = c('singlet', 'doublet_certain', 'doublet_uncertain', 'reject'),
  first_type = rep('A', 4), second_type = rep('B', 4))
w <- data.frame(first_type = c(1, 0.3, 0.3, 0), second_type = c(0, 0.7, 0.7, 0))
stopifnot(identical(dominant_rctd_type(calls, w), c('A', 'B', 'A', NA_character_)))
stopifnot(classify_term('response to testosterone') == 'Hormone binding and metabolism')
stopifnot(classify_term('cAMP-mediated signaling') == 'cAMP/PKA signaling')
stopifnot(classify_term('G protein-coupled receptor signaling pathway') == 'GPCR signaling')
stopifnot(classify_term('inflammatory response') == 'Inflammatory responses')
if ('--dependencies' %in% commandArgs(trailingOnly = TRUE)) {
  require_packages(unique(c(spatial_packages, singlecell_packages)))
  stopifnot(all(c('Reference', 'SpatialRNA', 'create.RCTD', 'run.RCTD') %in% getNamespaceExports('spacexr')))
}
message('Utility checks passed.')
