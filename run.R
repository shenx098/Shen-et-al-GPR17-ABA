# Entry point. Run from the repository root.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L || !args[1] %in% c('spatial', 'singlecell', 'all')) {
  stop('Usage: Rscript run.R spatial|singlecell|all OUTPUT_DIRECTORY')
}
source('config/settings.R')
source('R/00_common.R')
options(stringsAsFactors = FALSE)
if (!settings$spatial_embedding %in% c('tsne', 'umap')) stop('Unknown spatial embedding')
root <- new_output(args[2])
file.copy('config/settings.R', file.path(root, 'settings.R'))
code_files <- c('run.R', 'validate.R', 'config/settings.R', list.files('R', pattern = '\\.R$', full.names = TRUE))
write_table(data.frame(file = code_files, md5 = unname(tools::md5sum(code_files))), file.path(root, 'code_checksums.csv'))
writeLines(c(paste('Module:', args[1]), paste('R:', R.version.string), 'Status: running'), file.path(root, 'run_status.txt'))
tryCatch({
  if (args[1] %in% c('spatial', 'all')) {
    source('R/01_spatial.R')
    source('R/02_spatial_expression.R')
    source('R/03_spatial_enrichment.R')
    run_spatial(settings, file.path(root, 'spatial'))
  }
  if (args[1] %in% c('singlecell', 'all')) {
    source('R/04_hypomap.R')
    run_hypomap(settings, file.path(root, 'singlecell'))
  }
  writeLines(c(paste('Module:', args[1]), 'Status: completed'), file.path(root, 'run_status.txt'))
}, error = function(e) {
  writeLines(c(paste('Module:', args[1]), 'Status: failed', conditionMessage(e)), file.path(root, 'run_status.txt'))
  stop(e)
})
