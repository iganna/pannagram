# Plot inversions on the synteny plot (panplot): one picture per chromosome
# The frames mark the accessions with the inversion, the labels - the ids from the table of inversions.
# The synteny blocks are needed (step -blocks).

suppressMessages({ library(rhdf5)
  library(foreach)
  library(doParallel)
  library(optparse)
  library(pannagram)
  library(crayon)
  library(ggplot2)
})

source(system.file("utils/chunk_hdf5.R", package = "pannagram"))
source(system.file("visualisation/panplot.R", package = "pannagram"))
source(system.file("visualisation/invplot.R", package = "pannagram"))

# ***********************************************************************
args = commandArgs(trailingOnly=TRUE)

option_list = list(
  make_option(c("--ref"),  type = "character", default = NULL, help = "prefix of the reference file"),
  make_option(c("--aln.type"),  type = "character", default = aln.type.msa, help = "type of alignment ('pan', 'ref', etc.)"),
  make_option("--path.project", type = "character", default = NULL, help = "Path to the project"),
  make_option("--path.inv", type = "character", default = NULL, help = "Path to the dir with the table of inversions"),
  make_option("--path.figures", type = "character", default = "", help = "Path to folder with figures"),
  make_option("--cores", type = "integer", default = 1, help = "number of cores to use for parallel processing"),
  make_option("--path.log", type = "character", default = NULL, help = "Path for log files"),
  make_option("--log.level", type = "character", default = NULL, help = "Level of log to be shown on the screen")
);

opt_parser = OptionParser(option_list=option_list);
opt = parse_args(opt_parser, args = args);

# ***********************************************************************
# ---- Logging ----

source(system.file("utils/chunk_logging.R", package = "pannagram")) # a common code for all R logging

# ***********************************************************************
# ---- Paths and variables ----

path.project <- opt$path.project
if(!dir.exists(path.project)) stop(paste0('Project directory does not exist: ', path.project))

path.inv <- opt$path.inv
if(!dir.exists(path.inv)) stop(paste0('No directory with inversions found: ', path.inv))

path.figures <- opt$path.figures
if(!dir.exists(path.figures)) stop(paste0('Folder for figures does not exist: ', path.figures))

num.cores <- opt$cores
pokaz('Number of cores', num.cores, file=file.log.main, echo=echo.main)

aln.type <- if(!is.null(opt$aln.type)) opt$aln.type else aln.type.msa

ref.name <- opt$ref
if(is.null(ref.name) || ref.name == "NULL") ref.name <- ''
ref.suff <- if(ref.name == '') '' else paste0('_', ref.name)

file.inv <- paste0(path.inv, 'inversions', ref.suff, '.txt')
if(!file.exists(file.inv)) stop(paste0('No table of inversions (run -inv): ', file.inv))

file.blocks <- paste0(path.project, '/.intermediate/msa/syn_blocks_', ifelse(ref.suff == '', aln.type, 'ref'), ref.suff, '.rds')
if(!file.exists(file.blocks)) stop(paste0('No synteny blocks (run -blocks): ', file.blocks))

# ***********************************************************************
# ---- Plots ----

inv = read.table(file.inv, header = TRUE, sep = '\t', comment.char = '#', check.names = FALSE, stringsAsFactors = FALSE)
chrs = sort(unique(inv$chr))
pokaz('Chromosomes with inversions:', length(chrs), file=file.log.main, echo=echo.main)

myCluster <- parallel::makeCluster(num.cores, type = "PSOCK")
doParallel::registerDoParallel(myCluster)

res = foreach(i.chr = chrs, .packages = c("ggplot2", "pannagram"), .combine = c) %dopar% {
  source(system.file("visualisation/panplot.R", package = "pannagram"))
  source(system.file("visualisation/invplot.R", package = "pannagram"))
  p = invplot(path.project, i.chr, inv, aln.type = aln.type, ref.acc = ref.name)
  file.fig = paste0(path.figures, 'inversions', ref.suff, '_chr', i.chr, '.png')
  ggsave(file.fig, p, width = 9, height = 4.5, dpi = 300)
  file.fig
}
parallel::stopCluster(myCluster)

pokaz('Pictures:', length(res), 'saved to', path.figures, file=file.log.main, echo=echo.main)
