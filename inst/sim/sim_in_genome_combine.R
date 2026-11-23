# Load the necessary library
library(optparse)
source(system.file("sim/sim_func.R", package = "pannagram"))
source(system.file("utils/utils.R", package = "pannagram"))

# Define options
option_list = list(
  make_option(c("--out_dir"), type = "character", default = NULL,
              help = "Path to the output coverage file", metavar = "FILE"),
  make_option(c("--targets"), type = "character", default = NULL,
              help = "Comma-separated names of the targets of the run", metavar = "NAMES"),
  make_option(c("--sim"), type = "numeric", default = 90,
              help = "Similarity threshold", metavar = "NUMBER"),
  make_option(c("--coverage"), type = "numeric", default = NULL,
              help = "Coverage threshold", metavar = "NUMBER")
)

# Create the option parser
opt_parser = OptionParser(option_list = option_list)

# Parse the arguments
opt = parse_args(opt_parser)

# Check for the presence of all required arguments
output.dir <- ifelse(!is.null(opt$out_dir), opt$out_dir, 
                      stop("Output file not specified", call. = FALSE))
sim.cutoff <- ifelse(!is.null(opt$sim), opt$sim, 
                     stop("Similarity threshold not specified", call. = FALSE))
sim.cutoff = as.numeric(sim.cutoff)

coverage <- ifelse(is.null(opt$coverage), sim.cutoff, opt$coverage)

# ---- Testing ----

# blast.file = 'tmp.txt.blast.tmp'
# source("pannagram/utils.R")
# fasta.file = 'new_genes/new_genes.fasta'
# sim.cutoff = 0.85


# ---- Main ----

if(is.null(opt$targets)) stop("Targets not specified", call. = FALSE)
targets = sort(strsplit(opt$targets, ',')[[1]])

# Only the targets of this run: a .cnt of a genome removed since must not get in.
# A target without copies has no .cnt and gets a zero column.
suff.cnt = paste0('_', sim.cutoff, '_', coverage, '.cnt')
files = file.path(output.dir, paste0(targets, suff.cnt))

total.cnt.list = list()
total.cnt.names = c()
for (i.file in seq_along(files)) {
  if(!file.exists(files[i.file])) next
  data <- read.table(files[i.file], header = TRUE, stringsAsFactors = F, comment.char = "", check.names = F)
  total.cnt.list[[targets[i.file]]] = data[,ncol(data), drop=F]
  total.cnt.names = unique(c(total.cnt.names, rownames(data)))
}

if(length(total.cnt.list) == 0){
  pokazAttention('Query sequences were not found in the genomes; the copy number table is empty.')
}

mx.cnt = matrix(0, nrow = length(total.cnt.names), ncol = length(targets), 
                dimnames = list(total.cnt.names, targets))

for (acc in names(total.cnt.list)) {
  mx.cnt[rownames(total.cnt.list[[acc]]),acc] = total.cnt.list[[acc]][,1]
}

# Written even when empty: a table of a previous run must not stay
write.table(mx.cnt,
            file      = paste0(output.dir, "/total_counts_", sim.cutoff, "_", coverage, ".txt"),
            sep       = "\t",
            quote     = FALSE,
            row.names = TRUE,
            col.names = NA)
