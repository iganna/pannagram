# Inversions from the alignment
# One row - one inversion: id, chr, beg.out, beg.in, end.in, end.out and whether every
# accession has the inversion relative to the pangenome coordinate (-1, 1, 0 - no data).
# Nested inversions are found by positions.

suppressMessages({ library(rhdf5)
  library(foreach)
  library(doParallel)
  library(optparse)
  library(pannagram)
  library(crayon)
})

source(system.file("utils/chunk_hdf5.R", package = "pannagram"))
source(system.file("utils/interval_func.R", package = "pannagram")) # interval codec + hdf5 layer
source(system.file("analys/inv_func.R", package = "pannagram"))

# ***********************************************************************
args = commandArgs(trailingOnly=TRUE)

option_list = list(
  make_option(c("--ref"),  type = "character", default = NULL, help = "prefix of the reference file"),
  make_option(c("--aln.type"),  type = "character", default = aln.type.msa, help = "type of alignment ('pan', 'ref', etc.)"),
  make_option("--path.features.msa", type = "character", default = NULL, help = "Path to msa dir (features)"),
  make_option("--path.inv", type = "character", default = NULL, help = "Path to the output dir"),
  make_option(c("--acc.anal"),  type = "character", default = NULL, help = "files with accessions to analyze"),
  make_option("--len.min", type = "integer", default = 1000, help = "Minimal length of an inversion (aligned positions)"),
  make_option("--tol", type = "integer", default = 500, help = "Tolerance of ragged ends of breakpoints"),
  make_option("--cores",             type = "integer",   default = 1,            help = "number of cores to use for parallel processing"),
  make_option("--path.log",         type = "character", default = NULL, help = "Path for log files"),
  make_option("--log.level", type = "character", default = NULL, help = "Level of log to be shown on the screen")
);

opt_parser = OptionParser(option_list=option_list);
opt = parse_args(opt_parser, args = args);

# ***********************************************************************
# ---- Logging ----

source(system.file("utils/chunk_logging.R", package = "pannagram")) # a common code for all R logging

# ***********************************************************************
# ---- Paths and variables ----

path.features.msa <- opt$path.features.msa
if(!dir.exists(path.features.msa)) stop(paste0('No Consensus directory found!', path.features.msa))

path.inv <- opt$path.inv
if(!dir.exists(path.inv)) stop(paste0('No directory for inversions found!', path.inv))

num.cores <- opt$cores
pokaz('Number of cores', num.cores, file=file.log.main, echo=echo.main)

len.min <- opt$len.min
tol <- opt$tol
pokaz('Minimal length of an inversion:', len.min, 'Tolerance of breakpoints:', tol, file=file.log.main, echo=echo.main)

# Accessions to analyse
acc.anal <- opt$acc.anal
if(is.null(acc.anal) || acc.anal == 'NULL') acc.anal = NULL
if(!is.null(acc.anal)){
  if (!file.exists(acc.anal)) {
    pokazAttention('File', acc.anal, 'does NOT exists, so no accession filtration is applied.', file=file.log.main)
    acc.anal = NULL
  } else {
    tmp = read.table(acc.anal, stringsAsFactors = F, colClasses = 'character', quote = "", comment.char = "")
    acc.anal = tmp[,1]
  }
}

# ***********************************************************************
# ---- Combinations of chromosomes ----

if (!is.null(opt$aln.type)) {
  aln.type = opt$aln.type
} else {
  aln.type = aln.type.msa
}

ref.name <- opt$ref
if(is.null(ref.name) || ref.name == "NULL") ref.name <- ''

# Common code for aln.pref, ref.suffix and s.combinations
source(system.file("utils/chunk_combinations.R", package = "pannagram"))

# Length of the pangenome: the attribute of the interval format, the dimension of the vector format
getPanLen <- function(file.comb, acc){
  a = rhdf5::h5readAttributes(file.comb, paste0('accs/', acc))
  if(!is.null(a$len.pan)) return(as.numeric(a$len.pan)[1])
  g = rhdf5::h5ls(file.comb)
  d = g$dim[(g$group == gr.accs.b) & (g$name == acc)]
  return(as.numeric(d))
}

# ***********************************************************************
# ---- Inversions ----

inv.all = list()
cplx.all = list()
accessions.all = c()

for(s.comb in s.combinations){

  q.chr = strsplit(s.comb, '_')[[1]][1]
  r.chr = strsplit(s.comb, '_')[[1]][2]
  if(q.chr != r.chr) {
    pokazAttention('Alignment of query chromosome', q.chr,
                   'to the reference chromosome', r.chr, 'will be skipped.', file=file.log.main)
    next
  }

  pokaz('Run for combination', s.comb, "...", file=file.log.main, echo=echo.loop)
  file.comb = paste0(path.features.msa, aln.pref, s.comb, ref.suff,'.h5')
  if(!file.exists(file.comb)) stop('Alignment file does not exist')

  groups = h5ls(file.comb)
  accessions = groups$name[groups$group == gr.accs.b]
  if(!is.null(acc.anal)){
    accessions = intersect(accessions, acc.anal)
    if(length(setdiff(acc.anal, accessions)) > 0) {
      pokazAttention('Not all the accessions of interest are in the Alignment.', file=file.log.main)
    }
  }
  if(length(accessions) < 2) next
  accessions.all = union(accessions.all, accessions)

  len.pan = getPanLen(file.comb, accessions[1])

  # Blocks of accessions
  myCluster <- parallel::makeCluster(num.cores, type = "PSOCK")
  doParallel::registerDoParallel(myCluster)
  parallel::clusterEvalQ(myCluster, {
    source(system.file("utils/interval_func.R", package = "pannagram"))
    source(system.file("analys/inv_func.R", package = "pannagram"))
  })

  blocks.list <- foreach(acc = accessions, .packages = "rhdf5") %dopar% {
    ivl = h5IvlReadAny(file.comb, acc)
    rhdf5::H5close()
    invBlocks(ivl, len.min)
  }
  parallel::stopCluster(myCluster)
  names(blocks.list) = accessions

  pokaz('Find inversions...', file=file.log.main, echo=echo.loop)
  res = invCall(blocks.list, len.pan, len.min, tol)
  pokaz('Inversions:', nrow(res$inv), 'Complex rearrangements:', nrow(res$cplx), file=file.log.main, echo=echo.loop)

  for(s in c('inv', 'cplx')){
    if(nrow(res[[s]]) == 0) next
    s.len = nchar(as.character(nrow(res[[s]])))
    id = paste(ifelse(s == 'inv', 'INV', 'CPLX'), q.chr, 'id', sprintf("%0*d", s.len, seq_len(nrow(res[[s]]))), sep = '_')
    res[[s]] = cbind(id = id, chr = q.chr, res[[s]])
  }
  inv.all[[s.comb]] = res$inv
  cplx.all[[s.comb]] = res$cplx

  rm(blocks.list)
  gc()
}

# ***********************************************************************
# ---- Save ----

s.header.inv = c(
  '# Inversions from the alignment: one row - one inversion',
  '# beg.in..end.in - inverted in every accession with the inversion; beg.out..end.out - the maximal extent;',
  '# beg.out..beg.in and end.in..end.out - ragged ends of the inversion',
  '# Values:',
  '#   -1 - the accession has the inversion relative to the pangenome coordinate',
  '#    1 - the accession has the orientation of the pangenome coordinate',
  '#    0 - no data',
  '# Nested inversions are found by positions; the values of a nested inversion are',
  '# relative to the segments around it, so they do not depend on the enclosing inversion')

s.header.cplx = c(
  '# Complex rearrangements: junctions, not explained by inversions (e.g., transpositions)',
  '# One row - one junction of two breakpoints: beg.out..beg.in and end.in..end.out',
  '# Values:',
  '#   -1 - the accession has the junction',
  '#    1 - the pangenome order at a breakpoint',
  '#    0 - no data')

saveInv <- function(res.list, file.out, s.header){
  col.pos = c('id', 'chr', 'beg.out', 'beg.in', 'end.in', 'end.out')
  res = data.frame(matrix(nrow = 0, ncol = length(col.pos) + length(accessions.all),
                          dimnames = list(NULL, c(col.pos, accessions.all))), check.names = F)
  for(x in res.list){
    if(nrow(x) == 0) next
    # An accession not aligned on a chromosome has no data there
    for(acc in setdiff(accessions.all, colnames(x))) x[[acc]] = 0
    res = rbind(res, x[, c(col.pos, accessions.all)])
  }
  for(s.col in col.pos[-(1:2)]) res[[s.col]] = format(res[[s.col]], scientific = F, trim = T)
  writeLines(s.header, file.out)
  suppressWarnings(write.table(res, file.out, quote = F, row.names = F, col.names = T,
                               sep = '\t', append = T))
  return(nrow(res))
}

file.inv = paste0(path.inv, 'inversions', ref.suff, '.txt')
file.cplx = paste0(path.inv, 'inversions_complex', ref.suff, '.txt')

n.inv = saveInv(inv.all, file.inv, s.header.inv)
n.cplx = saveInv(cplx.all, file.cplx, s.header.cplx)

pokaz('Inversions:', n.inv, 'saved to', file.inv, file=file.log.main, echo=echo.main)
pokaz('Complex rearrangements:', n.cplx, 'saved to', file.cplx, file=file.log.main, echo=echo.main)
