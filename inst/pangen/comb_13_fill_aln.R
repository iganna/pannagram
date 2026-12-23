# Get positiona for an extra alignment

suppressMessages({
  library(foreach)
  library(doParallel)
  library(optparse)
  library(crayon)
  library(rhdf5)
  # library(muscle)  #BiocManager::install("muscle")
  library(pannagram)
  library(igraph)
  # library(Biostrings)
})

source(system.file("utils/utils.R", package = "pannagram"))
source(system.file("pangen/comb_func.R", package = "pannagram"))
source(system.file("pangen/synteny_func.R", package = "pannagram"))
# source("synteny_funcs.R")

# pokazStage('Step 10. Prepare sequences for MAFFT')

# ***********************************************************************
# ---- Command line arguments ----

args = commandArgs(trailingOnly=TRUE)

option_list = list(
  make_option(c("--path.cons"),       type = "character", default = NULL, help = "path to consensus directory"),
  make_option(c("--path.extra"),      type = "character", default = NULL, help = "path to directory, where to combine fasta files for mafft runs"),
  make_option(c("-c", "--cores"),     type = "integer",   default = 1,    help = "number of cores to use for parallel processing"),
  make_option(c("--path.log"),        type = "character", default = NULL, help = "Path for log files"),
  make_option(c("--log.level"),       type = "character", default = NULL, help = "Level of log to be shown on the screen"),
  make_option(c("--aln.type.in"),      type = "character", default = NULL, help = "Alignment type of the input file"),
  make_option(c("--aln.type.out"),     type = "character", default = NULL, help = "Alignment type of the output file")
);


opt_parser = OptionParser(option_list=option_list);
opt = parse_args(opt_parser, args = args);

# print(opt)

# ***********************************************************************
# ---- Logging ----

source(system.file("utils/chunk_logging.R", package = "pannagram")) # a common code for all R logging

# ---- HDF5 ----

source(system.file("utils/chunk_hdf5.R", package = "pannagram")) # a common code for variables in hdf5-files
source(system.file("utils/interval_func.R", package = "pannagram")) # interval codec + hdf5 layer

# ***********************************************************************


aln.type.in <- opt$aln.type.in
if(is.null(aln.type.in)){
  aln.type.in = aln.type.add  
}

aln.type.out <- opt$aln.type.out
if(is.null(aln.type.out)){
  aln.type.out = aln.type.extra1  
}

pokazAttention("Prefs of in and out files:", aln.type.in, aln.type.out, file=file.log.main, echo=echo.main)

# ***********************************************************************
# ---- Values of parameters ----

# Number of cores for parallel processing
num.cores = opt$cores
if(is.null(num.cores)) stop('Whong number of cores: NULL')

# Path with the consensus output
if (!is.null(opt$path.cons)) path.cons <- opt$path.cons
if(!dir.exists(path.cons)) stop('Consensus folder does not exist')

# Path to chromosomes
if (!is.null(opt$path.chromosomes)) path.chromosomes <- opt$path.chromosomes

# Path to mafft input
if (!is.null(opt$path.extra)) path.extra <- opt$path.extra

path.work = paste0(path.extra, 'tmp/')
if (!dir.exists(path.work)) {
  dir.create(path.work)
}

# **************************************************************************
# ---- Combinations of chromosomes query-base to create the alignments ----

aln.type.in = paste0(aln.type.in, '_')
aln.type.out = paste0(aln.type.out, '_')

s.pattern <- paste0("^", aln.type.in, "\\d+_\\d+\\.h5$")
files <- list.files(path = path.cons, pattern = s.pattern, full.names = FALSE)
pref.combinations = gsub(aln.type.in, "", files)
pref.combinations <- sub("\\.h5$", "", pref.combinations)

if(length(pref.combinations) == 0) {
  stop('No files with the ref-based alignments are found')
}

pokaz('Combinations', pref.combinations, file=file.log.main, echo=echo.main)

# ***********************************************************************
# ---- MAIN program body ----

# Rebuild the set of completed items from all worker logs (any core count)
done.set <- getDoneSet(path.log)
if(length(done.set) > 0){
  pokaz('Skip already done:', length(done.set), file=file.log.main, echo=echo.main)
}
assign('.worker.id', 1, envir = .GlobalEnv)   # sequential outer loop -> single core_1.log

for(s.comb in pref.combinations){

  # ---- Checkpoint: skip already completed combinations ----
  s.comb.id <- s.comb
  if(s.comb.id %in% done.set) next

  # One log file per worker (bounded number of files); also the checkpoint ledger
  file.log.loop = initLoopLog(path.log)

  pokaz('* Combination', s.comb, file=file.log.loop, echo=echo.loop)
  q.chr = strsplit(s.comb, '_')[[1]][1]

  file.comb = paste0(path.cons, aln.type.in, s.comb,'.h5')
  file.out = paste0(path.cons, aln.type.out, s.comb,'.h5')

  # Create the output file (keep an existing one to resume; create only if missing)
  # No /blocks group any more (the block id is a column of every interval table)
  if(!file.exists(file.out)){
    suppressMessages({
      h5createFile(file.out)
      h5createGroup(file.out, gr.accs.e)
    })
  }
  
  # Accessions
  groups = h5ls(file.comb)
  accessions = groups$name[groups$group == gr.accs.b]
  
  len.comb = h5AccLen(file.comb, accessions[1])
  
  file.breaks.info = paste0(path.extra, "breaks_info_",s.comb,".RData")
  if(!file.exists(file.breaks.info)){
    # No extra breaks for this combination -> output alignment is an identity
    # copy of the input (downstream still expects <aln.type.out>_<comb>.h5 to exist).
    pokazAttention('No breaks for combination', s.comb, '- copying input alignment',
                   file=file.log.loop, echo=echo.loop)
    for(acc in accessions){
      acc.id <- paste0(s.comb.id, '_', acc)
      if(acc.id %in% done.set) next
      ivl = h5IvlRead(file.comb, acc)
      h5IvlWrite(file.out, acc, ivl, len.comb)
      markDone(acc.id, file=file.log.loop, echo=echo.loop)
    }
    h5PanLenSet(file.out, len.comb)
    markDone(s.comb.id, file=file.log.loop, echo=echo.loop)
    next
  }
  load(file.breaks.info)

  if(sum(breaks$idx.beg == breaks$idx.end) > 0) stop('Breaks are wrong')
  
  # Define Lengths
  breaks$len = breaks$idx.end - breaks$idx.beg - 1  # MINUS! because these are not posisiotns, but positions around
  breaks$len.new = rep(0, nrow(breaks))
  idx.skip = c()
  for (i.b in seq_len(nrow(breaks))) {
    file.br.len = paste0(path.extra, breaks$id.s[i.b], '_len.RData')
    file.br.out = paste0(path.extra, breaks$id.s[i.b], '_out.RData')
    if(file.exists(file.br.len) & file.exists(file.br.out)){
      load(file.br.len)
      breaks$len.new[i.b] = len.aln
    } else {
      idx.skip = c(idx.skip, i.b)
    }
  }
  
  if(length(idx.skip) > 0){
    pokazAttention('Number of breaks to skip is', length(idx.skip), file=file.log.loop)
    breaks = breaks[-idx.skip,,drop=F]
    pokazAttention('Number of breaks remained', nrow(breaks), file=file.log.loop, echo=echo.loop)
  }
  
  if(nrow(breaks) == 0){
    # All breaks were skipped (or none were saved) -> identity copy, as above
    pokazAttention('No breaks remained for combination', s.comb, '- copying input alignment',
                   file=file.log.loop, echo=echo.loop)
    for(acc in accessions){
      acc.id <- paste0(s.comb.id, '_', acc)
      if(acc.id %in% done.set) next
      ivl = h5IvlRead(file.comb, acc)
      h5IvlWrite(file.out, acc, ivl, len.comb)
      markDone(acc.id, file=file.log.loop, echo=echo.loop)
    }
    h5PanLenSet(file.out, len.comb)
    markDone(s.comb.id, file=file.log.loop, echo=echo.loop)
    next
  }
  
  breaks$len.plus = breaks$len.new - breaks$len
  idx.minus = which(breaks$len.plus < 0)
  if(length(idx.minus) > 0){
    stop('Reduce of the alignment')
  }
  
  # From idx.beg + 1 on, everything moves by len.plus
  shift = getShift(breaks$idx.beg + 1, breaks$len.plus)
  len.new = shiftPos(len.comb, shift)
  
  if(len.new != sum(len.comb + sum(breaks$len.plus))) stop('Something if wrong with positions')
  breaks$new.beg = shiftPos(breaks$idx.beg, shift) + 1
  breaks$new.end = shiftPos(breaks$idx.end, shift) - 1 
  
  len.to.check = breaks$new.end - breaks$new.beg + 1
  
  if(sum(len.to.check != breaks$len.new) > 0) stop('Calculation of positions is wrong')
  
  # Inner positions of breaks are replaced by the new alignments
  r.inner = data.frame(beg = breaks$idx.beg + 1, end = breaks$idx.end - 1)
  r.inner = r.inner[r.inner$end >= r.inner$beg,,drop=F]
  
  if((len.comb - rangesLen(rangesMerge(r.inner$beg, r.inner$end)) + sum(breaks$len.new)) != len.new) stop('Somwthing wrong with lengths 2')
  
  # ---- New alignments of breaks, as intervals by accessions ----
  # Each file is read once; its rows become interval tables in the new coordinates
  readBreak <- function(i.b, breaks, path.extra, accessions){
    file.br.out <- paste0(path.extra, breaks$id.s[i.b], '_out.RData')
    load(file.br.out) # ivl.new (interval tables in the break coordinates) and msa.new
    ivl.br = list()
    for(acc in accessions){
      ivl.acc = ivl.new[[acc]]
      if(is.null(ivl.acc) || (nrow(ivl.acc) == 0)) next
      if(max(ivlPanEnd(ivl.acc)) > breaks$len.new[i.b]) stop('Break alignment is longer than its length')
      ivl.acc$pan.beg = as.integer(ivl.acc$pan.beg + breaks$new.beg[i.b] - 1)
      ivl.br[[acc]] = ivl.acc
    }
    return(ivl.br)
  }
  
  if (num.cores == 1) {
    ivl.breaks = lapply(seq_len(nrow(breaks)), readBreak, 
                        breaks = breaks, path.extra = path.extra, accessions = accessions)
  } else {
    myCluster <- makeCluster(num.cores, type = "PSOCK")
    registerDoParallel(myCluster)
    parallel::clusterEvalQ(myCluster, source(system.file("utils/interval_func.R", package = "pannagram")))
    ivl.breaks <- foreach(i.b = seq_len(nrow(breaks)), 
                          .packages = c('utils')) %dopar% {
                            readBreak(i.b, breaks, path.extra, accessions)
                          }
    stopCluster(myCluster)
  }
  
  r.new = data.frame(beg = breaks$new.beg, end = breaks$new.end)
  
  for(acc in accessions){

    # ---- Checkpoint: skip accessions already written for this combination ----
    acc.id <- paste0(s.comb.id, '_', acc)
    if(acc.id %in% done.set) next

    pokaz('Accessions', acc, file=file.log.loop, echo=echo.loop)

    ivl = h5IvlRead(file.comb, acc)
    ivl.new = ivlCut(ivl, r.inner, blocks = FALSE)
    ivl.new = ivlShift(ivl.new, shift, blocks = FALSE)
    ivl.new = ivlCut(ivl.new, r.new, blocks = FALSE)
    
    # Put the new alignments of breaks
    ivl.add = do.call(rbind, lapply(ivl.breaks, function(ivl.br) ivl.br[[acc]]))
    if(!is.null(ivl.add)){
      ivl.new = rbind(ivl.new, ivl.add)
    }
    ivl.new = ivlNormalize(ivl.new)
    
    if(ivlHasDup(ivl.new, signed = TRUE)){
      stop("Duplicates are found")
    } 

    pokaz('Save new...', file=file.log.loop, echo=echo.loop)
    h5IvlWrite(file.out, acc, ivl.new, len.new)
    markDone(acc.id, file=file.log.loop, echo=echo.loop)

  }

  h5PanLenSet(file.out, len.new)

  # ---- Checkpoint marker: combination fully processed ----
  markDone(s.comb.id, file=file.log.loop, echo=echo.loop)
}