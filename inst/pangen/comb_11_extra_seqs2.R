# Get positiona for an extra alignment

suppressMessages({
  library(foreach)
  library(doParallel)
  library(optparse)
  library(crayon)
  library(rhdf5)
  # library(muscle) #BiocManager::install("muscle")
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
  make_option(c("--path.cons"),        type = "character", default = NULL, help = "path to consensus directory"),
  make_option(c("--path.chromosomes"), type = "character", default = NULL, help = "path to directory with chromosomes"),
  make_option(c("--path.extra"),       type = "character", default = NULL, help = "path to directory, where to combine fasta files for mafft runs"),
  make_option(c("-c", "--cores"),      type = "integer",   default = 1,    help = "number of cores to use for parallel processing"),
  make_option(c("--path.log"),         type = "character", default = NULL, help = "Path for log files"),
  make_option(c("--log.level"),        type = "character", default = NULL, help = "Level of log to be shown on the screen"),
  make_option(c("--len.cutoff"),       type = "integer",   default = 1e9, help = "Max break considered"),
  make_option(c("--aln.type.in"),      type = "character", default = NULL, help = "Alignment type")
)

opt_parser = OptionParser(option_list=option_list);
opt = parse_args(opt_parser, args = args);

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

pokazAttention("Prefs of in files:", aln.type.in, file=file.log.main, echo=echo.main)

# ***********************************************************************
# ---- Values of parameters ----

# Number of cores for parallel processing
num.cores = opt$cores
if(is.null(num.cores)) stop('Whong number of cores: NULL')

# Max length of break to consider
len.cutoff = opt$len.cutoff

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

s.pattern <- paste0("^", aln.type.in, "\\d+_\\d+\\.h5$")
# s.pattern <- paste0("^", aln.type.in, ".*")
files <- list.files(path = path.cons, pattern = s.pattern, full.names = FALSE)
pref.combinations = gsub(aln.type.in, "", files)
pref.combinations <- sub("\\.h5$", "", pref.combinations)

if(length(pref.combinations) == 0) {
  stop('No files alignments are found')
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
  
  groups = h5ls(file.comb)
  accessions = groups$name[groups$group == gr.accs.b]
  n.acc = length(accessions)
  pokaz("Number of accessions", length(accessions), file=file.log.loop, echo=echo.loop)
  
  # save(list = ls(), file =paste0(path.extra, "tmp_breaks.RData"))
  
  # Get breaks
  breaks.init = c()
  for(acc in accessions){
    pokaz(acc, file=file.log.loop, echo=echo.loop)
    ivl = h5IvlRead(file.comb, acc)

    breaks.acc = ivlBreaks(ivl)
    if(nrow(breaks.acc) > 0){
      breaks.acc$acc = acc
      breaks.acc$len.acc = abs(breaks.acc$val.end - breaks.acc$val.beg) - 1
      breaks.acc$len.comb = abs(breaks.acc$idx.end - breaks.acc$idx.beg) - 1
    } else {
      breaks.acc = data.frame(val.beg = numeric(0), val.end = numeric(0),
                              idx.beg = numeric(0), idx.end = numeric(0),
                              acc = character(0), len.acc = numeric(0), len.comb = numeric(0))
    }
    idx.bad.orientation = which(breaks.acc$val.beg > breaks.acc$val.end)
    if(length(idx.bad.orientation) > 0){
      pokazAttention("Wrong orientation. Number:", length(idx.bad.orientation), file=file.log.loop, echo=echo.loop)
      breaks.acc = breaks.acc[-idx.bad.orientation,,drop=F]
    }
    breaks.init = rbind(breaks.init, breaks.acc)
  }
  
  if(nrow(breaks.init) == 0){
    pokaz('Nothing to add', file=file.log.loop, echo=echo.loop)
    markDone(s.comb.id, file=file.log.loop, echo=echo.loop)
    next
  }

  idx.extra = which(breaks.init$len.comb > len.cutoff)
  if(length(idx.extra) > 0){
    breaks.init.extra = breaks.init[idx.extra,]
    breaks.init = breaks.init[-idx.extra,] 
  }
  
  if(nrow(breaks.init) == 0){
    pokaz('Nothing to add', file=file.log.loop, echo=echo.loop)
    markDone(s.comb.id, file=file.log.loop, echo=echo.loop)
    next
  }

  # Sort and IDs
  breaks.init = breaks.init[order(-breaks.init$idx.end),]
  breaks.init = breaks.init[order(breaks.init$idx.beg),]
  breaks.init$id = 1:nrow(breaks.init)
  
  # Breaks from the previous data
  
  breaks <- mergeOverlaps(breaks.init)
  n.digits <- nchar(as.character(nrow(breaks)))
  format.digits <- paste0("%0", n.digits, "d")
  breaks$gr = 1:nrow(breaks)
  
  # Assign initial breaks to groups
  breaks.init$gr = 0
  for (i.b in 1:nrow(breaks)) {
    pos.b <- breaks$idx.beg[i.b]
    pos.e <- breaks$idx.end[i.b]
    breaks.init[(breaks.init$idx.beg >= pos.b) & (breaks.init$idx.end <= pos.e),]$gr = i.b
  }
  
  if(sum(breaks.init$gr == 0) > 0) stop('Some groups were wrongly defined')
  
  
  # ---- Get the consensus sequences and save then into files ----
  pokaz('Get consensus sequences', file=file.log.loop, echo=echo.loop)
  breaks$id.s = sapply(1:nrow(breaks), function(i.b) paste0('break_',s.comb, '_', sprintf(format.digits, i.b)))
  breaks.init$seq = ''

  # Idempotent: per-break fasta/idx files below are written in append mode, so drop any
  # partial output left by a previously interrupted run of this combination.
  for(f.rm in c(paste0(path.extra, breaks$id.s, '_group.fasta'),
                paste0(path.extra, breaks$id.s, '_group_ivl.txt'),
                paste0(path.extra, breaks$id.s, '_add.fasta'))){
    if(file.exists(f.rm)) invisible(file.remove(f.rm))
  }
  
  # Inner parts of the common breaks
  r.br = data.frame(beg = breaks$idx.beg + 1, end = breaks$idx.end - 1)
  i.br.inner = which(r.br$end >= r.br$beg)
  r.br = r.br[i.br.inner,,drop=F]

  for(acc in accessions){
    pokaz("Accession", acc, file=file.log.loop, echo=echo.loop)
    # Read the chromosome
    file.chromosome = paste(path.chromosomes, 
                            acc, 
                            '_chr', q.chr, '.fasta', sep = '')
    genome = toupper(readFasta(file.chromosome))
    genome.rc = genomeRc(genome)
    
    # Read the alignment
    ivl = h5IvlRead(file.comb, acc)
    
    pokaz('Save common breaks..', file=file.log.loop, echo=echo.loop)
    # Pieces of the accession inside the breaks, in the order of the pangenome.
    # For every break: 
    #   _group_ivl.txt - pieces in the break coordinates (column j = pangenome idx.beg + j)
    #   _group.fasta   - the sequence of the accession over the break, without gaps
    pieces = ivlRestrict(ivl, r.br)
    pieces = pieces[order(pieces$i.r, pieces$pan.beg),,drop=F]
    pieces$seq = piecesSeq(pieces, genome, genome.rc)
    
    for(i.r in unique(pieces$i.r)){
      i.b = i.br.inner[i.r]
      p.b = pieces[pieces$i.r == i.r,,drop=F]
      
      s.b.name = paste0('acc_', acc, '_', breaks$id.s[i.b])
      s.b = setNames(paste0(p.b$seq, collapse = ''), s.b.name)
      
      file.br.fasta = paste0(path.extra, breaks$id.s[i.b], '_group.fasta')
      writeFasta(s.b, file.br.fasta, append = file.exists(file.br.fasta))
      
      file.br.idx = paste0(path.extra, breaks$id.s[i.b], '_group_ivl.txt')
      p.out = data.frame(acc = acc, 
                         pan.beg = p.b$pan.beg - breaks$idx.beg[i.b], 
                         len = p.b$len, 
                         v.beg = p.b$v.beg)
      write.table(p.out, file.br.idx, sep = '\t', quote = F, row.names = F, 
                  col.names = !file.exists(file.br.idx), append = file.exists(file.br.idx))
    }
    
    pokaz('Save additional sequences..', file=file.log.loop, echo=echo.loop)
    i.add = which(breaks.init$acc == acc)
    if(length(i.add) > 0){
      pos.b = breaks.init$val.beg[i.add] + 1
      pos.e = breaks.init$val.end[i.add] - 1
      if(any((pos.b <= 0) & (pos.e >= 0))) stop('Wrong sequence is taken')
      
      s.add = piecesSeq(data.frame(v.beg = pos.b, len = pos.e - pos.b + 1), genome, genome.rc)
      breaks.init$seq[i.add] = s.add
      
      # Check length
      if(any(nchar(s.add) != breaks.init$len.acc[i.add])){
        stop('Wrong sequence is taken')
      }
      
      s.add.name = paste0('acc_', acc, '_', breaks$id.s[i.add], '|', pos.b, '|', pos.e)
      for(k in seq_along(i.add)){
        file.br.fasta = paste0(path.extra, breaks$id.s[breaks.init$gr[i.add[k]]], '_add.fasta')
        writeFasta(setNames(s.add[k], s.add.name[k]), file.br.fasta, append = file.exists(file.br.fasta))
      }
    }
    rm(genome, genome.rc)
  }
  
  pokaz('Save..', file=file.log.loop, echo=echo.loop)
  
  if(sum(breaks.init$seq == '') > 0) stop('Some sequences are empty')
  
  file.breaks.info = paste0(path.extra, "breaks_info_",s.comb,".RData")
  # pokaz(file.breaks.info)
  save(list = c("breaks.init", "breaks"), file =file.breaks.info)

  gc()

  H5close()
  gc()

  # ---- Checkpoint marker: combination fully processed ----
  markDone(s.comb.id, file=file.log.loop, echo=echo.loop)
}



