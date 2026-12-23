# Get positiona for an extra alignment

suppressMessages({
  library(foreach)
  library(doParallel)
  library(optparse)
  library(crayon)
  library(rhdf5)
})

source(system.file("utils/utils.R", package = "pannagram"))
# source(system.file("pangen/synteny_funcs.R", package = "pannagram"))

# ***********************************************************************
# ---- Command line arguments ----

args = commandArgs(trailingOnly=TRUE)

option_list <- list(
  make_option("--path.features.msa",  type = "character", default = NULL, help = "Path to msa directory (features)"),
  make_option("--path.inter.msa",     type = "character", default = NULL, help = "Path to msa directory (internal)"),
  make_option("--accessions",         type = "character", default = NULL, help = "File containing accessions to analyze"),
  make_option("--cores",              type = "integer",   default = 1,    help = "Number of cores to use for parallel processing"),
  make_option("--path.log",           type = "character", default = NULL, help = "Path for log files"),
  make_option("--log.level",          type = "character", default = NULL, help = "Level of log to be shown on the screen")
)

opt_parser = OptionParser(option_list=option_list);
opt = parse_args(opt_parser, args = args);

# print(opt)

max.len.gap = 100000  # This should be a parameter!!!
min.block.len = 100

# ***********************************************************************
# ---- Logging ----
source(system.file("utils/chunk_logging.R", package = "pannagram")) # a common code for all R logging

# ---- HDF5 ----
source(system.file("utils/chunk_hdf5.R", package = "pannagram")) # a common code for variables in hdf5-files
source(system.file("utils/interval_func.R", package = "pannagram")) # interval codec + hdf5 layer

aln.type.in = paste0(aln.type.comb, '_')
aln.type.out = paste0(aln.type.clean, '_')

# ***********************************************************************
# ---- Accessions ----

file.acc <- ifelse(!is.null(opt$accessions), opt$accessions, stop("File with accessions are not specified"))
tmp <- read.table(file.acc, stringsAsFactors = F, colClasses = 'character', quote = "", comment.char = "")
accessions.specified <- as.character(tmp[,1])

# ***********************************************************************
# ---- Values of parameters ----

# Set the number of cores for parallel processing
num.cores.max = 10
num.cores <- min(num.cores.max, ifelse(!is.null(opt$cores), opt$cores, num.cores.max))

# Path with the consensus output
if (!is.null(opt$path.features.msa)) path.features.msa <- opt$path.features.msa
if(!dir.exists(path.features.msa)) stop('path_features_msa directory does not exist')

if (!is.null(opt$path.inter.msa)) path.inter.msa <- opt$path.inter.msa
if(!dir.exists(path.inter.msa)) stop('path_inter_msa folder does not exist')

# ***********************************************************************
# ---- Combinations of chromosomes query-base to create the alignments ----

s.pattern <- paste0("^", aln.type.in, ".*\\.*h5$")
files <- list.files(path = path.inter.msa, pattern = s.pattern, full.names = FALSE)
pref.combinations = gsub(aln.type.in, "", files)
pref.combinations <- sub("\\.h5$", "", pref.combinations)

if(length(pref.combinations) == 0) {
  stop('No files with the ref-based alignments are found')
}

pokaz('Combinations', pref.combinations, file=file.log.main, echo=echo.main)

# ***********************************************************************
# ---- MAIN program body ----

loop.function <- function(s.comb,
                          done.set = character(0),
                          echo.loop=T){

  # ---- Checkpoint: skip already completed combinations ----
  s.comb.id <- s.comb
  if(s.comb.id %in% done.set){
    return(NULL)
  }

  # One log file per worker (bounded number of files); also the checkpoint ledger
  file.log.loop = initLoopLog(path.log)

  # --- --- --- --- --- --- --- --- --- --- ---
  pokaz('Combination', s.comb, file=file.log.loop, echo=echo.loop)
  file.comb.in = paste0(path.inter.msa, aln.type.in, s.comb,'.h5')
  file.comb.out = paste0(path.features.msa, aln.type.out, s.comb,'.h5')
  
  if(!file.exists(file.comb.in)){
    stop('File with combined references does not exist')
  }
  
  # Create the output file
  # suppressMessages({
  #   file.remove(file.comb.out)
  #   h5createFile(file.comb.out)
  #   h5createGroup(file.comb.out, gr.blocks)
  #   h5createGroup(file.comb.out, gr.accs.e)
  # })
  # No /blocks group any more: the block id lives in the `block` column of every
  # interval table (utils/interval_func.R).
  if(!file.exists(file.comb.out)){
      h5createFile(file.comb.out)
      h5createGroup(file.comb.out, gr.accs.e)
  }
  
  # Trusted positions, as ranges
  idx.trust = h5CntRead(file.comb.in, v.idx.trust)
  r.trust = rangesMerge(idx.trust$beg, idx.trust$end)
  groups = h5ls(file.comb.in)
  accessions = groups$name[groups$group == gr.accs.b]
  accessions = intersect(accessions, accessions.specified)
  
  # ---- Cleanup ----
  pokaz('Cleanup..', file=file.log.loop, echo=echo.loop)
  # The survive-mask is fixed once, before any accession is compressed:
  # after that the output holds compressed data and the mask cannot be rebuilt
  file.nonzero = paste0(path.inter.msa, 'nonzero_', s.comb, '.rds')
  mask.id = paste0(s.comb.id, '_mask')
  if(mask.id %in% done.set){
    r.nonzero = readRDS(file.nonzero)
  } else {
    r.nonzero = data.frame(beg = numeric(0), end = numeric(0))
    for(acc in accessions){
    
      pokaz('Accession cleanup', acc, file=file.log.loop, echo=echo.loop)
    
      clean.id = paste0(s.comb.id, '_clean_', acc)
      if(!(clean.id %in% done.set)){
      
        ivl = h5IvlRead(file.comb.in, acc)
        ivl.init = ivlCompress(ivl, r.trust)
      
        # Remove short blocks; twice, because neighbours can merge after the first round
        for(i in 1:2){
          if(nrow(ivl.init) == 0) break
        
          # Blocks: number of positions and the span in the pangenome
          b.len = tapply(ivl.init$len, ivl.init$block, sum)
          b.beg = tapply(ivl.init$pan.beg, ivl.init$block, min)
          b.end = tapply(ivlPanEnd(ivl.init), ivl.init$block, max)
        
          idx.remove = b.len <= min.block.len
          if(sum(idx.remove) == 0) break
        
          ivl.init = ivlCut(ivl.init, data.frame(beg = b.beg[idx.remove], end = b.end[idx.remove]))
        }
      
        h5IvlWrite(file.comb.out, acc, ivl.init, rangesLen(r.trust))

        markDone(clean.id, file=file.log.loop, echo=echo.loop)
      } else {
        # Cleaning was done in a prior run: read the CLEANED table back from the
        # output, so the survive-mask for the whole combination is built from
        # cleaned, not raw, data on resume.
        ivl.init = h5IvlRead(file.comb.out, acc)
      }

      r.nonzero = rangesMerge(c(r.nonzero$beg, ivl.init$pan.beg), 
                              c(r.nonzero$end, ivlPanEnd(ivl.init)))
    }
    saveRDS(r.nonzero, file.nonzero)
    markDone(mask.id, file=file.log.loop, echo=echo.loop)
  }
  
  # ---- Remove zeros ----
  pokaz('Remove zeros..', file=file.log.loop, echo=echo.loop)
  
  for(acc in accessions){
    pokaz('Accession', acc, file=file.log.loop, echo=echo.loop)
    
    zero.id = paste0(s.comb.id, '_zero_', acc)
    if(!(zero.id %in% done.set)) {
      ivl = h5IvlRead(file.comb.out, acc)
      ivl = ivlCompress(ivl, r.nonzero)

      # Rewrite (idempotent)
      h5IvlWrite(file.comb.out, acc, ivl, rangesLen(r.nonzero))
      markDone(zero.id, file=file.log.loop, echo=echo.loop)
    }
  }
  
  # Canonical pangenome length of the output file
  h5PanLenSet(file.comb.out, rangesLen(r.nonzero))

  # ---- Breaks ----
  pokaz('Find breaks..', file=file.log.loop, echo=echo.loop)
  # NOTE: kept as an iterative rbind on purpose. do.call(rbind,list) is faster but
  # R disambiguates duplicate data.frame rownames differently there, so the saved
  # breaks_*.rds would not be byte-identical to the original (values are the same).
  idx.breaks = c()
  for(acc in accessions){
    pokaz('Accession', acc, file=file.log.loop, echo=echo.loop)
    
    ivl.acc = h5IvlRead(file.comb.out, acc)
    df = ivlBreaks(ivl.acc)
    
    # All jumps are between blocks: this accession contributes no breaks
    if(nrow(df) == 0) next
    
    df$acc = acc
    df$len.acc = abs(df$val.end - df$val.beg) - 1
    df$len.comb = abs(df$idx.end - df$idx.beg) - 1

    idx.breaks = rbind(idx.breaks, df)
  }

  file.breaks = paste0(path.inter.msa, 'breaks_', s.comb,'.rds')
  saveRDS(idx.breaks, file.breaks)
  
  rmSafe(idx.breaks)
  
  H5close()
  gc()

  # ---- Checkpoint marker: combination fully processed ----
  markDone(s.comb.id, file=file.log.loop, echo=echo.loop)
  return(NULL)
}

# ***********************************************************************
# ---- Loop  ----

# Rebuild the set of completed combinations from all worker logs (any core count)
done.set <- getDoneSet(path.log)
if(length(done.set) > 0){
  pokaz('Skip already done:', length(done.set), file=file.log.main, echo=echo.main)
}

if(num.cores == 1){
  assign('.worker.id', 1, envir = .GlobalEnv)   # stable single file core_1.log
  for(s.comb in pref.combinations){
    loop.function(s.comb, done.set = done.set, echo.loop=echo.loop)
  }
} else {
  # Set the number of cores for parallel processing
  myCluster <- makeCluster(num.cores, type = "PSOCK")
  registerDoParallel(myCluster)
  parallel::clusterEvalQ(myCluster, source(system.file("utils/interval_func.R", package = "pannagram")))

  # Assign a stable worker id (1..N) to each worker -> bounded, reused file names
  parallel::clusterApply(myCluster, seq_len(num.cores),
                         function(i) assign('.worker.id', i, envir = .GlobalEnv))

  tmp = foreach(s.comb = pref.combinations,
                .packages=c('rhdf5', 'crayon'))  %dopar% {
                  loop.function(s.comb, done.set = done.set, echo.loop=echo.loop)
                }
  stopCluster(myCluster)
}


pokaz('Done.',
      file=file.log.main, echo=echo.main)



