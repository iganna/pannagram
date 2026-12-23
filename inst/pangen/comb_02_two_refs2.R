#' How the output files look like:
#'     group           name       otype   dclass      dim
#'         /           accs   H5I_GROUP                  
#'     /accs              0 H5I_DATASET    FLOAT 28940631
#'     /accs          10002 H5I_DATASET    FLOAT 28940631
#'     /accs          10015 H5I_DATASET    FLOAT 28940631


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
  make_option("--ref0",       type = "character", default = NULL, help = "Reference file 1"),
  make_option("--ref1",       type = "character", default = NULL, help = "Reference file 2"),
  make_option("--cores",      type = "integer",   default = 1,    help = "Number of cores to use for parallel processing"),
  make_option("--path.log",   type = "character", default = NULL, help = "Path for log files"),
  make_option("--log.level",  type = "character", default = NULL, help = "Level of log to be shown on the screen")
)

opt_parser = OptionParser(option_list=option_list);
opt = parse_args(opt_parser, args = args);

# print(opt)

# ***********************************************************************
# ---- Logging ----
source(system.file("utils/chunk_logging.R", package = "pannagram")) # a common code for all R logging

# ---- HDF5 ----
source(system.file("utils/chunk_hdf5.R", package = "pannagram")) # a common code for variables in hdf5-files
source(system.file("utils/interval_func.R", package = "pannagram")) # interval codec + hdf5 layer

aln.type.in = paste0(aln.type.ref, '_')
aln.type.out = paste0(aln.type.comb, '_')

# ***********************************************************************
# ---- Accessions ----

file.acc <- ifelse(!is.null(opt$accessions), opt$accessions, stop("File with accessions are not specified"))
accessions.specified <- as.character(read.table(file.acc, stringsAsFactors = FALSE, colClasses = 'character', quote = "", comment.char = "")[, 1])

# ***********************************************************************
# ---- Values of parameters ----

# Number of cores for parallel processing
num.cores <- opt$cores

# Path with the consensus output
if (!is.null(opt$path.features.msa)) path.features.msa <- opt$path.features.msa
if(!dir.exists(path.features.msa)) stop('path_features_msa directory does not exist')

if (!is.null(opt$path.inter.msa)) path.inter.msa <- opt$path.inter.msa
if(!dir.exists(path.inter.msa)) stop('path_inter_msa folder does not exist')

# Reference genomes
ref0 <- if (is.null(opt$ref0)) stop("opt$ref0 is NULL") else opt$ref0
ref1 <- if (is.null(opt$ref1)) stop("opt$ref1 is NULL") else opt$ref1

pokaz('References:', ref0, ref1, file=file.log.main, echo=echo.main)

# ***********************************************************************
# ---- Combinations of chromosomes query-base to create the alignments ----

pattern <- paste0("^", aln.type.in, "[0-9]+_[0-9]+_.*\\.h5$")
combo_files <- list.files(path = path.features.msa, pattern = pattern, full.names = F)
combo_files <- combo_files[grep(paste(ref1, ref0, sep = "|"), combo_files)]

extract_xy <- function(filename) {
  parts <- strsplit(filename, "_")[[1]]
  x <- parts[2]
  y <- parts[3]
  
  if(x != y) return(NA)  # CHANGE IN FUTURE
  return(paste(x, y, sep = '_'))
}

pref.combinations <- unique(sapply(combo_files, extract_xy))

if (any(is.na(pref.combinations))) pokazAttention('Alignments will only be processed in chromosome-to-chromosome mode, i.e. chromosome 1 with chromosome 1, chromosome 2 with chromosome 2, and so on.',
                                                          file=file.log.main, echo=echo.main)
pref.combinations <- pref.combinations[!is.na(pref.combinations)]  # THIS IS THE FITURE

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
  file.comb0 <- file.path(path.features.msa, paste0(aln.type.in, s.comb, "_", ref0, ".h5"))
  file.comb1 <- file.path(path.features.msa, paste0(aln.type.in, s.comb, "_", ref1, ".h5"))

  # Combined file. If it exists, then use it for the growing correspondence
  file.res   <- file.path(path.inter.msa, paste0(aln.type.out, s.comb, ".h5"))
  if(file.exists(file.res)){
    if(v.idx.trust %in% h5ls(file.res)$name) {
      file.comb0 = file.res
    } else {
      # Unfinished first pair: the file is rebuilt, so its markers are void
      file.remove(file.res)
      done.set = done.set[!startsWith(done.set, paste0(s.comb.id, '_'))]
    }
  }

  pokaz("Files", file.comb0, file.comb1, file=file.log.loop, echo=echo.loop)

  if(!file.exists(file.res)){
    h5createFile(file.res)
    h5createGroup(file.res, gr.accs.e)
  }

  pokaz(file.comb0, file=file.log.loop, echo=echo.loop)
  pokaz(file.comb1, file=file.log.loop, echo=echo.loop)

  # Get the corresponsing function between two references: ref0 -> ref1
  # f01: segments over ref0 positions (a) with the signed ref1 position (b)
  # at their first position; along a segment both grow by 1
  len.aln = h5AccLen(file.comb0, ref0)
  h5PanLenSet(file.res, len.aln)

  ivl.ref0 = h5IvlRead(file.comb0, ref0)
  ivl.ref1 = h5IvlRead(file.comb0, ref1)
  x = rangesOverlap(as.numeric(ivl.ref0$pan.beg), ivlPanEnd(ivl.ref0),
                    as.numeric(ivl.ref1$pan.beg), ivlPanEnd(ivl.ref1))
  f01 = data.frame(a.beg = ivlVBeg(ivl.ref0)[x$i.q] + (x$beg - ivl.ref0$pan.beg[x$i.q]),
                   b.beg = ivlVBeg(ivl.ref1)[x$i.t] + (x$beg - ivl.ref1$pan.beg[x$i.t]),
                   len = x$end - x$beg + 1)
  f01 = f01[order(f01$a.beg),,drop=F]
  if(any(f01$a.beg <= 0)) stop('Reference positions should be positive')
  r.f01 = rangesMerge(f01$a.beg, f01$a.beg + f01$len - 1)
  rmSafe(ivl.ref0)
  rmSafe(ivl.ref1)
  rmSafe(x)

  # Get accessions to combine
  groups0 = h5ls(file.comb0)
  groups1 = h5ls(file.comb1)

  accessions = intersect(groups0$name[groups0$group == gr.accs.b],
                         groups1$name[groups1$group == gr.accs.b])  # full name of accessions
  accessions = intersect(accessions, accessions.specified)

  pokaz('Number of accessions', length(accessions), file=file.log.loop, echo=echo.loop)
  for(acc in accessions){

    # ---- Checkpoint: skip accessions already written for this combination ----
    acc.id <- paste0(s.comb.id, '_', acc)
    if(acc.id %in% done.set){
      pokaz('Accession already done, skip:', acc, file=file.log.loop, echo=echo.loop)
      next
    }

    # --- --- --- --- --- --- --- --- --- --- ---
    pokaz('Accession', acc, file=file.log.loop, echo=echo.loop)
    s = paste0('/',gr.accs.e, acc)

    # Data from the main reference
    ivl0 = h5IvlRead(file.comb0, acc)
    ivl1 = h5IvlRead(file.comb1, acc)

    # Values from the second reference, through f01 (b < 0 - opposite direction)
    pieces1 = ivlPull(ivl1, f01$a.beg, f01$len, abs(f01$b.beg), sign(f01$b.beg))
    # Values from the main reference in the same positions
    pieces0 = ivlRestrict(ivl0, r.f01)
    # Keep only positions where both references agree
    pieces.same = piecesEqual(pieces0[,c('pan.beg', 'len', 'v.beg')], pieces1)

    ivl.final = ivlCut(ivl0, r.f01, blocks = FALSE)
    ivl.final = ivlFromPieces(c(ivl.final$pan.beg, pieces.same$pan.beg),
                              c(ivl.final$len, pieces.same$len),
                              c(ivlVBeg(ivl.final), pieces.same$v.beg), blocks = FALSE)

    n.dup = nrow(ivlDupRanges(ivl.final, signed = TRUE))
    if(n.dup > 0){
      ivl.final = ivlRemoveDup(ivl.final, signed = TRUE, blocks = FALSE)
      pokaz('Number of duplicated ranges', n.dup, file=file.log.loop, echo=echo.loop)
    }
    ivl.final = ivlNormalize(ivl.final)

    pokaz('Number of saved intervals', nrow(ivl.final), file=file.log.loop, echo=echo.loop)

    # Write into file (idempotent)
    h5IvlWrite(file.res, acc, ivl.final, len.aln)

    # ---- Checkpoint marker: accession fully written ----
    markDone(acc.id, file=file.log.loop, echo=echo.loop)

  }

  # ---- Update Idx trust (accumulator: run exactly once, guarded by its own marker) ----
  # Unlike per-accession writes, this increments a counter and is NOT idempotent, so a
  # dedicated checkpoint marker prevents double-counting if a resume re-enters here.
  trust.id <- paste0(s.comb.id, '_trust')
  if(!(trust.id %in% done.set)){
    if(v.idx.trust %in% h5ls(file.res)$name) {
      idx.trust = h5CntRead(file.res, v.idx.trust)
    } else {
      idx.trust = data.frame(beg = numeric(0), end = numeric(0), cnt = numeric(0))
    }
    idx.trust = cntAddRanges(idx.trust, r.f01)
    h5CntWrite(file.res, v.idx.trust, idx.trust, len.aln)

    markDone(trust.id, file=file.log.loop, echo=echo.loop)
  }

  H5close()

  # ---- Checkpoint marker: combination fully processed ----
  markDone(s.comb.id, file=file.log.loop, echo=echo.loop)

  gc()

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

# stop('TEST')

# ***********************************************************************
# ---- Manual testing ----



