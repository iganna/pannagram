suppressMessages({
  library(foreach)
  library(doParallel)
  library(optparse)
  library(crayon)
  library(rhdf5)
  library(pannagram)
})

# source(system.file("utils/utils.R", package = "pannagram"))
source(system.file("pangen/comb_func.R", package = "pannagram"))

# ***********************************************************************
# ---- Command line arguments ----

args = commandArgs(trailingOnly=TRUE)

option_list <- list(
  make_option("--path.features.msa", type = "character", default = NULL, help = "Path to msa directory (features)"),
  make_option("--path.inter.msa",    type = "character", default = NULL, help = "Path to msa directory (internal)"),
  make_option("--path.chromosomes",  type = "character", default = NULL, help = "Path to directory with chromosomes"),
  make_option("--path.inter.synteny",type = "character", default = NULL, help = "Path to directory with loci between synteny blocks"),
  
  make_option("--max.len.gap",       type = "integer",   default = NULL, help = "Max length of the gap"),
  
  make_option("--cores",             type = "integer",   default = 1,    help = "Number of cores to use for parallel processing"),
  make_option("--path.log",          type = "character", default = NULL, help = "Path for log files"),
  make_option("--log.level",         type = "character", default = NULL, help = "Level of log to be shown on the screen")
)

opt_parser = OptionParser(option_list=option_list)
opt = parse_args(opt_parser, args = args)

#TODO: SHOULD BE PARAMATERS
# len.large = 40000
len.short = 50
n.flank = 30
# len.large.mafft retired: a single size threshold (len.large / max.len.gap = 25000)
# is applied upstream in comb_04; everything reaching here that is not 'short' is 'long'.

s.flank.beg = nt2seq(rep('A', n.flank))
s.flank.end = nt2seq(rep('T', n.flank))


# ***********************************************************************
# ---- Logging ----
source(system.file("utils/chunk_logging.R", package = "pannagram")) # a common code for all R logging

# ---- HDF5 ----
source(system.file("utils/chunk_hdf5.R", package = "pannagram")) # a common code for variables in hdf5-files

aln.type.in = aln.type.clean
aln.type.in = paste0(aln.type.in, '_')

# ***********************************************************************
# ---- Values of parameters ----

# Max len gap
if (is.null(opt$max.len.gap)) {
  stop("Error: max.len.gap is NULL")
} else {
  len.large <- opt$max.len.gap
}

# Number of cores for parallel processing
num.cores = opt$cores
if(is.null(num.cores)) stop('Wrong number of cores: NULL')
pokaz('Number of cores', num.cores, file=file.log.main, echo=echo.main)
if(num.cores > 1){
  myCluster <- makeCluster(num.cores, type = "PSOCK") 
  registerDoParallel(myCluster) 
}

# Path with the MSA output (features)
path.features.msa <- opt$path.features.msa
path.inter.msa <- opt$path.inter.msa

if (is.null(path.features.msa) || is.null(path.inter.msa)) {
  stop("Error: both --path.features.msa and --path.inter.msa must be provided")
}

if (!dir.exists(path.features.msa)) stop('Features MSA directory doesn???t exist')
if (!dir.exists(path.inter.msa)) stop('Internal MSA directory doesn???t exist')

# Path to chromosomes
if (!is.null(opt$path.chromosomes)) path.chromosomes <- opt$path.chromosomes

# Path to mafft input
if (!is.null(opt$path.inter.synteny)) path.inter.synteny <- opt$path.inter.synteny

# ***************************************************************************
# ---- Combinations of chromosomes query-base to create the alignments ----

s.pattern <- paste0("^", aln.type.in, ".*")
files <- list.files(path = path.features.msa, pattern = s.pattern, full.names = FALSE)
pref.combinations = gsub(aln.type.in, "", files)
pref.combinations <- sub("\\.h5$", "", pref.combinations)

if(length(pref.combinations) == 0) {
  stop('No files with the ref-based alignments are found')
}

pokaz('Combinations', pref.combinations, file=file.log.main, echo=echo.main)


# ***************************************************************************
# ---- Functions ----
getSeqsByIdx <- function(idx, v.beg, v.end, acc, genome) {
  
  df <- data.frame(
    idx = idx,
    p1 = v.beg[idx, acc],
    p2 = v.end[idx, acc]
  )
  
  if (any(sign(df$p1) * sign(df$p2) < 0)) {
    stop("Error: beg and end positions have different sign")
  }
  
  df$strand <- c("+", "-", "")[
    (df$p1 == 0 | df$p2 == 0) * 2 +
      (df$p1 < 0 | df$p2 < 0) + 1
  ]
  
  df$p1.own <- 0
  df$p2.own <- 0
  
  ## Positive strand
  idx.pos <- df$strand == "+"
  df$p1[idx.pos] <- df$p1[idx.pos] + 1
  df$p2[idx.pos] <- df$p2[idx.pos] - 1
  df$p1.own[idx.pos] <- df$p1[idx.pos]
  df$p2.own[idx.pos] <- df$p2[idx.pos]
  
  ## Negative strand
  idx.neg <- df$strand == "-"
  tmp <- df$p1[idx.neg]
  df$p1[idx.neg] <- -df$p2[idx.neg] + 1
  df$p2[idx.neg] <- -tmp - 1
  df$p1.own[idx.neg] <- -df$p2[idx.neg]
  df$p2.own[idx.neg] <- -df$p1[idx.neg]
  
  df$len <- df$p2 - df$p1 + 1
  df$len[df$strand == ""] <- 0
  
  # Force both FALSE/TRUE columns so groups where every len != 0 (no gaps)
  # don't collapse the table to a single column -> check.table[, 2] out of bounds.
  check.table <- table(df$strand, factor(df$len != 0, levels = c(FALSE, TRUE)))
  if (sum(check.table[, 1] * check.table[, 2]) != 0) {
    stop("Check table did not pass")
  }
  
  # Vectorised substring over the single genome string (byte-identical to the
  # per-row mapply(substr, ...) but avoids one R call per break).
  seqs <- substring(genome, df$p1, df$p2)
  names(seqs) <- NULL

  if (sum(seqs[df$strand == ""] != "") > 0) {
    stop("Check empty strings did not pass")
  }

  # save(list = c("seqs", "idx.neg"), file = "tmp_workspace1.RData")

  ## Reverse complement (vectorised): complement + IUPAC/case normalisation via a
  ## single chartr() over the whole vector, then reverse each string. Byte-identical
  ## to the per-sequence revCompl() (which upper-cases, maps X->N and U->A).
  if (any(idx.neg)) {
    rc <- chartr(
      "ACGTRYSWKMBDHVNXUacgtryswkmbdhvnxu",
      "TGCAYRSWMKVHDBNNATGCAYRSWMKVHDBNNA",
      seqs[idx.neg]
    )
    seqs[idx.neg] <- stringi::stri_reverse(rc)
  }
  
  return(list(df = df, 
              seqs = seqs))
}


# ***********************************************************************
# ---- MAIN program body ----

# Rebuild the set of completed combinations from all worker logs (any core count)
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
  
  # Load variables from the previous step
  file.ws = paste0(path.inter.msa, 'breaks_ws_', s.comb, '.RData')
  load(file.ws)
  
  # Define breaks type
  # Single size threshold: oversized insertions (> len.large) were already deferred
  # to extra in comb_04 (in.anal filter + residual single->extra), so here everything
  # non-short is 'long'. No separate len.large.mafft cap and no 'extra' type anymore.
  breaks$type = rep('', nrow(breaks))
  breaks$type[(breaks$single == 1) & ((breaks$idx.end - breaks$idx.beg - 1) == 0)] = 'single'
  breaks$type[(breaks$single != 1) & (breaks$len.acc <= len.short)] = 'short'
  breaks$type[(breaks$single != 1) & (breaks$len.acc > len.short)] = 'long'
  
  # TODO: weak place, there sould not be any breaks$type == ''
  breaks$type[breaks$type == ''] = '-'
  if(sum(breaks$type == '') != 0) stop('Not all of the breaks are classifyed')
  
  # Define indexes for short and singletons
  idx.singl = which(breaks$type == 'single')
  idx.short = which(breaks$type == 'short')
  
  # Define indexes for long sequences ('extra' type retired -> deferred in comb_04)
  idx.large = which(breaks$type == 'long')

  pokaz('Number of singl/short/long',
        length(idx.singl),
        length(idx.short),
        length(idx.large), file=file.log.loop, echo=echo.loop)

  breaks$id.annot = rep(0, nrow(breaks))
  breaks$id.annot[idx.singl] = seq_along(idx.singl)
  breaks$id.annot[idx.short] = seq_along(idx.short)
  breaks$id.annot[idx.large] = seq_along(idx.large)
  
  # ----
  
  # IMPORTANT: THERE ARE SOME BREAKS WITH LOOK LIKE SINGLETONS < BUT THEY ARE NOT
  # if(sum(length(idx.singl) +
  #        length(idx.short) +
  #        length(idx.large) +
  #        length(idx.extra)) != nrow(breaks)) {
  #   save(list = ls(), file = "tmp_wrong_Chrckpoint7.RData")
  #   stop('Chrckpoint7')
  # } 
  
  # Save breaks
  file.breaks.merged = paste0(path.inter.msa, 'breaks_annotated_', s.comb,'.rds')
  saveRDS(breaks, file.breaks.merged)
  
  ## ---- Save singletons ----
  saveRDS(list(pos.beg = v.beg[idx.singl,,drop=FALSE],
               pos.end = v.end[idx.singl,,drop=FALSE],
               ref.pos = data.frame(beg = breaks$idx.beg[idx.singl],
                                    end = breaks$idx.end[idx.singl]) ), 
          paste0(path.inter.msa, 'singletons_',s.comb,'.rds'), compress = F)
  
  ## ---- Save SHORT LONG EXTRA ----
  idx.list <- list(
    short = idx.short,
    large = idx.large
  )
  
  for(acc in accessions){
    pokaz(acc, file=file.log.loop, echo=echo.loop)
    file.chromosome = paste(path.chromosomes, 
                            acc, 
                            '_chr', q.chr, '.fasta', sep = '')
    if(!file.exists(file.chromosome)){
      pokaz('File', file.chromosome, 'does not exist')
      stop()
    }
    genome = readFasta(file.chromosome)
    
    for (type in names(idx.list)) {
      pokaz(type, file=file.log.loop, echo=echo.loop)
      
      idx.save <- idx.list[[type]]
      
      if(length(idx.save) == 0) next
      
      res <- getSeqsByIdx(idx.save, v.beg, v.end, acc, genome)
      df.save   <- res$df
      seqs.save <- res$seqs
      
      if (any(df.save$len != nchar(seqs.save))) stop("No match in sequence length")
      
      if (type != "short") {
        seqs.save <- paste0(s.flank.beg, seqs.save, s.flank.end)
        seqs.save[df.save$len == 0] <- ""
      }
      
      file.seqs <- paste0(path.inter.synteny, acc, "_", type, "_", s.comb, ".txt")
      file.df   <- paste0(path.inter.synteny, acc, "_", type, "_", s.comb, "_df.rds")
      
      
      # save(list = c("res", "acc", "seqs.save", "file.seqs"), file = "tmp_workspace.RData")
      
      # writeLines(c(acc, seqs.save), file.seqs)
      writeLines(seqs.save, file.seqs)
      saveRDS(df.save, file.df)
      
      rm(res, df.save, seqs.save)
    }
    
    rmSafe(genome)
  }
  
  # ---- Checkpoint marker: combination fully processed ----
  markDone(s.comb.id, file=file.log.loop, echo=echo.loop)
}

if(num.cores > 1){
  stopCluster(myCluster)
}

