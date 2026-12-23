# Get SV positions, GFF files, dencity files and consensys sequences
# Find SVs and create GFF file

suppressMessages({ library(Biostrings)
  library(rhdf5)
  library(foreach)
  library(doParallel)
  library(optparse)
  library(pannagram)
  library(crayon)
})

# ***********************************************************************
# ---- Alignment types ----

source(system.file("utils/chunk_hdf5.R", package = "pannagram")) 
source(system.file("utils/interval_func.R", package = "pannagram")) # interval codec + hdf5 layer

# ***********************************************************************
args = commandArgs(trailingOnly=TRUE)

option_list = list(
  make_option(c("--ref"),  type = "character", default = NULL, help = "prefix of the reference file"),
  make_option(c("--aln.type"),  type = "character", default = aln.type.msa, help = "type of alignment ('pan', 'ref', etc.)"),
  make_option("--path.features.msa", type = "character", default = NULL, help = "Path to msa dir (features)"),
  make_option("--path.seq", type = "character", default = NULL, help = "Path to seq dir"),
  make_option("--path.sv", type = "character", default = NULL, help = "Path to sv dir"),
  make_option("--path.gff", type = "character", default = NULL, help = "Path to gff dir"),
  make_option(c("--acc.anal"),  type = "character", default = NULL, help = "files with accessions to analyze"),
  make_option(c("--stat.only"), type = "character", default = NULL, help = "files with accessions to analyze"),
  make_option("--cutoff", type = "numeric", default = 0.9, help = "Frequency cutoff"),
  make_option("--min.len", type = "integer", default = 15, help = ""),
  make_option("--big.len", type = "integer", default = 50, help = ""),
  make_option("--max.len", type = "integer", default = 30000, help = ""),
  make_option("--giant.len", type = "integer", default = 0, help = "Upper bound for giant SVs (>= max.len); 0 - do not save"),
  make_option("--cores",             type = "integer",   default = 1,            help = "number of cores to use for parallel processing"),
  make_option("--path.log",         type = "character", default = NULL, help = "Path for log files"),
  make_option("--log.level", type = "character", default = NULL, help = "Level of log to be shown on the screen")
);

opt_parser = OptionParser(option_list=option_list);
opt = parse_args(opt_parser, args = args);


# ***********************************************************************
# ---- Logging ----

source(system.file("utils/chunk_logging.R", package = "pannagram")) # a common code for all R logging

path.log <- opt$path.log
if (!is.null(path.log) & !is.null(log.level)) {
  if (!dir.exists(path.log)){
    dir.create(path.log)
  }
}

# ***********************************************************************
# ---- Modes ----

# If only the statistics is needed
if (!is.null(opt$stat.only)) {
  flag.stat.only = T
} else {
  flag.stat.only = F
}

# Accessions to analyse
acc.anal <- opt$acc.anal
if(is.null(acc.anal) || acc.anal == 'NULL') acc.anal = NULL
if(!is.null(acc.anal)){
  if (!file.exists(acc.anal)) {
    acc.anal = NULL
    pokazAttention('File', acc.anal, 'does NOT exists, so no accession filtration is applied.', file=file.log.main)
  } else {
    tmp = read.table(acc.anal, stringsAsFactors = F, colClasses = 'character', quote = "", comment.char = "")
    acc.anal = tmp[,1]
  }
}

accessions = acc.anal
# pokaz('Accessions', acc.anal)

# ***********************************************************************
# ---- Paths ----
path.features.msa <- opt$path.features.msa
if(!dir.exists(path.features.msa)) stop(paste0('No Consensus directory found!', path.features.msa))

path.seq <- opt$path.seq
if(!dir.exists(path.seq)) stop(paste0('No Consensus directory found!', path.seq))

path.sv <- opt$path.sv
if(!dir.exists(path.sv)) stop(paste0('No SV directory found!', path.features.msa))

path.gff <- opt$path.gff
if(!dir.exists(path.gff)) stop(paste0('No GFF directory found!', path.features.msa))

# ***********************************************************************
# ---- Variables ----

num.cores <- opt$cores 
pokaz('Number of cores', num.cores, file=file.log.main, echo=echo.main)


cutoff <- opt$cutoff
min.len <- opt$min.len
big.len <- opt$big.len
max.len <- opt$max.len
giant.len <- opt$giant.len
if((giant.len > 0) && (giant.len <= max.len)) stop(paste0('giant.len should be larger than max.len = ', max.len))

# ***********************************************************************
# ---- Combinations of chromosomes query-base to create the alignments ----

# Alignment prefix
if (!is.null(opt$aln.type)) {
  aln.type = opt$aln.type
} else {
  aln.type = aln.type.msa
}

# Reference genome
ref.name <- opt$ref
if(is.null(ref.name) || ref.name == "NULL") ref.name <- ''

# Common code for aln.pref, ref.suffix and s.combinations
source(system.file("utils/chunk_combinations.R", package = "pannagram")) 

# ***********************************************************************
# ---- Positions of SVs ----

sv.pos.list <- list()
sv.beg.list <- list()
sv.end.list <- list()

# Rebuild the set of completed items from all worker logs (any core count)
done.set <- getDoneSet(path.log)
assign('.worker.id', 1, envir = .GlobalEnv)   # main-process markers -> core_1.log
file.core.main <- initLoopLog(path.log)

for(s.comb in s.combinations){

  # Sidecar result files double as the checkpoint payload (read back on resume)
  file.sv.pos.rds = paste0(path.log, 'sv.pos_', s.comb, ref.suff, seq.suff, '.rds')
  file.sv.beg.rds = paste0(path.log, 'sv.beg_', s.comb, ref.suff, seq.suff, '.rds')
  file.sv.end.rds = paste0(path.log, 'sv.end_', s.comb, ref.suff, seq.suff, '.rds')

  # ---- Checkpoint: skip combinations already fully computed ----
  # seq.suff carries the alignment type ('' for 'pan', '_extra1' and so on). Without it
  # the checkpoint of a run over one alignment matches a run over another: a -aln_type
  # extra1 run found 660 markers left by the September 'pan' run, skipped every
  # combination and reproduced the pan SVs byte for byte while reporting success.
  comb.id = paste0(s.comb, ref.suff, seq.suff)
  if(comb.id %in% done.set){

    pokaz('Reading beg-end', s.comb, file=file.log.main, echo=echo.loop)
    sv.pos = readRDS(file.sv.pos.rds)
    sv.beg = readRDS(file.sv.beg.rds)
    sv.end = readRDS(file.sv.end.rds)
    
    k <- length(sv.pos.list) + 1
    sv.pos.list[[k]] <- sv.pos
    sv.beg.list[[k]] <- sv.beg
    sv.end.list[[k]] <- sv.end
    next
  } 
  
  
  q.chr = strsplit(s.comb, '_')[[1]][1]
  r.chr = strsplit(s.comb, '_')[[1]][2]
  if(q.chr != r.chr) {
    pokazAttention('Alignment of query chromosome', q.chr, 
                   'to the reference chromosome', r.chr, 'will be skipped.',
                   'For SV calling, only matching chromosome IDs are allowed.', file=file.log.main)
    next
  }
  
  pokaz('Run for combination', s.comb, "...", file=file.log.main, echo=echo.loop)
  
  # Get file for the combination
  file.comb = paste0(path.features.msa, aln.pref, s.comb, ref.suff,'.h5')
  if(!file.exists(file.comb)) stop('Alignment file does not exist')
  # pokaz('Alignment file', file.comb)
  
  # Get accessions
  groups = h5ls(file.comb)
  accessions = groups$name[groups$group == gr.accs.b]
  
  # If the set of accessions to analyze has been provided, then focus only on them.
  if(!is.null(acc.anal)){
    accessions = intersect(accessions, acc.anal)
    if(length(setdiff(acc.anal, accessions)) > 0) {
      pokazAttention('Not all the accessions of interest are in the Alignment.', file=file.log.main) 
    }
  }
  
  n.acc = length(accessions)
  
  pokaz('Combine SV info from accessions...', file=file.log.main, echo=echo.loop)
  
  # sv.cover = 0
  # for(acc in accessions){
  
  file.sv.cover = paste0(path.log, 'sv_cover_',s.comb, ref.suff, seq.suff, '.rds')

  cover.id = paste0(s.comb, ref.suff, seq.suff, '_cover')
  if(cover.id %in% done.set){
    sv.cover = readRDS(file.sv.cover)
  } else {

    myCluster <- parallel::makeCluster(num.cores, type = "PSOCK")
    doParallel::registerDoParallel(myCluster)
    parallel::clusterEvalQ(myCluster, source(system.file("utils/interval_func.R", package = "pannagram")))

    # Assign a stable worker id (1..N) to each worker -> bounded, reused file names
    parallel::clusterApply(myCluster, seq_len(num.cores),
                           function(i) assign('.worker.id', i, envir = .GlobalEnv))

    foreach::foreach(
      acc = accessions,
      .inorder = FALSE,
      .packages = c("rhdf5", "pannagram")
    ) %dopar% {

      # ---- Checkpoint: skip accessions already processed for this combination ----
      item.id = paste0(acc, '_', s.comb, ref.suff, seq.suff)
      file.loop.save = paste0(path.log, acc, '_', s.comb, ref.suff, seq.suff, '.rds')

      if(item.id %in% done.set){
        return(NULL)
      }

      # One log file per worker (bounded number of files); also the checkpoint ledger
      file.log.loop = initLoopLog(path.log)

      ivl <- h5IvlRead(file.comb, acc)
      len.pan <- h5AccLen(file.comb, acc)
      
      pokaz('Find gaps...', file=file.log.main, echo=echo.loop)
      
      # Gaps: the complement of intervals
      sv.acc <- rangesComplement(ivl$pan.beg, ivlPanEnd(ivl), 1, len.pan)
      # No gaps, or the accession is not aligned on the chromosome at all
      if ((nrow(sv.acc) == 0) || (nrow(ivl) == 0)) {
        out <- sv.acc[0,]
        rhdf5::H5close()
        
        saveRDS(out, file.loop.save)
        markDone(item.id, file=file.log.loop, echo=F)
        return(NULL)
      }
      out <- sv.acc
      
      if (sv.acc$beg[1] == 1) sv.acc <- sv.acc[-1, , drop = FALSE]
      if ((nrow(sv.acc) > 0) && (sv.acc$end[nrow(sv.acc)] == len.pan)) sv.acc <- sv.acc[-nrow(sv.acc), , drop = FALSE]
      
      pokaz('Exclude gaps around inversions...', file=file.log.main, echo=echo.loop)
      
      # Signed ranks of flanking values, as rank(abs(v)) * sign(v) over the whole
      # vector: zeros are ranked first, so n.zero is added to every non-zero rank
      if (nrow(sv.acc) > 0) {
        n.zero <- len.pan - sum(ivl$len)
        v.prev <- ivlAccAt(ivl, sv.acc$beg - 1)
        v.next <- ivlAccAt(ivl, sv.acc$end + 1)
        r.prev <- (n.zero + ivlRank(ivl, v.prev)) * sign(v.prev)
        r.next <- (n.zero + ivlRank(ivl, v.next)) * sign(v.next)
        
        idx.bad <- which((r.next - r.prev) != 1)
        if (length(idx.bad) > 0) {
          out <- rangesCut(out, sv.acc[idx.bad,])
        }
      }
      
      # Close HDF5 handles inside worker
      rhdf5::H5close()
      
      saveRDS(out, file.loop.save)
      markDone(item.id, file=file.log.loop, echo=F)

      suppressWarnings(rm(ivl, out, sv.acc, idx.bad, v.prev, v.next, r.prev, r.next))
      gc()
      
      return(NULL)
    }
    
    parallel::stopCluster(myCluster)
    
    # Combine sv.cover after the parallel: ranges with a gap in at least one accession
    sv.cover <- data.frame(beg = numeric(0), end = numeric(0))
    for (acc in accessions) {
      file.loop.save = paste0(path.log, acc, '_', s.comb, ref.suff, seq.suff, '.rds')
      
      if (!file.exists(file.loop.save)){
        stop('Problem')
      }
      
      x <- readRDS(file.loop.save)
      sv.cover <- rangesMerge(c(sv.cover$beg, x$beg), c(sv.cover$end, x$end))
    }
    
    saveRDS(sv.cover, file.sv.cover)
    markDone(cover.id, file=file.core.main)
  }
  
  
  # SV groups
  pokaz('Create SV groups...', file=file.log.main, echo=echo.loop)
  
  sv.pos = sv.cover
  if(nrow(sv.pos) == 0){
    pokazAttention('SVs were not generaed, and IT IS OK!', file=file.log.main, echo=echo.loop)
    next
  } 
  sv.pos$len = abs(sv.pos$beg - sv.pos$end) + 1 # do not change
  sv.pos$beg = sv.pos$beg - 1
  sv.pos$end = sv.pos$end + 1
  # An SV at the alignment edge has no flank there: beg = 0 or end = len.pan + 1
  len.pan = h5AccLen(file.comb, accessions[1])
  
  n.sv = nrow(sv.pos)
  n.acc = length(accessions)
  
  sv.beg <- matrix(0, nrow = n.sv, ncol = n.acc,
    dimnames = list(NULL, accessions)
  )
  
  sv.end <- matrix(0, nrow = n.sv, ncol = n.acc,
    dimnames = list(NULL, accessions)
  )
  
  # The same code as above but paralleled
  # pokaz('Parallel starts')
  myCluster <- parallel::makeCluster(num.cores, type = "PSOCK")
  doParallel::registerDoParallel(myCluster)
  parallel::clusterEvalQ(myCluster, source(system.file("utils/interval_func.R", package = "pannagram")))
  
  res <- foreach(acc = accessions, 
                 .packages = "rhdf5"
                 ) %dopar% {
    
    ivl <- h5IvlRead(file.comb, acc)
    
    list(
      acc = acc,
      beg = ivlAccAt(ivl, pmax(sv.pos$beg, 1)),
      end = ivlAccAt(ivl, pmin(sv.pos$end, len.pan))
    )
  }
  parallel::stopCluster(myCluster)
  
  # Combine results together
  # pokaz('Combine results together after parallel')
  accs <- vapply(res, `[[`, "", "acc")
  # sv.beg <- do.call(cbind, lapply(res, `[[`, "beg"))
  # sv.end <- do.call(cbind, lapply(res, `[[`, "end"))
  # colnames(sv.beg) <- accs
  # colnames(sv.end) <- accs
  
  
  n.acc <- length(res)
  n.sv  <- length(res[[1]]$beg)
  sv.beg <- matrix(0, n.sv, n.acc, dimnames = list(NULL, accs))
  sv.end <- matrix(0, n.sv, n.acc, dimnames = list(NULL, accs))
  for (i in seq_len(n.acc)) {
    sv.beg[, i] <- res[[i]]$beg
    sv.end[, i] <- res[[i]]$end
  }
  
  
  # save(list = ls(), file = "tmp_workspace_sv.RData")
  
  # Check ranks
  pokaz('Check ranks...', file=file.log.main, echo=echo.loop)
  
  for(acc in accessions){
    acc.r = c(sv.beg[,acc] + 0.1, sv.end[,acc] - 0.1)
    acc.r = rank(abs(acc.r)) * sign(acc.r)
    acc.r = matrix(acc.r, ncol = 2)
    
    d = acc.r[,2] - acc.r[,1]
    idx = which(d != 1)
    if(length(idx) > 0){
      sv.beg[idx, acc] = 0
      sv.end[idx, acc] = 0
    }
  }
  
  
  # Clean up mismatches
  for(acc in accessions){
    sv.beg[sv.end[,acc] == 0, acc] = 0
    sv.end[sv.beg[,acc] == 0, acc] = 0
    
    idx = which(sign(sv.beg[, acc]) * sign(sv.end[,acc]) < 0)
    if(length(idx) > 0){
      sv.beg[idx, acc] = 0
      sv.end[idx, acc] = 0
    }
  }
  
  # Clean up empty
  # pokaz('Clean up empty...')
  
  sv.na = (rowSums(sv.beg) == 0) | (rowSums(sv.end) == 0)
  sv.pos = sv.pos[!sv.na,, drop = F]
  sv.beg = sv.beg[!sv.na,, drop = F]
  sv.end = sv.end[!sv.na,, drop = F]
  
  # No flank at the alignment edge: shift from the own position to the virtual flank
  idx = which(sv.pos$beg == 0)
  if(length(idx) > 0) sv.beg[idx,] = sv.beg[idx,] - (sv.beg[idx,] != 0)
  idx = which(sv.pos$end > len.pan)
  if(length(idx) > 0) sv.end[idx,] = sv.end[idx,] + (sv.end[idx,] != 0)
  
  # Calculate lengths
  sv.len.acc = abs(sv.beg - sv.end) - 1  # do not change
  colnames(sv.len.acc) = accessions
  
  
  # Remove those, which length in more that the length of SV
  idx = rowMax(sv.len.acc) <= sv.pos$len
  sv.pos = sv.pos[idx,, drop = F]
  sv.beg = sv.beg[idx,, drop = F]
  sv.end = sv.end[idx,, drop = F]
  sv.len.acc = sv.len.acc[idx,, drop = F]
  
  if(nrow(sv.pos) == 0){
    pokazAttention('SVs were not generaed, and IT IS OK!', file=file.log.main, echo=echo.loop)
    next
  }
  
  # Calculate frequencies
  pokaz('Calculate frequencies..', file=file.log.main, echo=echo.loop)
  sv.pos$freq.min = 0
  sv.pos$freq.max = 0
  for(i.col in 1:n.acc){
    sv.pos$freq.min = sv.pos$freq.min + 1*((sv.len.acc[,i.col] <= (1-cutoff) * sv.pos$len) & (!is.na(sv.len.acc[,i.col])))
    sv.pos$freq.max = sv.pos$freq.max + 1*((sv.len.acc[,i.col] >= cutoff * sv.pos$len) & (!is.na(sv.len.acc[,i.col])))
  }
  
  sv.pos$freq.sum = sv.pos$freq.min + sv.pos$freq.max 
  sv.pos$single = (sv.pos$freq.sum == n.acc) * 1
  sv.pos = cbind(sv.pos, sv.len.acc[,1:n.acc, drop = F])
  
  # save(list = ls(), file = "tmp_workspace_sv.RData")
  
  # Clean up
  pokaz('Additional Clean up..', file=file.log.main, echo=echo.loop)
  idx = !((sv.pos$freq.min == 0) & (sv.pos$freq.sum == n.acc))
  sv.pos = sv.pos[idx,, drop = F]
  sv.beg = sv.beg[idx,, drop = F]
  sv.end = sv.end[idx,, drop = F]
  sv.len.acc = sv.len.acc[idx,, drop = F]
  
  idx = !((sv.pos$freq.max == 0) & (sv.pos$freq.sum == n.acc))
  sv.pos = sv.pos[idx,, drop = F]
  sv.beg = sv.beg[idx,, drop = F]
  sv.end = sv.end[idx,, drop = F]
  sv.len.acc = sv.len.acc[idx,, drop = F]
  
  if(sum((sv.pos$freq.min == 0) & (sv.pos$freq.sum == n.acc)) > 0) stop('WRONG1')
  if(sum((sv.pos$freq.max == 0) & (sv.pos$freq.sum == n.acc)) > 0) stop('WRONG2')
  
  if (nrow(sv.pos) == 0) next

  s.gr.len <- nchar(as.character(nrow(sv.pos)))
  i.chr = strsplit(s.comb, '_')[[1]][1]
  gr = paste('SVgr', i.chr, 'id', sprintf("%0*d", s.gr.len, seq_len(nrow(sv.pos))), sep = '_')
  sv.pos = cbind(gr, sv.pos)
  sv.beg = cbind(gr, as.data.frame(sv.beg))
  sv.end = cbind(gr, as.data.frame(sv.end))
  sv.pos$chr = i.chr
  sv.beg$chr = i.chr
  sv.end$chr = i.chr
  
  # sv.pos.all = rbind(sv.pos.all, sv.pos)
  # sv.beg.all = rbind(sv.beg.all, sv.beg)
  # sv.end.all = rbind(sv.end.all, sv.end)
  
  # Save posisiotns
  saveRDS(sv.pos, file.sv.pos.rds)
  saveRDS(sv.beg, file.sv.beg.rds)
  saveRDS(sv.end, file.sv.end.rds)

  # ---- Checkpoint marker: combination fully processed ----
  markDone(comb.id, file=file.core.main)
  
  k <- length(sv.pos.list) + 1
  sv.pos.list[[k]] <- sv.pos
  sv.beg.list[[k]] <- sv.beg
  sv.end.list[[k]] <- sv.end
  
  H5close()
  gc()
  
}

if(length(sv.pos.list) == 0){
  pokazAttention('No SVs were found in any combination, SV files will not be generated.', file=file.log.main)
  quit(save = "no")
}

sv.pos.all <- do.call(rbind, sv.pos.list)
sv.beg.all <- do.call(rbind, sv.beg.list)
sv.end.all <- do.call(rbind, sv.end.list)

# Accessions from the data (on resume, the loop may not set them)
accessions = setdiff(colnames(sv.beg.all), c('gr', 'chr'))

sv.pos.all$name = paste0(sv.pos.all$gr, '|', sv.pos.all$len)
rownames(sv.pos.all) = sv.pos.all$name

pokaz('Save pos-file...', file=file.log.main, echo=echo.main)
file.sv.pos = paste0(path.sv, 'sv_pangen_pos', ref.suff,'.rds')
saveRDS(sv.pos.all, file.sv.pos)

if(flag.stat.only){
  pokaz('Stat was generated', file=file.log.main, echo=echo.main)
  quit(save="no")
} 

## ---- Stop for Stat ----
pokaz('Save beg-end files...', file=file.log.main, echo=echo.main)
file.sv.pos.beg = paste0(path.sv, 'sv_pangen_beg', ref.suff,'.rds')
file.sv.pos.end = paste0(path.sv, 'sv_pangen_end', ref.suff,'.rds')
saveRDS(sv.beg.all, file.sv.pos.beg)
saveRDS(sv.end.all, file.sv.pos.end)


# ---- FASTA of seSVs ----
pokaz('Generate Fasta...', file=file.log.main, echo=echo.main)

file.sv.small =  paste0(path.sv, 'seq_sv_short', ref.suff,'.fasta')
file.sv.big =  paste0(path.sv, 'seq_sv_large', ref.suff,'.fasta')
s.giant = ifelse(giant.len %% 1000 == 0, paste0(giant.len %/% 1000, 'k'), as.character(giant.len))
file.sv.giant =  paste0(path.sv, 'seq_sv_giant_', s.giant, ref.suff,'.fasta')

seqs.small = c()
seqs.big = c()
seqs.giant = c()
len.pan.all = c()
for(s.comb in s.combinations){
  i.chr = comb2ref(s.comb)
  pokaz('Chromosome', i.chr, file=file.log.main, echo=echo.loop)
  
  file.chr = paste0(path.seq, 'seq_cons_', s.comb, ref.suff, seq.suff ,'.fasta')
  if(!file.exists(file.chr)) stop(paste0('File with the consensus sequence does not exist:', file.chr))
  s.chr = readFasta(file.chr)
  s.chr = seq2nt(s.chr)
  len.pan.all[as.character(i.chr)] = length(s.chr)
  
  # Small sequences  
  idx.small = which((sv.pos.all$single == 1) & 
                      (sv.pos.all$len >= min.len) & 
                      (sv.pos.all$len < big.len) & (sv.pos.all$chr == i.chr))
  for(irow in idx.small){
    s.tmp = s.chr[(sv.pos.all$beg[irow] + 1):(sv.pos.all$end[irow] - 1) ]
    if(sum(s.tmp == 'N') > (0.5 * length(s.tmp))) next
    seqs.small[sv.pos.all$name[irow]] = nt2seq(s.tmp)
  }
  
  # Big sequence
  idx.big = which((sv.pos.all$single == 1) & 
                    (sv.pos.all$len >= big.len) &
                    (sv.pos.all$len < max.len) & (sv.pos.all$chr == i.chr))
  # print(head(idx.big))
  for(irow in idx.big){
    s.tmp = s.chr[(sv.pos.all$beg[irow] + 1):(sv.pos.all$end[irow] - 1) ]
    if(sum(s.tmp == 'N') > (0.5 * length(s.tmp))) next
    seqs.big[sv.pos.all$name[irow]] = nt2seq(s.tmp)
  }
  
  # Giant sequence
  if(giant.len > 0){
    idx.giant = which((sv.pos.all$single == 1) & 
                        (sv.pos.all$len >= max.len) &
                        (sv.pos.all$len < giant.len) & (sv.pos.all$chr == i.chr))
    for(irow in idx.giant){
      s.tmp = s.chr[(sv.pos.all$beg[irow] + 1):(sv.pos.all$end[irow] - 1) ]
      if(sum(s.tmp == 'N') > (0.5 * length(s.tmp))) next
      seqs.giant[sv.pos.all$name[irow]] = nt2seq(s.tmp)
    }
    pokaz('Number of giant sequences', length(seqs.giant), file=file.log.main, echo=echo.loop)
  }
  pokaz('Number of large sequences', length(seqs.big), file=file.log.main, echo=echo.loop)
  pokaz('Number of short sequences', length(seqs.small), file=file.log.main, echo=echo.loop)
}

pokaz('Save Fasta...', file=file.log.main, echo=echo.main)
writeFasta(seqs.small, file.sv.small)
writeFasta(seqs.big, file.sv.big)
if(giant.len > 0) writeFasta(seqs.giant, file.sv.giant)

# ---- If reference-based alignment - no GFFs ----
if(ref.suff != ''){
  quit(save = "no")
}

# ---- GFF files ----
pokaz('Gff file for pangenome...', file=file.log.main, echo=echo.main)

sv.version = 6
file.sv.gff = paste(path.gff, 'svs_pangen_v',sprintf("%02d", sv.version),'.gff', sep = '')

sv.pos.all$V10 = 1:nrow(sv.pos.all)
rownames(sv.pos.all) = sv.pos.all$gr

# save(list = ls(), file = 'tmx_workspace_sv.RData')
# stop('Enough')

## ---- Single-event ----
pokaz('Single-event...', file=file.log.main, echo=echo.main)

sv.se = sv.pos.all[sv.pos.all$single == 1,, drop=F]
sv.se.type = rep('indel', nrow(sv.se))

# percent.phasing = 0.11 # Was used for 27-genome paper
percent.phasing = 0.10
n.acc = length(accessions)
val.insert = c(1:n.acc)[(1:n.acc) <= (percent.phasing * n.acc)]
val.delet = c(1:n.acc)[(1:n.acc) >= (n.acc - percent.phasing * n.acc)]

sv.se.type[sv.se$freq.max %in% val.insert] = 'insertion'
sv.se.type[sv.se$freq.max %in% val.delet] = 'deletion'

if(nrow(sv.se) > 0){
  sv.annot = paste('ID=', sv.se$gr,  
                   # ';te=', sv.se$te, 
                   ';presence=',sv.se$freq.max,sep = '',
                   ';len_init=', sv.se$len)

  # save(list = ls(), file = "tmp_workspace_sv.RData")

  sv.se.gff = data.frame(V1 = paste0('PanGen_Chr', sv.se$chr),
                         V2 = 'pannagram',
                         V3 = sv.se.type, 
                         V4 = sv.se$beg + 1, 
                         V5 = sv.se$end - 1,
                         V6 = '.', V7 = '+', V8 = '.', 
                         V9 = sv.annot, 
                         V10 = sv.pos.all[sv.se$gr, 'V10'])
} else {
  sv.se.gff = NULL
}

## ---- Multiple-event ----
pokaz('Multiple-event...', file=file.log.main, echo=echo.main)

sv.me = sv.pos.all[sv.pos.all$single != 1,, drop=F]

if(nrow(sv.me) > 0){
  s.multi = 'complex'
  sv.me.gff = data.frame(V1 = paste0('PanGen_Chr', sv.me$chr),
                         V2 = 'pannagram',
                         V3 = s.multi, V4 = pmax(sv.me$beg, 1), 
                         V5 = pmin(sv.me$end, len.pan.all[as.character(sv.me$chr)], na.rm = T),
                         V6 = '.', V7 = '+', V8 = '.', 
                         V9 = paste0('ID=', sv.me$gr, ';len_init=', sv.me$len), 
                         V10 = sv.pos.all[sv.me$gr, 'V10'])
  
  sv.gff = rbind(sv.se.gff, sv.me.gff)  
} else {
  sv.gff = sv.se.gff
}

sv.gff = sv.gff[order(sv.gff$V10),]

options(scipen = 999)
# write.table(sv.gff[,1:9], file.sv.gff, quote = F, row.names = F, col.names = F, sep = '\t')
writeGFF(sv.gff[,1:9], file.sv.gff)
options(scipen = 0)

# ---- GFF In accessions ----
pokaz('Gff files for accessions...', file=file.log.main, echo=echo.main)

for(i.acc in seq_along(accessions)){
  acc = accessions[i.acc]
  pokaz('Generate GFF for accession', acc, file=file.log.main, echo=echo.loop)
  
  df = sv.gff
  df$V1 = paste0(acc, '_Chr', sv.pos.all$chr)
  df$V4 = sv.beg.all[,acc] + 1
  df$V5 = sv.end.all[,acc] - 1
  
  df$V9 = paste('ID=', sv.pos.all$gr, '.', acc, 
                ';len_init=', sv.pos.all$len,
                ';len_acc=', abs(sv.end.all[,acc]-sv.beg.all[,acc])-1, sep = '')
  
  df = df[df$V5 > df$V4,]
  
  df = df[sv.pos.all$len > 0,]
  
  df = df[!is.na(df$V4),]
  df = df[!is.na(df$V5),]
  
  df = df[df$V4 != 0,]
  df = df[df$V5 != 0,]
  
  if(sum(df$V5 < df$V4) > 0){
    # save(list = ls(), file = 'tmx_workspace_sv_acc.RData')
    pokazAttention("sum(df$V5 < df$V4) = ", sum(df$V5 < df$V4), file=file.log.main)
    stop()
  }
  
  # Strand
  idx.strand = df$V4 < 0
  df$V7[idx.strand] = '-'
  tmp = abs(df$V4[idx.strand])
  df$V4[idx.strand] = abs(df$V5[idx.strand])
  df$V5[idx.strand] = tmp
  
  file.sv.gff = paste(path.gff, 'svs_acc_', acc, '_v',sprintf("%02d", sv.version),'.gff', sep = '')
  
  options(scipen = 999)
  # write.table(df[,1:9], file.sv.gff, quote = F, row.names = F, col.names = F, sep = '\t')
  writeGFF(df[,1:9], file.sv.gff)
  options(scipen = 0)
}


