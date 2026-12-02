# Alignment-1. Remaining syntenic (major) matches
# FastGA without parts: whole alignments, see query_03_fastga_whole_ga.sh

suppressMessages({
  library(foreach)
  library(doParallel)
  library(optparse)
})

source(system.file("utils/utils.R", package = "pannagram"))
source(system.file("pangen/synteny_func.R", package = "pannagram"))

# ***********************************************************************
# ---- Command line arguments ----

args = commandArgs(trailingOnly=TRUE)

option_list <- list(
  make_option(c("--path.blast"),    type = "character", default = NULL, help = "Path to blast results"),
  make_option(c("--path.aln"),      type = "character", default = NULL, help = "Path to the output directory with alignments"),
  
  make_option(c("--ref"),           type = "character", default = NULL, help = "Name of the reference genome"),
  make_option(c("--accessions"),    type = "character", default = NULL, help = "File containing accessions to analyze"),
  make_option(c("--combinations"),  type = "character", default = NULL, help = "File containing combinations to analyze"),
  
  make_option(c("--cores"),         type = "integer",   default = 1,    help = "Number of cores to use for parallel processing"),
  make_option(c("--path.log"),      type = "character", default = NULL, help = "Path for log files"),
  make_option(c("--log.level"),     type = "character", default = NULL, help = "Level of log to be shown on the screen"),
  make_option(c("--path.suspect"),  type = "character", default = NULL, help = "Path to save blocks removed from the synteny (translocation suspects)")
)


opt_parser = OptionParser(option_list=option_list);
opt = parse_args(opt_parser, args = args);

# print(opt)

# ***********************************************************************
# ---- Variables ----

max.len = 10^6
len.blast = 50

# ***********************************************************************
# ---- Logging ----

source(system.file("utils/chunk_logging.R", package = "pannagram")) # a common code for all R logging

# ---- Values of parameters ----

# Number of cores
num.cores <- opt$cores

path.blast    <- ifelse(!is.null(opt$path.blast), opt$path.blast, stop('Folder with BLAST results is not specified'))
path.aln      <- ifelse(!is.null(opt$path.aln), opt$path.aln, stop('Folder with Alignments is not specified'))
base.acc      <- ifelse(!is.null(opt$ref), opt$ref, stop('Reference genome is not specified'))

# Create folders for the alignment results
if(!dir.exists(path.aln)) dir.create(path.aln)

# Translocation suspects
path.suspect <- opt$path.suspect
if(!is.null(path.suspect)) if(!dir.exists(path.suspect)) dir.create(path.suspect, recursive = T)

# Accessions
file.acc <- ifelse(!is.null(opt$accessions), opt$accessions, stop("File with accessions are not specified"))
tmp <- read.table(file.acc, stringsAsFactors = F, colClasses = 'character', quote = "", comment.char = "")
accessions <- as.character(tmp[,1])
pokaz('Names of genomes for the analysis:', accessions, 
      file=file.log.main, echo=echo.main)

# ***********************************************************************
# ---- Combinations ----

file.combinations <- ifelse(!is.null(opt$combinations), opt$combinations, stop("File with combinations are not specified"))
files.blast <- list.files(path.blast, pattern = "\\.txt$", full.names = F)
if(length(files.blast) == 0) stop('No blast results found')
files.blast <- files.blast[sapply(files.blast, function(x) any(sapply(accessions, function(a) startsWith(x, a))))]

if (length(readLines(file.combinations)) != 0) {
  combinations = read.table(file.combinations)
  files.blast.filter = c()
  for(acc in accessions){
    for(i.comb in 1:nrow(combinations)){
      file.tmp = paste0(acc, '_', 
                        combinations[i.comb,1], '_',
                        combinations[i.comb,2], '.txt')
      files.blast.filter = c(files.blast.filter, file.tmp)
    }
  }
  files.blast = intersect(files.blast, files.blast.filter)
}

if(length(files.blast) == 0) stop('No BLAST files provided')
pokaz('Number of BLAST-result files:', length(files.blast), file=file.log.main, echo=echo.main)


# ***********************************************************************
# ---- Functions ----

# Pieces of one alignment on free positions of query and base, not shorter than len.min
# occ.q, occ.b - occupancy of the query and base positions of the alignment only
# (the whole vectors are not passed: R would copy them at every change)
cutFreePieces <- function(x.row, occ.q, occ.b, len.min = 50){
  # Nothing is occupied: the whole alignment
  if(!any(occ.q) && !any(occ.b)) return(x.row)

  s.q = utf8ToInt(x.row$V8)  # 45 is '-'
  s.b = utf8ToInt(x.row$V9)
  q.ok = s.q != 45
  b.ok = s.b != 45
  pos.q = x.row$V2 - 1 + cumsum(q.ok)
  if(x.row$dir == 0){
    pos.b = x.row$V4 - 1 + cumsum(b.ok)
  } else {
    pos.b = x.row$V4 + 1 - cumsum(b.ok)
  }
  
  is.pair = q.ok & b.ok
  b.min = min(x.row$V4, x.row$V5)
  is.free = (!q.ok | !occ.q[pmax(pos.q - x.row$V2 + 1, 1)]) & (!b.ok | !occ.b[pmax(pos.b - b.min + 1, 1)])
  if(all(is.free)) {
    if(sum(is.pair) < len.min) return(NULL)
    return(x.row)
  }
  
  # Runs of free columns, trimmed to pairs of bases
  r = rle(is.free)
  r.end = cumsum(r$lengths)
  r.beg = r.end - r$lengths + 1
  r.beg = r.beg[r$values]
  r.end = r.end[r$values]
  
  x.cut = list()
  for(i.r in seq_along(r.beg)){
    idx.pair = which(is.pair[r.beg[i.r]:r.end[i.r]]) + r.beg[i.r] - 1
    if(length(idx.pair) == 0) next
    a = idx.pair[1]
    b = idx.pair[length(idx.pair)]
    if((b - a + 1) < len.min) next
    y = x.row
    y$V2 = pos.q[a]
    y$V3 = pos.q[b]
    y$V4 = pos.b[a]
    y$V5 = pos.b[b]
    y$V7 = b - a + 1
    y$V6 = 100 * sum(s.q[a:b] == s.b[a:b] & q.ok[a:b]) / y$V7
    y$V8 = substr(x.row$V8, a, b)
    y$V9 = substr(x.row$V9, a, b)
    x.cut[[length(x.cut) + 1]] = y
  }
  if(length(x.cut) == 0) return(NULL)
  return(do.call(rbind, x.cut))
}

# ***********************************************************************
# ---- MAIN program body ----

loop.function <- function(f.blast,
                          done.set = character(0),
                          echo.loop=T){

  # Output file
  pref.comb <- sub("\\.[^.]*$", "", basename(f.blast))
  file.aln.pre <- paste(path.aln, paste0(pref.comb, '_maj.rds', collapse = ''), sep = '')

  # ---- Checkpoint: skip already completed items ----
  item.id <- pref.comb
  if(item.id %in% done.set){
    return(NULL)
  }

  # One log file per worker (bounded number of files); also the checkpoint ledger
  file.log.loop = initLoopLog(path.log)

  # --- --- --- --- --- --- --- --- --- --- ---
  
  # Parser prefix of the result file
  info <- pref2info(pref.comb)
  query.chr <- info$query.chr
  base.chr <- info$base.chr
  acc <- info$acc
  
  pokaz('Alignment:', acc, query.chr, base.chr, file=file.log.loop, echo=echo.loop)
  
  # ---- Read blast results ----
  # pokaz(paste0(path.blast, f.blast))
  x = readBlast(paste0(path.blast, f.blast))
  if(is.null(x)){
    markDone(item.id, file=file.log.loop, echo=echo.loop)
    return(NULL)
  }
  
  pokaz('Read blast results finished, number of rows is', nrow(x), file=file.log.loop, echo=echo.loop)
  
  ## ---- Pre-processing ----
  x$dir = (x$V4 > x$V5) * 1
  
  # ---- Best alignments: every position of query and base is used once ----
  # (as the best hit of a part); overlapped alignments are cut to the free pieces
  x = x[order(-x$V7 * (2 * x$V6 / 100 - 1)),]
  # raw: 1 byte per position, logical takes 4
  pos.q.occup = raw(max(x$V3))
  pos.b.occup = raw(max(c(x$V4, x$V5)))
  x.major = list()
  for(irow in 1:nrow(x)){
    x.cut = cutFreePieces(x[irow,],
                          occ.q = as.logical(pos.q.occup[x$V2[irow]:x$V3[irow]]),
                          occ.b = as.logical(pos.b.occup[min(x$V4[irow], x$V5[irow]):max(x$V4[irow], x$V5[irow])]),
                          len.min = len.blast)
    if(is.null(x.cut)) next
    for(jrow in 1:nrow(x.cut)){
      pos.q.occup[x.cut$V2[jrow]:x.cut$V3[jrow]] = as.raw(1)
      pos.b.occup[x.cut$V4[jrow]:x.cut$V5[jrow]] = as.raw(1)
    }
    x.major[[length(x.major) + 1]] = x.cut
  }
  rmSafe(pos.q.occup)
  rmSafe(pos.b.occup)
  
  pokaz('Number of rows in the synteny', length(x.major), file=file.log.loop, echo=echo.loop)
  if(length(x.major) == 0) {
    markDone(item.id, file=file.log.loop, echo=echo.loop)
    return(NULL)
  }
  x.major = do.call(rbind, x.major)
  x.major$V1 = paste0(sub('\\|[^|]*$', '', x.major$V1), '.', 1:nrow(x.major), '|1')
  x.major$p.beg <- ifelse(x.major$V4 < x.major$V5, x.major$V4, x.major$V5)
  x.major$p.end <- ifelse(x.major$V4 < x.major$V5, x.major$V5, x.major$V4)
  
  # Sort to set the id
  x.major = x.major[order(x.major$V2),]
  x.major$part.id = 1:nrow(x.major)
  x.major$id = 1:nrow(x.major)
  
  # Sort by the position in the reference
  x.major = x.major[order(x.major$p.beg),]
  
  # ----  Define blocks in the skeleton ----
  
  # [1 or 0] - [begin or end] of block
  x.major$block = c(1, abs(x.major$id[-1] - x.major$id[-nrow(x.major)]) != 1) 
  # block ID
  x.major$block.id = cumsum(x.major$block)
  
  # Analyse only beginnings of blocks
  x.block = x.major[x.major$block == 1,]
  x.block$id = rank(x.block$id)
  bl.len = abs(tapply(x.major$p.end, x.major$block.id, max) - tapply(x.major$p.beg, x.major$block.id, min))
  bl.len = bl.len[order(as.numeric(names(bl.len)))]
  x.block$len = bl.len
  
  # Remain blocks, only if they are in a correct place and long enough
  while(T){
    x.block$id = rank(x.block$id)
    idx = which(abs(diff(x.block$id)) > 1)
    idx = unique(c(idx, idx + 1))
    idx = idx[idx < nrow(x.block)]
    if(length(idx) == 0) break
    if(min(x.block$len[idx]) > 20000) break
    idx.remove = idx[x.block$len[idx] == min(x.block$len[idx])][1]
    pokaz('- Remove block', idx.remove, ';length:', x.block$len[idx.remove], file=file.log.loop, echo=echo.loop)
    x.block = x.block[-idx.remove,]
  }
  
  # Remove wrong blocks completely
  remain.block = x.block$block.id

  # Save removed blocks: suspects for translocations
  if(!is.null(path.suspect)){
    file.suspect = paste0(path.suspect, pref.comb, '_suspect.rds')
    saveSuspects(x.major, x.major, remain.block, file.suspect)
  }
  if(length(remain.block) > 0){
    x.major = x.major[x.major$block.id %in% remain.block, , drop=F]
    if(nrow(x.major) == 0) {
      markDone(item.id, file=file.log.loop, echo=echo.loop)
      return(NULL)
    }
  }
  
  # Check remained blocks
  x.major$id = rank(x.major$id)
  x.major$block = c(1, abs(x.major$id[-1] - x.major$id[-nrow(x.major)]) != 1) 
  x.major$block = x.major$block + c(1, abs(x.major$dir[-1] != x.major$dir[-nrow(x.major)])) 
  x.major$block = (x.major$block > 0) * 1
  
  x.major$block.id = cumsum(x.major$block)  # block ID
  
  if(length(unique((x.major$dir))) > 1){  # different dirertions exist
    cnt = table(x.major$block.id, x.major$dir)
    if(sum(cnt[,1] * cnt[,2]) != 0) stop('Blocks in x.major are wrongly defined')
  }
  
  # ---- Second pass: alignments inside the gaps of blocks ----
  # Pieces of other alignments in a gap between neighbouring rows of one block
  # (query gap x base gap), if they keep the order of the block
  cols.out = c(paste0('V', 1:10), 'p.beg', 'p.end', 'dir', 'part.id', 'block.id')
  x.major = x.major[order(x.major$V2),]
  pos.q.occup = raw(max(c(x$V3, x.major$V3)))
  pos.b.occup = raw(max(c(x$V4, x$V5, x.major$V4, x.major$V5)))
  for(irow in 1:nrow(x.major)){
    pos.q.occup[x.major$V2[irow]:x.major$V3[irow]] = as.raw(1)
    pos.b.occup[x.major$V4[irow]:x.major$V5[irow]] = as.raw(1)
  }

  x.b.min = pmin(x$V4, x$V5)
  x.b.max = pmax(x$V4, x$V5)
  idx.gap = which(x.major$block.id[-1] == x.major$block.id[-nrow(x.major)])
  x.add = list()
  for(i.gap in idx.gap){
    q.beg = x.major$V3[i.gap] + 1
    q.end = x.major$V2[i.gap + 1] - 1
    if(x.major$dir[i.gap] == 0){
      b.beg = x.major$V5[i.gap] + 1
      b.end = x.major$V4[i.gap + 1] - 1
    } else {
      b.beg = x.major$V4[i.gap + 1] + 1
      b.end = x.major$V5[i.gap] - 1
    }
    if(((q.end - q.beg + 1) < len.blast) || ((b.end - b.beg + 1) < len.blast)) next

    # Candidates: the same direction, overlap the gap in query and in base; x is sorted by score
    idx.cand = which((x$dir == x.major$dir[i.gap]) & (x$V3 >= q.beg) & (x$V2 <= q.end) &
                       (x.b.max >= b.beg) & (x.b.min <= b.end))
    if(length(idx.cand) == 0) next

    # The flanks of the gap and the pieces already added: their order is kept
    y.anc = x.major[c(i.gap, i.gap + 1), c('V2', 'V4')]
    sign.dir = 1 - 2 * x.major$dir[i.gap]
    for(icand in idx.cand){
      pos.q = x$V2[icand]:x$V3[icand]
      pos.b = x.b.min[icand]:x.b.max[icand]
      x.cut = cutFreePieces(x[icand,],
                            occ.q = as.logical(pos.q.occup[pos.q]) | (pos.q < q.beg) | (pos.q > q.end),
                            occ.b = as.logical(pos.b.occup[pos.b]) | (pos.b < b.beg) | (pos.b > b.end),
                            len.min = len.blast)
      if(is.null(x.cut)) next
      for(jrow in 1:nrow(x.cut)){
        y = rbind(y.anc, x.cut[jrow, c('V2', 'V4')])
        y = y[order(y$V2),]
        if(is.unsorted(y$V4 * sign.dir, strictly = T)) next
        y.anc = y
        pos.q.occup[x.cut$V2[jrow]:x.cut$V3[jrow]] = as.raw(1)
        pos.b.occup[x.cut$V4[jrow]:x.cut$V5[jrow]] = as.raw(1)
        y = x.cut[jrow,]
        y$block.id = x.major$block.id[i.gap]
        x.add[[length(x.add) + 1]] = y
      }
    }
  }
  rmSafe(pos.q.occup)
  rmSafe(pos.b.occup)

  pokaz('Pieces added into gaps', length(x.add), file=file.log.loop, echo=echo.loop)
  if(length(x.add) > 0){
    x.add = do.call(rbind, x.add)
    x.add$V1 = paste0(sub('\\|[^|]*$', '', x.add$V1), '.g', 1:nrow(x.add), '|1')
    x.add$p.beg <- ifelse(x.add$V4 < x.add$V5, x.add$V4, x.add$V5)
    x.add$p.end <- ifelse(x.add$V4 < x.add$V5, x.add$V5, x.add$V4)
    x.add$part.id = max(x.major$part.id) + 1:nrow(x.add)
    x.major = rbind(x.major[,cols.out], x.add[,cols.out])
  }
  x.major = x.major[order(x.major$p.beg),]

  # ---- Filtration ----
  x = x.major[,cols.out]
  # saveRDS(x, file.aln.pre, compress = F)
  
  # ---- Remove short overlaps: twice, because from "both sides" ----
  x = cleanBigOverlaps(x)
  
  # ---- Check uniquness of occupancy ----
  # pos.q.occup = rep(0, base.len)
  # for(irow in 1:nrow(x)){
  #   # pos.q.occup[x$V2[irow]:x$V3[irow]] = pos.q.occup[x$V2[irow]:x$V3[irow]] + 1
  #   # if(sum(pos.q.occup[x$V4[irow]:x$V5[irow]]) > 0) stop()
  #   pos.q.occup[x$V4[irow]:x$V5[irow]] = pos.q.occup[x$V4[irow]:x$V5[irow]] + 1
  # }
  # if(sum(pos.q.occup > 1) > 0){
  #   stop('Overlaps in base are remained')
  # } 
  # pokaz('Occupancy of base', sum(pos.q.occup), file=file.log.loop, echo=echo.loop)
  
  # Save
  saveRDS(x, file.aln.pre, compress = F)
  
  rmSafe(x)
  rmSafe(x.major)
  rmSafe(base.fas.bw)
  rmSafe(base.fas.fw)
  rmSafe(query.fas.chr)
  gc()
  
  markDone(item.id, file=file.log.loop, echo=echo.loop)
  return(NULL)
}

# ***********************************************************************
# ---- Loop  ----


# Rebuild the set of completed items from all worker logs (any core count)
done.set <- getDoneSet(path.log)
if(length(done.set) > 0){
  pokaz('Skip already done:', length(done.set), file=file.log.main, echo=echo.main)
}

if(num.cores == 1){

  assign('.worker.id', 1, envir = .GlobalEnv)   # stable single file core_1.log
  for(f.blast in files.blast){
    loop.function(f.blast, done.set = done.set, echo.loop=echo.loop)
  }
} else {
  # Set the number of cores for parallel processing
  myCluster <- makeCluster(num.cores, type = "PSOCK")
  registerDoParallel(myCluster)

  # Assign a stable worker id (1..N) to each worker -> bounded, reused file names
  parallel::clusterApply(myCluster, seq_len(num.cores),
                         function(i) assign('.worker.id', i, envir = .GlobalEnv))

  tmp = foreach(f.blast = files.blast,
                .packages=c('crayon'),
                .verbose = F)  %dopar% {
                  loop.function(f.blast, done.set = done.set, echo.loop=echo.loop)
                }
  stopCluster(myCluster)
}


pokaz('Done.', file=file.log.main, echo=echo.main)

# ***********************************************************************
# ---- Manual testing ----



