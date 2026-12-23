# Align extra-long fragments with Boundary D (inst/msa_heuristics), as comb_07 does.
# INTERVAL format: comb_11 gives the group as intervals
# (<id>_group_ivl.txt) and ungapped sequences (<id>_group.fasta); the result for
# comb_13 is saved as interval tables (ivl.new) in the break coordinates.
#
# Same CLI as the classic comb_12; contract with comb_11 (reads <id>_group.fasta /
# _group_ivl.txt / breaks_info_<comb>.RData) and with comb_13 (writes <id>_out.RData
# with ivl.new/msa.new and <id>_len.RData with len.aln).
#
# What changes: instead of adding the accessions' break sequences to the consensus ONE
# BY ONE (each add = one mafftAdd or one makeblastdb+blastn, plus a full cbind of the
# growing matrices), every accession's own sequence across the break window is assembled
# once and the whole locus goes through one run of Boundary D (heuristicsAlign), the
# aligner of the long loci in comb_07. That removes the 15 kb fork, the per-accession
# BLAST, the order dependence and the quadratic bookkeeping, and MAFFT is not needed.
#
# Operational fixes ported from comb_08_mafft2.R:
#   - largest loci first (a big break starting last would hold one core to the end)
#   - per-break scratch cleanup (comb_12 left every tempfile in one flat tmp/ dir)
#   - gc(reset) + peak-memory logging per break
#   - breaks that are skipped are RECORDED (skipped.tsv), not dropped silently
#   - one flat task list over all combinations x breaks; failed breaks are reported to the master

suppressMessages({
  library(foreach)
  library(doParallel)
  library(optparse)
  library(crayon)
  library(rhdf5)
  library(pannagram)
  library(igraph)
})

source(system.file("utils/utils.R", package = "pannagram"))
source(system.file("pangen/comb_func.R", package = "pannagram"))
source(system.file("pangen/synteny_func.R", package = "pannagram"))
source(system.file("msa_heuristics/adapter.R", package = "pannagram"))
source(system.file("utils/interval_func.R", package = "pannagram"))

# ***********************************************************************
# ---- Command line arguments ----

args = commandArgs(trailingOnly=TRUE)

option_list = list(
  make_option(c("--path.cons"),        type = "character", default = NULL, help = "path to consensus directory"),
  make_option(c("--path.chromosomes"), type = "character", default = NULL, help = "path to directory with chromosomes"),
  make_option(c("--path.extra"),       type = "character", default = NULL, help = "path to directory with the break files"),
  make_option(c("-c", "--cores"),      type = "integer",   default = 1,    help = "number of cores to use for parallel processing"),
  make_option(c("--path.log"),         type = "character", default = NULL, help = "Path for log files"),
  make_option(c("--log.level"),        type = "character", default = NULL, help = "Level of log to be shown on the screen"),
  make_option(c("--aln.type.in"),      type = "character", default = NULL, help = "Alignment type"),
  make_option(c("--path.work"),        type = "character", default = NULL, help = "scratch dir for the aligner exchange files (default: <path.extra>/tmp/)"),
  make_option(c("--max.total.bp"),     type = "double",    default = 3.5e6, help = "skip a break whose total input exceeds this"),
  make_option(c("--extra.aligner"),    type = "character", default = "D",   help = "aligner of the breaks: D (Boundary D) or Dplus (D and one pass of D+)")
);

opt_parser = OptionParser(option_list=option_list);
opt = parse_args(opt_parser, args = args);

# ***********************************************************************
# ---- Logging ----

source(system.file("utils/chunk_logging.R", package = "pannagram"))

# ---- HDF5 ----

source(system.file("utils/chunk_hdf5.R", package = "pannagram"))

# ***********************************************************************

aln.type.in <- opt$aln.type.in
if(is.null(aln.type.in)) aln.type.in = aln.type.add

num.cores = opt$cores
if(is.null(num.cores)) stop('Wrong number of cores: NULL')
pokaz('Number of cores', num.cores, file=file.log.main, echo=echo.main)

if (!is.null(opt$path.cons)) path.cons <- opt$path.cons
if(!dir.exists(path.cons)) stop('Consensus folder does not exist')
if (!is.null(opt$path.chromosomes)) path.chromosomes <- opt$path.chromosomes
if (!is.null(opt$path.extra)) path.extra <- opt$path.extra

# Scratch for the aligner. Kept separate from path.extra so it can be put on a local
# disk: this step creates and removes a few files per merge, and on GPFS that metadata
# traffic - not the alignment - is what the step spends its time on.
path.work = if(is.null(opt$path.work)) paste0(path.extra, 'tmp/') else opt$path.work
if(!endsWith(path.work, '/')) path.work = paste0(path.work, '/')
if (!dir.exists(path.work)) dir.create(path.work, recursive = TRUE)

max.total.bp = opt$max.total.bp

extra.aligner = opt$extra.aligner
if(!(extra.aligner %in% c('D', 'Dplus'))) stop(paste('Unknown extra aligner:', extra.aligner))
pokaz('Aligner', extra.aligner, file=file.log.main, echo=echo.main)
file.skip = paste0(path.log, 'skipped.tsv')

# **************************************************************************
# ---- Combinations ----

aln.type.in = paste0(aln.type.in, '_')
s.pattern <- paste0("^", aln.type.in, "\\d+_\\d+\\.h5$")
files <- list.files(path = path.cons, pattern = s.pattern, full.names = FALSE)
pref.combinations = gsub(aln.type.in, "", files)
pref.combinations <- sub("\\.h5$", "", pref.combinations)
if(length(pref.combinations) == 0) stop('No files alignments are found')

pokaz('Combinations', pref.combinations, file=file.log.main, echo=echo.main)

# ***********************************************************************
# ---- MAIN program body ----

done.set <- getDoneSet(path.log)
if(length(done.set) > 0){
  pokaz('Skip already done:', length(done.set), file=file.log.main, echo=echo.main)
}
assign('.worker.id', 1, envir = .GlobalEnv)

# Strip the "acc_<ACC>_break_..." wrapper that comb_11 puts on every sequence name
accFromName <- function(s){
  sub("^acc_", "", sapply(strsplit(s, '_break_'), `[`, 1))
}

# ---- Tasks: every break of every combination in ONE list ----
# The loop used to be nested: combinations one by one, breaks of a combination in
# parallel. One heavy break then blocked every chromosome after it (break_3_3_0856 held
# blastn for 15 h while 3317 breaks of six chromosomes waited), and at the tail of each
# combination only a few heavy breaks kept 5-8 of 192 cores busy. A flat list of
# "combination x break" tasks, largest first, removes both.
# Each task carries its own slice of breaks.init, so a worker gets only the data of the
# break it runs, not the breaks_info of every chromosome.
tasks = list()
for(s.comb in pref.combinations){

  file.breaks.info = paste0(path.extra, "breaks_info_",s.comb,".RData")
  if(!file.exists(file.breaks.info)){
    pokaz('No breaks for combination', s.comb, '- nothing to align', file=file.log.main, echo=echo.main)
    next
  }
  load(file.breaks.info)  # "breaks.init", "breaks"

  breaks$len.true = breaks$idx.end - breaks$idx.beg - 1

  file.comb = paste0(path.cons, aln.type.in, s.comb,'.h5')
  groups = h5ls(file.comb)
  accessions = groups$name[groups$group == gr.accs.b]

  # ---- Cost proxy ----
  add.bp = tapply(breaks.init$len.acc, factor(breaks.init$gr, levels = seq_len(nrow(breaks))), sum)
  add.bp[is.na(add.bp)] = 0
  breaks$cost = breaks$len.true * length(accessions) + as.numeric(add.bp)

  n.todo = 0
  for(i.b in seq_len(nrow(breaks))){
    if(breaks$id.s[i.b] %in% done.set) next
    pos.b <- breaks$idx.beg[i.b]
    pos.e <- breaks$idx.end[i.b]
    tasks[[length(tasks) + 1]] = list(
      item.id    = breaks$id.s[i.b],
      pos.b      = pos.b,
      pos.e      = pos.e,
      len.true   = breaks$len.true[i.b],
      cost       = breaks$cost[i.b],
      accessions = accessions,
      # Individual breaks that live inside this merged group
      breaks.tmp = breaks.init[(breaks.init$idx.beg >= pos.b) & (breaks.init$idx.end <= pos.e),,drop=F]
    )
    n.todo = n.todo + 1
  }
  pokaz('* Combination', s.comb, 'breaks', nrow(breaks), 'to do', n.todo,
        file=file.log.main, echo=echo.main)
}
H5close()
suppressWarnings(rm(breaks, breaks.init))

if(length(tasks) > 0){
  tasks = tasks[order(-sapply(tasks, `[[`, 'cost'))]
}
pokaz('Breaks to align:', length(tasks), file=file.log.main, echo=echo.main)

# ---- Additional alignments ----

loop.function <- function(task, echo.loop=T){

  t.task = proc.time()
  stats = NULL
  item.id    <- task$item.id
  pos.b      <- task$pos.b
  pos.e      <- task$pos.e
  len.true   <- task$len.true
  accessions <- task$accessions
  breaks.tmp <- task$breaks.tmp

  file.log.loop = initLoopLog(path.log)

  file.br.group = paste0(path.extra, item.id, '_group.fasta')
  file.br.idx   = paste0(path.extra, item.id, '_group_ivl.txt')
  file.br.out   = paste0(path.extra, item.id, '_out.RData')
  file.br.len   = paste0(path.extra, item.id, '_len.RData')

  # ---- The already aligned interior of the group (may be absent) ----
  # Pieces in the break coordinates: column j is pangenome column pos.b + j
  has.group = file.exists(file.br.idx)
  if(has.group){
    pieces.gr = read.table(file.br.idx, header = T, sep = '\t', stringsAsFactors = F,
                           colClasses = c('character', 'numeric', 'numeric', 'numeric'))
    s.gr = readFasta(file.br.group)
    names(s.gr) = accFromName(names(s.gr))
    if(any(pieces.gr$pan.beg < 1) | any(pieces.gr$pan.beg + pieces.gr$len - 1 > len.true)) {
      stop('Group pieces are out of the break')
    }
  }

  # ---- Assemble, per accession, its own contiguous sequence over the window ----
  # Segments: pieces of the group (major = pangenome column, minor = 0) and the
  # accession's own breaks (major = left flank column idx.beg, minor = 1).
  # Ordering by (major, minor) puts every base in its own-coordinate order.
  # A piece of the group is split at the flanks of the breaks, so that a break 
  # goes exactly between its flanks.
  seqs = character(0)
  own.list = list()
  for(acc in accessions){
    br = breaks.tmp[breaks.tmp$acc == acc,,drop=F]
    
    seg = data.frame(maj = numeric(0), mnr = numeric(0), v.beg = numeric(0), len = numeric(0))
    s.seg = character(0)

    if(has.group && (acc %in% pieces.gr$acc)){
      p.acc = pieces.gr[pieces.gr$acc == acc,,drop=F]
      p.acc = p.acc[order(p.acc$pan.beg),,drop=F]
      s.acc = s.gr[acc]
      if(nchar(s.acc) != sum(p.acc$len)) stop('Group sequence does not match the pieces')
      
      # Split by the flanks of the breaks
      pos.cut = sort(unique(br$idx.beg - pos.b))
      r.split = data.frame(beg = c(1, pos.cut + 1), end = c(pos.cut, len.true))
      r.split = r.split[r.split$end >= r.split$beg,,drop=F]
      ivl.acc = ivlFromPieces(p.acc$pan.beg, p.acc$len, p.acc$v.beg, blocks = FALSE)
      p.acc = ivlRestrict(ivl.acc, r.split)
      p.acc = p.acc[order(p.acc$pan.beg),,drop=F]
      
      s.end = cumsum(p.acc$len)
      seg = rbind(seg, data.frame(maj = pos.b + p.acc$pan.beg, mnr = 0, 
                                  v.beg = p.acc$v.beg, len = p.acc$len))
      s.seg = c(s.seg, substring(s.acc, s.end - p.acc$len + 1, s.end))
    }

    if(nrow(br) > 0){
      len.br = br$val.end - br$val.beg - 1
      if(any(nchar(br$seq) != len.br)) stop('Mismatch sequence and positions')
      seg = rbind(seg, data.frame(maj = br$idx.beg, mnr = 1, 
                                  v.beg = br$val.beg + 1, len = len.br))
      s.seg = c(s.seg, br$seq)
    }

    if(nrow(seg) == 0) next
    o = order(seg$maj, seg$mnr)
    seg = seg[o,,drop=F]
    s.seg = s.seg[o]
    
    # Own coordinates of every base: needed to read the positions back from the aligner
    own.list[[acc]] = as.numeric(sequence(seg$len, from = seg$v.beg))
    seqs[acc] = toupper(paste0(s.seg, collapse = ''))
  }

  if(length(seqs) == 0) stop('No sequences in the break')

  total.bp = sum(nchar(seqs))
  if(total.bp > max.total.bp){
    # Recorded, not silent: comb_13 drops breaks without _out/_len, and until now
    # nothing said which ones or why.
    cat(paste(item.id, length(seqs), total.bp, 'too_big', sep='\t'), '\n',
        sep='', file=file.skip, append=TRUE)
    pokazAttention('Break too big, skipped:', item.id, total.bp,
                   file=file.log.loop, echo=echo.loop)
    return(NULL)
  }

  # ---- Align ----
  if(length(seqs) == 1){
    acc1 = names(seqs)[1]
    aln.mx = matrix(seq2nt(seqs[1]), nrow = 1, dimnames = list(acc1, NULL))
    pos.mx = matrix(seq_len(nchar(seqs[1])), nrow = 1, dimnames = list(acc1, NULL))
  } else {
    prefix.work = paste0(item.id, '_')
    path.work.pref = paste0(path.work, prefix.work)
    on.exit({
      f.tmp = list.files(path.work)
      f.tmp = f.tmp[startsWith(f.tmp, prefix.work)]
      if(length(f.tmp) > 0) unlink(file.path(path.work, f.tmp))
    }, add = TRUE)

    # Boundary D (or D+); the bases of a row are numbered 1..L in its non-gap columns
    rows = heuristicsAlign(seqs, file.work = paste0(path.work.pref, 'heur.txt'), mode = extra.aligner)
    stats = attr(rows, 'stats')
    aln.mx = do.call(rbind, strsplit(rows, ''))
    rownames(aln.mx) = names(rows)
    pos.mx = matrix(0, nrow = nrow(aln.mx), ncol = ncol(aln.mx), dimnames = dimnames(aln.mx))
    for(acc in rownames(aln.mx)){
      is.base = aln.mx[acc, ] != '-'
      pos.mx[acc, is.base] = seq_len(sum(is.base))
    }
    rm(rows)
  }

  if(!setequal(rownames(aln.mx), names(seqs))) stop('Aligner lost a sequence')

  # ---- Back to the comb_13 contract ----
  msa.new = matrix('-', nrow = length(accessions), ncol = ncol(aln.mx),
                   dimnames = list(accessions, NULL))
  idx.new = matrix(0, nrow = length(accessions), ncol = ncol(aln.mx),
                   dimnames = list(accessions, NULL))

  for(acc in rownames(aln.mx)){
    msa.new[acc, ] = aln.mx[acc, ]
    pp = pos.mx[acc, ]
    nzc = which(pp != 0)
    idx.new[acc, nzc] = own.list[[acc]][pp[nzc]]
    # Every base of the input must come back exactly once, in its order and with the
    # same own coordinate: comb_13 checks uniqueness genome-wide and would only fail much later.
    if(!identical(as.numeric(idx.new[acc, nzc]), as.numeric(own.list[[acc]]))){
      stop(paste('Positions of', acc, 'were not preserved'))
    }
  }

  # Empty columns (all gaps) - the same cleanup the original did
  idx.zero = which(colSums(idx.new != 0) == 0)
  if(length(idx.zero) > 0){
    idx.gap = which(colSums(msa.new != '-') == 0)
    if(!setequal(idx.zero, idx.gap)) stop('Wrong zeros')
    idx.new = idx.new[, -idx.zero, drop = F]
    msa.new = msa.new[, -idx.gap, drop = F]
  }

  # comb_13 recomputes every downstream coordinate from len.aln - len.true and stops
  # on a negative gain. A fresh alignment can be NARROWER than the block it replaces
  # (the old one had gap-only columns), so pad with empty columns rather than lose
  # the break.
  if(ncol(idx.new) < len.true){
    n.pad = len.true - ncol(idx.new)
    idx.new = cbind(idx.new, matrix(0, nrow = nrow(idx.new), ncol = n.pad,
                                    dimnames = list(accessions, NULL)))
    msa.new = cbind(msa.new, matrix('-', nrow = nrow(msa.new), ncol = n.pad,
                                    dimnames = list(accessions, NULL)))
  }

  if(ncol(idx.new) != ncol(msa.new)) stop('Lengths are different')
  len.aln = ncol(idx.new)
  if(len.aln < len.true) stop(paste('The length has decreased', item.id))

  # Interval tables in the break coordinates (column 1 .. len.aln)
  ivl.new = list()
  for(acc in accessions){
    ivl.new[[acc]] = ivlFromPairs(seq_len(len.aln), idx.new[acc,], blocks = FALSE)
  }

  save(list = c("len.aln"), file = file.br.len)
  save(list = c("ivl.new", "msa.new"), file = file.br.out)

  mem = gc(reset = TRUE)
  pokaz('break', item.id, 'mode', extra.aligner, 'n.seq', length(seqs), 'in.bp', total.bp,
        'cols', len.aln, 'mem.peak.mb', round(sum(mem[, 6])),
        't.task', round((proc.time() - t.task)[['elapsed']], 3),
        file=file.log.loop, echo=echo.loop)
  if(!is.null(stats)){
    pokaz('break', item.id, 'dplus.version', stats$dplus_version, 'n.unique', stats$n_unique,
          'width.d', stats$width_d, 'width.dplus', stats$width_dplus,
          'q.before', stats$q_before, 'q.after', stats$q_after, 'changes', stats$dplus_changes,
          't.a', round(stats$t_a, 3), 't.refine', round(stats$t_refine, 3),
          't.dplus', round(stats$t_dplus, 3), 'impl', stats$impl,
          file=file.log.loop, echo=echo.loop)
  }

  markDone(item.id, file=file.log.loop, echo=echo.loop)
  return(NULL)
}

# The status of every break comes BACK to the master. A worker's stdout goes nowhere
# under PSOCK, so an error reported only with pokazAttention() inside the worker is
# invisible: the step finished with "Done.", comb_13 then dropped the breaks without
# _out/_len, and nothing in the logs said so. Now every failed break is written to
# skipped.tsv AND listed by the master in the main log. The step does not stop: comb_13
# leaves a failed break as it was in the input alignment, and a rerun redoes only the
# failed breaks (the rest are checkpointed).
runTask <- function(task){
  tryCatch({
    loop.function(task, echo.loop = echo.loop)
    NULL
  },
  error = function(err){
    msg = conditionMessage(err)
    cat(paste(task$item.id, NA, NA, paste0('error:', msg), sep='\t'), '\n',
        sep='', file=file.skip, append=TRUE)
    paste0(task$item.id, ': ', msg)
  })
}

# The aligner must work in the chosen mode in every R process (an installation
# without msa_heuristics or without D+ fails here, not on every break)
probeAligner <- function(mode){
  rows = heuristicsAlign(c(a = 'ACGTACGT', b = 'ACGACGT'), file.work = tempfile(), mode = mode)
  if(mode == 'Dplus' && is.null(attr(rows, 'stats'))) stop('No D+ in msa_heuristics')
  TRUE
}

if(length(tasks) == 0){
  res = list()
} else if(num.cores == 1){
  probeAligner(extra.aligner)
  res = lapply(tasks, runTask)
} else {
  n.use = min(num.cores, length(tasks))
  myCluster <- makeCluster(n.use, type = "PSOCK")
  registerDoParallel(myCluster)
  parallel::clusterApply(myCluster, seq_len(n.use),
                         function(i) assign('.worker.id', i, envir = .GlobalEnv))
  parallel::clusterEvalQ(myCluster, source(system.file("utils/interval_func.R", package = "pannagram")))
  parallel::clusterEvalQ(myCluster, source(system.file("msa_heuristics/adapter.R", package = "pannagram")))
  parallel::clusterCall(myCluster, probeAligner, extra.aligner)

  res = foreach(task = tasks,
                .packages=c('rhdf5', 'crayon', 'igraph', 'pannagram'))  %dopar% {
                  runTask(task)
                }
  stopCluster(myCluster)
}

bad = unlist(res)
if(length(bad) > 0){
  for(b in bad) pokazAttention('FAILED', b, file=file.log.main, echo=TRUE)
  pokazAttention('Breaks failed:', length(bad), 'of', length(tasks),
                 '- they stay unaligned, see', file.skip, file=file.log.main, echo=TRUE)
}

pokaz('Done.', file=file.log.main, echo=echo.main)
