# Pangenome graph in the GFA format (INTERVAL format)
# One file for all combinations: features/gfa/pangen<ref><type>.gfa
#   Stage 1, parallel by (combination, accession): the sequence of the accession
#            on the pangenome axis (1 byte per position) and its own positions
#            (signed, 0 - gap; int32) are saved as temporary files.
#   Stage 2, parallel by windows of the pangenome: nodes are (position, nucleotide),
#            two nodes are merged into one segment if all accessions of the first one
#            go to the second one, all accessions of the second one come from the first one,
#            and these positions are neighbours in the genomes of all these accessions.
#            Divergent regions (neighbouring sites with the same groups of accessions and
#            the similarity < --sim) are one bubble: every group has its own segment.
#   Stage 3: segments (S), walks of accessions in their own coordinates (W) and links (L).
#            Reverse intervals of an accession are walked in the reverse orientation,
#            a walk is broken where the genome is not covered by the alignment.

suppressMessages({
  library(rhdf5)
  library(foreach)
  library(doParallel)
  library(optparse)
  library(pannagram)
  library(crayon)
})

source(system.file("utils/utils.R", package = "pannagram"))
source(system.file("analys/analys_func.R", package = "pannagram"))
source(system.file("utils/chunk_hdf5.R", package = "pannagram"))
source(system.file("utils/interval_func.R", package = "pannagram")) # interval codec + hdf5 layer

# ***********************************************************************
args = commandArgs(trailingOnly=TRUE)

option_list = list(
  make_option("--ref",               type = "character", default = "",           help = "Prefix of the reference file"),
  make_option("--path.chr",          type = "character", default = NULL,         help = "Path to directory with chromosomes"),
  make_option("--path.gfa",          type = "character", default = NULL,         help = "Path to gfa dir"),
  make_option("--path.features.msa", type = "character", default = NULL,         help = "Path to msa dir (features)"),
  make_option("--path.tmp",          type = "character", default = NULL,         help = "Path to the folder for temporary raw sequences"),
  make_option("--aln.type",          type = "character", default = aln.type.msa, help = "Type of alignment ('pan', 'ref', 'extra1', etc)"),
  make_option("--sim",               type = "integer",   default = 70,           help = "Similarity (%) below which a divergent region is one bubble"),
  make_option("--len.min",           type = "integer",   default = 50,           help = "Minimal length of a divergent region"),
  make_option("--len.win",           type = "integer",   default = 0,            help = "Length of the window in stage 2 (0 - automatic)"),
  make_option("--cores",             type = "integer",   default = 1,            help = "Number of cores to use for parallel processing"),
  make_option("--log.level",         type = "character", default = NULL,         help = "Level of log to be shown on the screen"),
  make_option("--path.log", type = "character", default = NULL, help = "Path for log files")
);

opt_parser = OptionParser(option_list=option_list);
opt = parse_args(opt_parser, args = args);

# ***********************************************************************
# ---- Logging ----

source(system.file("utils/chunk_logging.R", package = "pannagram")) # a common code for all R logging

# ***********************************************************************
# ---- Variables ----

num.cores <- opt$cores

sim = opt$sim / 100
len.min = opt$len.min

gap.raw = charToRaw('-')

# Complement of raw nucleotides (the same as in analys_02_seq_cons.R)
compl.raw = as.raw(0:255)
compl.raw[utf8ToInt('ACGTRYSWKMBDHVN') + 1] = charToRaw('TGCAYRSWMKVHDBN')

# ***********************************************************************
# ---- Paths ----

path.gfa <- opt$path.gfa
if (!dir.exists(path.gfa)) dir.create(path.gfa)
if (!dir.exists(path.gfa)) stop("The output folder was not created")

path.features.msa <- opt$path.features.msa
if(!dir.exists(path.features.msa)) stop('features/msa dir does not exist')

path.chr <- opt$path.chr
if(!dir.exists(path.chr)) stop('intermediate/chromosomes dir does not exist')

path.tmp <- opt$path.tmp
if(is.null(path.tmp)) path.tmp = paste0(path.gfa, 'tmp_gfa/')
if(!dir.exists(path.tmp)) dir.create(path.tmp, recursive = TRUE)
if(!dir.exists(path.tmp)) stop('Temporary folder was not created')

# ***********************************************************************
# ---- Combinations of chromosomes ----

aln.type = opt$aln.type

ref.name <- opt$ref
if(is.null(ref.name) || ref.name == "NULL") ref.name <- ''

source(system.file("utils/chunk_combinations.R", package = "pannagram"))

file.gfa = paste0(path.gfa, 'pangen', ref.suff, seq.suff, '.gfa')

# ***********************************************************************
# ---- Accessions and lengths of the pangenome ----

combs = list()
for(s.comb in s.combinations){
  file.comb = paste0(path.features.msa, aln.pref, s.comb, ref.suff, '.h5')
  accessions = h5AccNames(file.comb)
  if(ref.name %in% accessions){
    accessions = c(ref.name, setdiff(accessions, ref.name))
  }
  len.pan = unique(sapply(accessions, function(acc.tmp) h5AccLen(file.comb, acc.tmp)))
  if(length(len.pan) != 1) stop(paste('Accessions have different lengths of the pangenome in', file.comb))
  combs[[s.comb]] = list(file.comb = file.comb, accessions = accessions, len.pan = len.pan)
}

file.raw <- function(s.comb, acc.tmp) paste0(path.tmp, s.comb, ref.suff, seq.suff, '__', acc.tmp, '.raw')
file.pos <- function(s.comb, acc.tmp) paste0(path.tmp, s.comb, ref.suff, seq.suff, '__', acc.tmp, '.pos')

# Cluster for all stages
if(num.cores > 1){
  myCluster <- makeCluster(num.cores, type = "PSOCK")
  registerDoParallel(myCluster)
  `%loop%` = `%dopar%`
} else {
  `%loop%` = `%do%`
}

# ***********************************************************************
# ---- Stage 1: sequences and positions of accessions on the pangenome axis ----

pokaz('Stage 1: sequences of accessions..', file=file.log.main, echo=echo.main)

tasks = do.call(rbind, lapply(names(combs), function(s.comb)
  data.frame(s.comb = s.comb, acc = combs[[s.comb]]$accessions)))
tasks$file.raw = file.raw(tasks$s.comb, tasks$acc)
tasks$file.pos = file.pos(tasks$s.comb, tasks$acc)

# Names of chromosomes are taken from the fasta files
tasks$chr.name = foreach(i.task = 1:nrow(tasks), .packages = c('rhdf5', 'crayon', 'pannagram'),
                         .combine = c) %loop% {
  s.comb = tasks$s.comb[i.task]
  acc.tmp = tasks$acc[i.task]
  file.comb = combs[[s.comb]]$file.comb
  len.pan = combs[[s.comb]]$len.pan

  q.chrs = strsplit(s.comb, '_')[[1]]
  q.chr = if(acc.tmp == ref.name) q.chrs[2] else q.chrs[1]
  file.chr = paste0(path.chr, acc.tmp, '_chr', q.chr, '.fasta')
  if(!file.exists(file.chr)) stop(paste0('Chromosomal file was not found', file.chr))

  genome = readFasta(file.chr)
  chr.name = names(genome)[1]
  genome = charToRaw(toupper(genome[1]))
  ivl = h5IvlRead(file.comb, acc.tmp)

  if((nrow(ivl) > 0) && (max(ivl$acc.beg + (ivl$delta > 0) * (ivl$len - 1)) > length(genome))) {
    stop('Length of the genome is shorter than the index involved')
  }

  # Reverse intervals go down the genome and are complemented
  s = rep(gap.raw, len.pan)
  x = genome[sequence(ivl$len, from = ivl$acc.beg, by = ivl$delta)]
  idx.mins = rep(ivl$delta < 0, ivl$len)
  x[idx.mins] = compl.raw[as.integer(x[idx.mins]) + 1]
  s[sequence(ivl$len, from = ivl$pan.beg)] = x
  writeBin(s, tasks$file.raw[i.task])

  # Signed positions, as in the legacy vector: neighbours in the genome differ by 1
  writeBin(as.integer(ivlToVec(ivl, len.pan)), tasks$file.pos[i.task], size = 4)

  rm(genome, ivl, s, x, idx.mins)
  gc()
  chr.name
}

# ***********************************************************************
# ---- Stage 2: segments by windows ----

pokaz('Stage 2: segments..', file=file.log.main, echo=echo.main)

# Part of the raw sequence
readRawWin <- function(file, p.beg, p.end){
  con = file(file, 'rb')
  on.exit(close(con))
  seek(con, p.beg - 1)
  readBin(con, raw(), p.end - p.beg + 1)
}

# Part of the positions
readPosWin <- function(file, p.beg, p.end){
  con = file(file, 'rb')
  on.exit(close(con))
  seek(con, (p.beg - 1) * 4)
  readBin(con, integer(), p.end - p.beg + 1, size = 4)
}

# Divergent regions: neighbouring sites (runs of variable positions) with the same groups
# of accessions, where the similarity (shared positions / (shared + mismatches)) is lower than `sim`.
# Returns rows of the regions and groups of accessions in them.
getDivergent <- function(m, k, pres, sim, len.min){
  n = nrow(k)
  n.acc = ncol(k)
  n.k = max(k, na.rm = T)

  # Core positions: all accessions, one nucleotide; mismatches: two nucleotides or more
  n.nt = rep(0, n)
  for(i.k in 1:n.k) n.nt = n.nt + (rowSums(k == i.k, na.rm = T) > 0)
  f.core = (rowSums(pres) == n.acc) & (n.nt == 1)

  r = rle(!f.core)
  r.end = cumsum(r$lengths)
  r.beg = r.end - r$lengths + 1
  s.beg = r.beg[r$values]
  s.end = r.end[r$values]
  n.site = length(s.beg)
  if(n.site < 2) return(NULL)
  n.mism = sapply(seq_along(s.beg), function(i) sum(n.nt[s.beg[i]:s.end[i]] >= 2))

  # Alleles of sites and groups of accessions
  alleles = matrix('', n.site, n.acc)
  for(i.acc in 1:n.acc){
    cnt = c(0, cumsum(pres[, i.acc]))
    x = rawToChar(m[pres[, i.acc], i.acc])
    alleles[, i.acc] = substring(x, cnt[s.beg] + 1, cnt[s.end + 1])
  }
  groups = matrix(unlist(lapply(1:n.site, function(i) match(alleles[i, ], alleles[i, ]))),
                  n.site, n.acc, byrow = T)
  s.group = apply(groups, 1, paste0, collapse = ',')

  # Chains of sites with the same groups, divided at the longest shared part until they are divergent
  regions = list()
  splitChain <- function(i, j){
    if(i == j) return(NULL)
    n.shared = sum(s.beg[(i+1):j] - s.end[i:(j-1)] - 1)
    n.mm = sum(n.mism[i:j])
    if((n.shared / (n.shared + n.mm) < sim) && (s.end[j] - s.beg[i] + 1 >= len.min)){
      regions[[length(regions) + 1]] <<- c(i, j)
      return(NULL)
    }
    i.split = i - 1 + which.max(s.beg[(i+1):j] - s.end[i:(j-1)])
    splitChain(i, i.split)
    splitChain(i.split + 1, j)
  }
  f.next = s.group[-1] == s.group[-n.site]
  ch = rle(c(f.next, F))
  ch.end = cumsum(ch$lengths)
  ch.beg = ch.end - ch$lengths + 1
  for(i.ch in which(ch$values)){
    splitChain(ch.beg[i.ch], ch.end[i.ch] + 1)
  }
  if(length(regions) == 0) return(NULL)

  lapply(regions, function(x) list(rows = s.beg[x[1]]:s.end[x[2]], group = groups[x[1], ]))
}

# Nodes of a window: rows - positions, columns - accessions.
# A node is (row, k), k - index of the nucleotide in `codes`;
# in divergent regions every group of accessions has its own nodes.
# Returns the segments (sequences) and runs of accessions through them.
getSegments <- function(m, g, sim, len.min){
  n = nrow(m)
  n.acc = ncol(m)
  pres = g != 0
  codes = sort(unique(as.integer(m[pres])))
  k = matrix(match(as.integer(m), codes), n, n.acc)
  k[!pres] = NA

  # Nodes of groups in divergent regions
  regions = getDivergent(m, k, pres, sim, len.min)
  n.nt = length(codes)
  n.group = 1
  for(reg in regions){
    k[reg$rows, ] = k[reg$rows, ] + rep(n.nt * (reg$group - 1), each = length(reg$rows))
    n.group = max(n.group, reg$group)
  }
  n.k = n.nt * n.group

  # Neighbours of every position in the genome of every accession
  nxt = matrix(NA_integer_, n, n.acc)
  prv = matrix(NA_integer_, n, n.acc)
  for(i.acc in 1:n.acc){
    idx = which(pres[, i.acc])
    if(length(idx) < 2) next
    i1 = idx[-length(idx)]
    i2 = idx[-1]
    adj = g[i2, i.acc] == g[i1, i.acc] + 1
    nxt[i1[adj], i.acc] = i2[adj]
    prv[i2[adj], i.acc] = i1[adj]
  }

  # Node of the neighbour, NA if there is no neighbour in the window
  nodeOf <- function(r, i.acc) (r - 1) * n.k + k[cbind(r, i.acc)]
  key.nxt = matrix(NA_real_, n, n.acc)
  key.prv = matrix(NA_real_, n, n.acc)
  for(i.acc in 1:n.acc){
    idx = which(!is.na(nxt[, i.acc]))
    key.nxt[idx, i.acc] = nodeOf(nxt[idx, i.acc], i.acc)
    idx = which(!is.na(prv[, i.acc]))
    key.prv[idx, i.acc] = nodeOf(prv[idx, i.acc], i.acc)
  }

  # A node is ok in one direction, if all its accessions have the same neighbour
  nodeOk <- function(key){
    key.rep = matrix(NA_real_, n, n.k)
    for(i.acc in 1:n.acc){
      rows = which(pres[, i.acc])
      key.rep[cbind(rows, k[rows, i.acc])] = key[rows, i.acc]
    }
    node.bad = matrix(F, n, n.k)
    for(i.acc in 1:n.acc){
      rows = which(pres[, i.acc])
      idx = cbind(rows, k[rows, i.acc])
      x = key[rows, i.acc]
      x.rep = key.rep[idx]
      bad = is.na(x) | is.na(x.rep)
      bad[!bad] = x[!bad] != x.rep[!bad]
      node.bad[idx] = node.bad[idx] | bad
    }
    !node.bad
  }
  ok.fwd = nodeOk(key.nxt)
  ok.bwd = nodeOk(key.prv)

  # Runs of accessions: a new segment starts where the link is not merged
  seg.node = matrix(NA_real_, n, n.k)
  runs = list()
  for(i.acc in 1:n.acc){
    idx = which(pres[, i.acc])
    if(length(idx) == 0) next
    i1 = idx[-length(idx)]
    i2 = idx[-1]
    mrg = !is.na(nxt[i1, i.acc])
    mrg[mrg] = ok.fwd[cbind(i1[mrg], k[i1[mrg], i.acc])] & ok.bwd[cbind(i2[mrg], k[i2[mrg], i.acc])]
    f.beg = c(TRUE, !mrg)
    r.beg = idx[f.beg]
    run.len = diff(c(which(f.beg), length(idx) + 1))
    key.beg = nodeOf(r.beg, i.acc)
    seg.node[cbind(idx, k[idx, i.acc])] = rep(key.beg, run.len)
    runs[[i.acc]] = data.frame(i.acc = i.acc, key = key.beg, g = g[r.beg, i.acc], len = run.len)
  }
  runs = do.call(rbind, runs)

  # Sequences of segments
  idx = which(!is.na(seg.node), arr.ind = TRUE)
  key = seg.node[idx]
  ord = order(key, idx[,1])
  key = key[ord]
  s = rawToChar(as.raw(codes[(idx[ord, 2] - 1) %% n.nt + 1]))
  keys = unique(key)
  seg.len = tabulate(match(key, keys), length(keys))
  seg.end = cumsum(seg.len)
  seg.seq = substring(s, seg.end - seg.len + 1, seg.end)

  # Runs: segments, the first position in the genome and the strand
  runs$seg = match(runs$key, keys)
  runs$strand = sign(runs$g)
  runs$g.min = ifelse(runs$g > 0, runs$g, abs(runs$g) - runs$len + 1)

  list(seq = seg.seq, runs = runs[, c('i.acc', 'seg', 'g.min', 'len', 'strand')],
       len.div = sapply(regions, function(x) length(x$rows)))
}

# ***********************************************************************
# ---- Stage 3: GFA ----

# Header: the reference sample for vg
gfa.head = 'H\tVN:Z:1.1'
if(ref.name != '') gfa.head = paste0(gfa.head, '\tRS:Z:', ref.name)
writeLines(gfa.head, file.gfa)

n.seg.total = 0
for(s.comb in names(combs)){
  pokaz('* Combination', s.comb, file=file.log.main, echo=echo.loop)
  accessions = combs[[s.comb]]$accessions
  len.pan = combs[[s.comb]]$len.pan
  files.raw = file.raw(s.comb, accessions)
  files.pos = file.pos(s.comb, accessions)
  chr.names = tasks$chr.name[tasks$s.comb == s.comb]
  names(chr.names) = tasks$acc[tasks$s.comb == s.comb]

  # Window: all cores are busy, and not more than 10^7 positions x accessions in memory
  len.win = opt$len.win
  if(len.win <= 0) len.win = max(10^4, min(ceiling(10^7 / length(accessions)), ceiling(len.pan / num.cores)))
  w.beg = seq(1, len.pan, by = len.win)
  w.end = pmin(w.beg + len.win - 1, len.pan)

  res = foreach(i.w = seq_along(w.beg), .packages = c('pannagram')) %loop% {
    m = sapply(files.raw, readRawWin, w.beg[i.w], w.end[i.w])
    g = sapply(files.pos, readPosWin, w.beg[i.w], w.end[i.w])
    if(is.null(dim(m))) {
      m = matrix(m, nrow = 1)
      g = matrix(g, nrow = 1)
    }
    if(!any(g != 0)) return(NULL)
    getSegments(m, g, sim, len.min)
  }
  res = res[!sapply(res, is.null)]

  # ---- Segments ----
  n.seg = sapply(res, function(x) length(x$seq))
  seg.off = n.seg.total + cumsum(c(0, n.seg[-length(n.seg)]))
  file.gfa.con = file(file.gfa, 'a')
  for(i.w in seq_along(res)){
    writeLines(paste0('S\t', seg.off[i.w] + seq_along(res[[i.w]]$seq), '\t', res[[i.w]]$seq),
               con = file.gfa.con)
  }
  close(file.gfa.con)
  pokaz('Number of segments:', sum(n.seg), file=file.log.main, echo=echo.loop)
  len.div = unlist(lapply(res, `[[`, 'len.div'))
  pokaz('Divergent regions:', length(len.div), ', total length:', sum(len.div), file=file.log.main, echo=echo.loop)

  # ---- Walks of accessions in their own coordinates ----
  runs = do.call(rbind, lapply(seq_along(res), function(i.w) {
    x = res[[i.w]]$runs
    x$seg = x$seg + seg.off[i.w]
    x
  }))
  rm(res)
  runs = runs[order(runs$i.acc, runs$g.min), ]

  # A walk is broken between accessions and where the genome is not covered
  n.run = nrow(runs)
  f.cont = c(FALSE, (runs$i.acc[-1] == runs$i.acc[-n.run]) &
                    (runs$g.min[-1] == runs$g.min[-n.run] + runs$len[-n.run]))
  walk.id = cumsum(!f.cont)

  # Links
  j = which(f.cont)
  lnk = data.frame(s1 = runs$seg[j-1], o1 = runs$strand[j-1], s2 = runs$seg[j], o2 = runs$strand[j])
  # The same link in the other direction: s2- -> s1-
  f.flip = (lnk$s1 > lnk$s2) | ((lnk$s1 == lnk$s2) & (lnk$o1 < 0))
  lnk[f.flip, ] = data.frame(s1 = lnk$s2, o1 = -lnk$o2, s2 = lnk$s1, o2 = -lnk$o1)[f.flip, ]
  lnk = unique(lnk)
  lnk = lnk[order(lnk$s1, lnk$s2), ]
  o.sym = c('-', '+')
  file.gfa.con = file(file.gfa, 'a')
  writeLines(paste0('L\t', lnk$s1, '\t', o.sym[(lnk$o1 > 0) + 1], '\t',
                    lnk$s2, '\t', o.sym[(lnk$o2 > 0) + 1], '\t0M'), con = file.gfa.con)
  close(file.gfa.con)
  pokaz('Number of links:', nrow(lnk), file=file.log.main, echo=echo.loop)

  # Walks: W sample hap seqid beg end walk, beg is 0-based
  w.sym = c('<', '>')
  steps = paste0(w.sym[(runs$strand > 0) + 1], runs$seg)
  walk.beg = !duplicated(walk.id)
  walk.acc = accessions[runs$i.acc[walk.beg]]
  walk.start = runs$g.min[walk.beg] - 1
  walk.end = tapply(runs$g.min + runs$len - 1, walk.id, max)
  walk.str = tapply(steps, walk.id, paste0, collapse = '')
  file.gfa.con = file(file.gfa, 'a')
  writeLines(paste('W', walk.acc, 0, chr.names[walk.acc], walk.start, walk.end, walk.str, sep = '\t'),
             con = file.gfa.con)
  close(file.gfa.con)
  pokaz('Number of walks:', length(walk.str), file=file.log.main, echo=echo.loop)

  n.seg.total = n.seg.total + sum(n.seg)
  rm(runs, lnk, steps, walk.str)
  gc()
}

if(num.cores > 1) stopCluster(myCluster)

# ---- Remove temporary files ----
invisible(file.remove(c(tasks$file.raw, tasks$file.pos)))
if(length(list.files(path.tmp)) == 0) unlink(path.tmp, recursive = TRUE)

pokaz('GFA-file:', file.gfa, file=file.log.main, echo=echo.main)
pokaz('Done.', file=file.log.main, echo=echo.main)
