# Translocation check on the final pangenome
# Translocation is a block of unique sequence, which is at locus X in some genomes
# and at locus Y in other genomes, one copy per genome.
#
# Output: trans_<comb>.h5 - the new alignment, where intra-chromosomal translocations are in the columns of X,
#         with the events in the group trans/; and trans_events.tsv
#
# Genotypes: 1 - X, 2 - moved (M), 0 - absent, 3 - duplication (D), 4 - mixed, -1 - no information
# Classes:   1 - TRANS, 2 - DUP, 3 - AMBIG, 4 - MOBILE (independent insertions)

suppressMessages({
  library(optparse)
  library(crayon)
  library(rhdf5)
})

source(system.file("utils/utils.R", package = "pannagram"))
source(system.file("utils/interval_func.R", package = "pannagram"))
source(system.file("pangen/synteny_func.R", package = "pannagram"))
source(system.file("pangen/trans_func.R", package = "pannagram"))

# ***********************************************************************
# ---- Command line arguments ----

args = commandArgs(trailingOnly=TRUE)

option_list <- list(
  make_option("--path.cons",        type = "character", default = NULL, help = "Path to the pangenome alignments"),
  make_option("--path.chromosomes", type = "character", default = NULL, help = "Path to chromosomes"),
  make_option("--path.suspect",     type = "character", default = NULL, help = "Path to translocation suspects from the synteny"),
  make_option("--path.work",        type = "character", default = NULL, help = "Path to the folder for BLAST"),
  make_option("--path.out",         type = "character", default = NULL, help = "Path to the folder for trans_events.tsv"),
  make_option("--aln.type.in",      type = "character", default = 'pan',   help = "Alignment type of the input file"),
  make_option("--aln.type.out",     type = "character", default = 'trans', help = "Alignment type of the output file"),
  make_option("--min.len",          type = "integer",   default = 2000, help = "Min length of a candidate region"),
  make_option("--part.len",         type = "integer",   default = 1000, help = "Length of parts"),
  make_option("--min.anchor",       type = "integer",   default = 2,    help = "Min number of unique parts in a moved block"),
  make_option("--max.parts",        type = "integer",   default = 2000, help = "Max number of parts in a candidate region"),
  make_option("--p.ident",          type = "integer",   default = 85,   help = "Percent identity for BLAST"),
  make_option("--cores",            type = "integer",   default = 1,    help = "Number of cores to use for parallel processing"),
  make_option("--path.log",         type = "character", default = NULL, help = "Path for log files"),
  make_option("--log.level",        type = "character", default = NULL, help = "Level of log to be shown on the screen")
)

opt_parser = OptionParser(option_list=option_list);
opt = parse_args(opt_parser, args = args);

# ***********************************************************************
# ---- Logging ----
source(system.file("utils/chunk_logging.R", package = "pannagram")) # a common code for all R logging

# ---- HDF5 ----
source(system.file("utils/chunk_hdf5.R", package = "pannagram")) # a common code for variables in hdf5-files

# ***********************************************************************
# ---- Values of parameters ----

num.cores <- opt$cores

path.cons <- ifelse(!is.null(opt$path.cons), opt$path.cons, stop('Folder with the pangenome is not specified'))
path.chr  <- ifelse(!is.null(opt$path.chromosomes), opt$path.chromosomes, stop('Folder with chromosomes is not specified'))
path.work <- ifelse(!is.null(opt$path.work), opt$path.work, stop('Working folder is not specified'))
path.out  <- ifelse(!is.null(opt$path.out), opt$path.out, path.cons)
path.suspect <- opt$path.suspect

if(!dir.exists(path.work)) dir.create(path.work, recursive = T)
path.db = paste0(path.work, 'db/')
if(!dir.exists(path.db)) dir.create(path.db)

aln.type.in = opt$aln.type.in
aln.type.out = opt$aln.type.out

min.len = opt$min.len
part.len = opt$part.len
min.anchor = opt$min.anchor
max.parts = opt$max.parts
p.ident = opt$p.ident

slack = 5000       # a copy closer than (length of the region + slack) to the syntenic flanks is at X
tol.y = 20000      # runs with Y closer than this are one event

geno.codes = c('1' = 'X', '2' = 'M', '0' = '0', '3' = 'D', '4' = '?', '-1' = '.')

# ***********************************************************************
# ---- Read the pangenome ----

files = list.files(path.cons, pattern = paste0('^', aln.type.in, '_\\d+_\\d+\\.h5$'))
if(length(files) == 0) stop(paste('No files', aln.type.in, 'in', path.cons))

combs = sub('\\.h5$', '', sub(paste0('^', aln.type.in, '_'), '', files))
chr.of = setNames(as.integer(sapply(strsplit(combs, '_'), `[`, 1)), combs)
comb.of = setNames(combs, chr.of[combs])

pokaz('Combinations:', combs, file=file.log.main, echo=echo.main)

pan = list()
for(s.comb in combs){
  file.comb = paste0(path.cons, aln.type.in, '_', s.comb, '.h5')
  accs = h5AccNames(file.comb)
  pan[[s.comb]] = list(len = h5PanLenAny(file.comb, accs[1]),
                       accs = accs,
                       ivl = setNames(lapply(accs, function(acc) h5IvlReadAny(file.comb, acc)), accs))
}
accessions = unique(unlist(lapply(pan, `[[`, 'accs')))

pokaz('Accessions:', accessions, file=file.log.main, echo=echo.main)

# ***********************************************************************
# ---- BLAST databases ----

# Chromosome name in the database is its number
for(acc in accessions){
  file.db = paste0(path.db, acc, '.fasta')
  if(file.exists(paste0(file.db, '.nsq'))) next

  for(i.chr in sort(unique(chr.of))){
    file.chr = paste0(path.chr, acc, '_chr', i.chr, '.fasta')
    if(!file.exists(file.chr)) next
    s.chr = readFasta(file.chr)
    names(s.chr) = i.chr
    writeFasta(s.chr, file.db, append = (i.chr != min(chr.of)))
  }
  system2('makeblastdb', c('-in', file.db, '-dbtype', 'nucl'), stdout = F, stderr = F)
}

# ***********************************************************************
# ---- MAIN program body ----

runs.all = list()
parts.all = list()
st.all = list()

for(s.comb in combs){
  i.chr = unname(chr.of[s.comb])
  P = pan[[s.comb]]
  pokaz('Chromosome', i.chr, 'length of the pangenome', P$len, file=file.log.main, echo=echo.main)

  # ---- Candidate regions ----
  # Some accessions have no sequence there, others have
  r.absent = list()
  for(acc in P$accs){
    r = absentRanges(P$ivl[[acc]], P$len)
    r.absent[[acc]] = r[(r$end - r$beg + 1) >= min.len,,drop=F]
  }
  r.absent = do.call(rbind, r.absent)
  if(is.null(r.absent)) r.absent = data.frame(beg = numeric(0), end = numeric(0))
  loci = rangesMerge(r.absent$beg, r.absent$end)

  r.cov = lapply(P$accs, function(acc) ivlCoverage(P$ivl[[acc]]))

  pokaz('Candidate regions:', nrow(loci), 'total length', rangesLen(loci), file=file.log.main, echo=echo.main)

  # ---- Parts ----
  # From the accession, which covers the region the best (donor), in the pangenome orientation
  parts = list()
  for(i.l in seq_len(nrow(loci))){
    b = loci$beg[i.l]
    e = loci$end[i.l]

    len.cov = sapply(r.cov, overlapLen, b, e)
    if(max(len.cov) < min.len) next
    donor = P$accs[which.max(len.cov)]

    v = ivlToVecRange(P$ivl[[donor]], b, e)
    pos = which(v != 0)
    i.part = (seq_along(pos) - 1) %/% part.len

    # Long regions: evenly spaced parts
    if(max(i.part) + 1 > max.parts) {
      i.keep = unique(round(seq(0, max(i.part), length.out = max.parts)))
      pos = pos[i.part %in% i.keep]
      i.part = i.part[i.part %in% i.keep]
    }

    val = v[pos]
    x = data.frame(n = as.numeric(tapply(val, i.part, length)),
                   sg = as.numeric(tapply(sign(val), i.part, function(s) ifelse(all(s == s[1]), s[1], 0))),
                   lo = as.numeric(tapply(abs(val), i.part, min)),
                   hi = as.numeric(tapply(abs(val), i.part, max)),
                   pan.beg = b - 1 + as.numeric(tapply(pos, i.part, min)),
                   pan.end = b - 1 + as.numeric(tapply(pos, i.part, max)))
    x = x[(x$sg != 0) & (x$n >= part.len / 2) & ((x$hi - x$lo + 1) <= 1.5 * x$n),,drop=F]
    if(nrow(x) == 0) next

    x$locus = i.l
    x$donor = donor
    parts[[length(parts) + 1]] = x
  }
  parts = do.call(rbind, parts)
  if(is.null(parts)){
    parts = data.frame(n = numeric(0), sg = numeric(0), lo = numeric(0), hi = numeric(0),
                       pan.beg = numeric(0), pan.end = numeric(0), locus = integer(0), donor = character(0))
  }
  parts$id = sprintf('c%sp%d', i.chr, seq_len(nrow(parts)))  # empty for no parts, unlike paste0
  parts$locus.beg = loci$beg[parts$locus]
  parts$locus.end = loci$end[parts$locus]

  pokaz('Number of parts:', nrow(parts), file=file.log.main, echo=echo.main)

  s.parts = rep('', nrow(parts))
  for(donor in unique(parts$donor)){
    idx = which(parts$donor == donor)
    s.chr = readFasta(paste0(path.chr, donor, '_chr', i.chr, '.fasta'))
    s.parts[idx] = toupper(substring(s.chr, parts$lo[idx], parts$hi[idx]))
    idx = idx[parts$sg[idx] < 0]
    if(length(idx) > 0) s.parts[idx] = revComplSeq(s.parts[idx])
  }
  names(s.parts) = parts$id
  rmSafe(s.chr)

  # ---- BLAST ----
  # First: against the donor only. Parts with >= 3 copies in the donor are repeats, they are not BLASTed further.
  # Second: against all genomes.
  # States of parts: 0 - no copy, X - one copy at X, M - one copy elsewhere, D - two copies (at X and elsewhere), R - repeat

  st = matrix('R', nrow(parts), length(accessions), dimnames = list(parts$id, accessions))
  hit.chr = matrix(0, nrow(parts), length(accessions), dimnames = list(parts$id, accessions))
  hit.pos = hit.chr
  hit.str = hit.chr

  id.keep = c()
  for(donor in unique(parts$donor)){
    id.donor = parts$id[parts$donor == donor]
    x = blastParts(s.parts[id.donor], paste0(path.db, donor, '.fasta'), path.work, paste0(s.comb, '_donor_', donor),
                   part.len, p.ident, num.cores)
    n.loc = table(factor(x$q, levels = id.donor))
    id.keep = c(id.keep, id.donor[n.loc <= 2])
  }

  pokaz('Parts with <= 2 copies in the donor:', length(id.keep), file=file.log.main, echo=echo.main)

  for(acc in accessions){
    if(length(id.keep) == 0) break
    x = blastParts(s.parts[id.keep], paste0(path.db, acc, '.fasta'), path.work, paste0(s.comb, '_', acc),
                   part.len, p.ident, num.cores)

    # At X: close to the flanks of the region in the accession
    if(acc %in% P$accs){
      ivl = P$ivl[[acc]]
    } else {
      ivl = ivlEmpty()
    }
    pos.prev = abs(ivlPrevAt(ivl, parts$pan.end))
    pos.next = abs(ivlNextAt(ivl, parts$pan.beg))
    w = (parts$locus.end - parts$locus.beg + 1) + slack
    k = match(x$q, parts$id)
    x.mid = (x$lo + x$hi) / 2
    x$atX = (x$s == i.chr) & (((pos.prev[k] > 0) & (abs(x.mid - pos.prev[k]) <= w[k])) |
                              ((pos.next[k] > 0) & (abs(x.mid - pos.next[k]) <= w[k])))

    n.loc = as.numeric(table(factor(x$q, levels = parts$id)))
    n.atX = as.numeric(table(factor(x$q[x$atX], levels = parts$id)))

    s.acc = rep('R', nrow(parts))
    s.acc[n.loc == 0] = '0'
    s.acc[(n.loc == 1) & (n.atX == 1)] = 'X'
    s.acc[(n.loc == 1) & (n.atX == 0)] = 'M'
    s.acc[(n.loc == 2) & (n.atX == 1)] = 'D'
    s.acc[!(parts$id %in% id.keep)] = 'R'
    st[, acc] = s.acc

    # Position of the copy elsewhere
    x = x[!x$atX,,drop=F]
    x = x[!duplicated(x$q),,drop=F]
    k = match(x$q, parts$id)
    hit.chr[k, acc] = as.numeric(x$s)
    hit.pos[k, acc] = (x$lo + x$hi) / 2
    hit.str[k, acc] = x$str
  }
  rmSafe(s.parts)

  # ---- Informative parts ----
  # No repeats in any accession
  parts$inf = (rowSums(st == 'R') == 0) & (rowSums(st == 'X' | st == 'D') > 0)

  pokaz('Informative parts:', sum(parts$inf), file=file.log.main, echo=echo.main)
  saveRDS(list(parts = parts, st = st, hit.chr = hit.chr, hit.pos = hit.pos, hit.str = hit.str),
          paste0(path.work, 'states_', s.comb, '.rds'))

  # ---- Moved runs ----
  # Informative M-parts of an accession, which are collinear in its genome
  runs = list()
  for(acc in accessions){
    for(i.l in unique(parts$locus[parts$inf])){
      idx = which(parts$inf & (parts$locus == i.l))
      idx = idx[order(parts$pan.beg[idx])]
      s.l = st[idx, acc]
      if(sum(s.l == 'M') < min.anchor) next

      # Split into runs
      i.run = rep(0, length(idx))
      n.run = 0
      for(j in seq_along(idx)){
        if(s.l[j] != 'M') next
        p = idx[j]
        if((j == 1) || (i.run[j-1] == 0)) {
          n.run = n.run + 1
        } else {
          q = idx[j-1]
          d.pan = parts$pan.beg[p] - parts$pan.beg[q]
          d.acc = hit.pos[p, acc] - hit.pos[q, acc]
          if((hit.chr[p, acc] != hit.chr[q, acc]) |
             (hit.str[p, acc] != hit.str[q, acc]) |
             (abs(d.acc - hit.str[q, acc] * d.pan) > 2 * part.len + 0.5 * d.pan)) n.run = n.run + 1
        }
        i.run[j] = n.run
      }

      for(i.r in unique(i.run[i.run != 0])){
        p = idx[i.run == i.r]
        if(length(p) < min.anchor) next
        runs[[length(runs) + 1]] = data.frame(acc = acc, comb = s.comb, x.chr = i.chr, locus = i.l,
                                              x.beg = min(parts$pan.beg[p]), x.end = max(parts$pan.end[p]),
                                              y.chr = hit.chr[p[1], acc],
                                              y.beg = min(hit.pos[p, acc]) - part.len / 2,
                                              y.end = max(hit.pos[p, acc]) + part.len / 2,
                                              strand = hit.str[p[1], acc], n.parts = length(p), aligned = 0)
      }
    }
  }
  runs = do.call(rbind, runs)

  pokaz('Moved runs:', ifelse(is.null(runs), 0, nrow(runs)), file=file.log.main, echo=echo.main)

  # ---- Blocks aligned out of order ----
  runs.aln = do.call(rbind, lapply(P$accs, function(acc) alignedMoves(P$ivl[[acc]], acc, s.comb, i.chr, min.len, part.len)))

  pokaz('Blocks aligned out of order:', ifelse(is.null(runs.aln), 0, nrow(runs.aln)), file=file.log.main, echo=echo.main)

  runs = rbind(runs, runs.aln)
  if(!is.null(runs)) runs.all[[s.comb]] = runs
  parts.all[[s.comb]] = parts
  st.all[[s.comb]] = st
}

# ***********************************************************************
# ---- Events ----

runs = do.call(rbind, runs.all)
events = NULL
if(!is.null(runs)){

  # Y in the pangenome coordinates
  runs$y.pan.beg = 0
  runs$y.pan.end = 0
  for(i in 1:nrow(runs)){
    s.comb.y = comb.of[as.character(runs$y.chr[i])]
    if(is.na(s.comb.y)) next
    if(!(runs$acc[i] %in% pan[[s.comb.y]]$accs)) next
    y = panNear(pan[[s.comb.y]]$ivl[[runs$acc[i]]], c(runs$y.beg[i], runs$y.end[i]))
    runs$y.pan.beg[i] = min(y)
    runs$y.pan.end[i] = max(y)
  }

  # Clustering of runs: overlapping X, the same Y and strand
  n = nrow(runs)
  i.cl = 1:n
  getCluster <- function(i){
    while(i.cl[i] != i) i = i.cl[i]
    return(i)
  }
  if(n > 1) for(i in 1:(n-1)) for(j in (i+1):n){
    if(runs$x.chr[i] != runs$x.chr[j]) next
    if(runs$y.chr[i] != runs$y.chr[j]) next
    if(runs$strand[i] != runs$strand[j]) next
    len.ovlp = min(runs$x.end[i], runs$x.end[j]) - max(runs$x.beg[i], runs$x.beg[j]) + 1
    if(len.ovlp < 0.5 * min(runs$x.end[i] - runs$x.beg[i], runs$x.end[j] - runs$x.beg[j]) + 1) next
    tol.ij = max(tol.y, 0.1 * min(runs$x.end[i] - runs$x.beg[i], runs$x.end[j] - runs$x.beg[j]))   # long blocks: Y is less precise
    len.gap = max(runs$y.pan.beg[i], runs$y.pan.beg[j]) - min(runs$y.pan.end[i], runs$y.pan.end[j])
    if(len.gap > tol.ij) next
    i.cl[getCluster(j)] = getCluster(i)
  }
  runs$event = sapply(1:n, getCluster)
  runs$event = as.integer(factor(runs$event, levels = unique(runs$event)))
  saveRDS(runs, paste0(path.work, 'runs.rds'))

  # Genotypes
  events = list()
  geno = list()
  for(i.e in sort(unique(runs$event))){
    r = runs[runs$event == i.e,,drop=F]
    s.comb = r$comb[1]
    x.beg = min(r$x.beg)
    x.end = max(r$x.end)
    parts = parts.all[[s.comb]]
    st = st.all[[s.comb]]
    idx = which(parts$inf & (parts$pan.beg >= x.beg) & (parts$pan.end <= x.end))

    g = setNames(rep(-1, length(accessions)), accessions)
    for(acc in accessions){
      if(acc %in% r$acc){
        g[acc] = 2
        next
      }
      # No informative parts (aligned blocks): by coverage
      if(length(idx) == 0){
        if(acc %in% pan[[s.comb]]$accs){
          len.cov = overlapLen(ivlCoverage(pan[[s.comb]]$ivl[[acc]]), x.beg, x.end)
          g[acc] = (len.cov >= 0.5 * (x.end - x.beg + 1)) * 1
        }
        next
      }
      cnt = table(factor(st[idx, acc], levels = c('X', '0', 'D', 'M')))
      g[acc] = c(1, 0, 3, 4)[which.max(cnt)]
    }

    n.X = sum(g == 1)
    n.M = sum(g == 2)
    n.D = sum(g == 3)
    if(n.D > 0){
      s.class = 2
    } else if((n.M > 0) & (n.X > 0)){
      s.class = 1
    } else {
      s.class = 3
    }

    events[[i.e]] = data.frame(x.chr = r$x.chr[1], x.beg = x.beg, x.end = x.end,
                               y.chr = r$y.chr[1],
                               y.beg = round(median(r$y.pan.beg)),
                               y.end = round(median(r$y.pan.end)),
                               strand = r$strand[1], n.anchor = max(r$n.parts), aligned = max(r$aligned),
                               class = s.class, n.X = n.X, n.M = n.M, n.0 = sum(g == 0), n.D = n.D, n.mix = sum(g == 4),
                               both.sides = 0, from.synteny = 0)
    geno[[i.e]] = g
  }
  events = do.call(rbind, events)
  geno = do.call(rbind, geno)

  # ---- Mirror events ----
  # The same event is found from X and from Y, if the moved copy is in the pangenome at Y.
  # The genomes moved in one event are the genomes at X in the other one.
  # The event with more genomes at X remains.

  isNear <- function(b1, e1, b2, e2) (min(e1, e2) - max(b1, b2)) > -tol.y

  idx.drop = rep(F, nrow(events))
  if(nrow(events) > 1) for(i in 1:(nrow(events)-1)) for(j in (i+1):nrow(events)){
    if(idx.drop[i] | idx.drop[j]) next
    if((events$x.chr[i] != events$y.chr[j]) | (events$y.chr[i] != events$x.chr[j])) next
    if(!isNear(events$x.beg[i], events$x.end[i], events$y.beg[j], events$y.end[j])) next
    if(!isNear(events$y.beg[i], events$y.end[i], events$x.beg[j], events$x.end[j])) next

    idx.known = (geno[i,] %in% c(1, 2)) & (geno[j,] %in% c(1, 2))
    if(!setequal(which(idx.known & (geno[i,] == 2)), which(idx.known & (geno[j,] == 1)))) next
    if(!setequal(which(idx.known & (geno[j,] == 2)), which(idx.known & (geno[i,] == 1)))) next

    if(events$n.X[i] != events$n.X[j]){
      k = ifelse(events$n.X[i] > events$n.X[j], j, i)
    } else {
      k = ifelse(events$n.anchor[i] >= events$n.anchor[j], j, i)
    }
    idx.drop[k] = T
    events$both.sides[setdiff(c(i, j), k)] = 1
  }

  idx.keep = which(!idx.drop)
  events = events[idx.keep,,drop=F]
  geno = geno[idx.keep,,drop=F]
  runs = runs[runs$event %in% idx.keep,,drop=F]
  runs$event = match(runs$event, idx.keep)
  events$id = 1:nrow(events)

  pokaz('Events:', nrow(events),
        'TRANS:', sum(events$class == 1),
        'DUP:', sum(events$class == 2),
        'mirror events removed:', sum(idx.drop), file=file.log.main, echo=echo.main)
  
  # ---- Mobile elements ----
  # Translocation: every genome has the block (at X or at Y) and only two loci are involved.
  # If some genomes have no block at all, or have it at a third place, these are independent insertions.
  # Events, which move the same sequence (X or Y of one event is X or Y of another one, 
  # reciprocal overlap >= 80% for X and X, >= 50% with Y), are one family; a family with more than two loci is mobile.
  
  events$class[(events$class == 1) & ((events$n.0 > 0) | (events$n.mix > 0))] = 4
  
  loci = rbind(data.frame(chr = events$x.chr, beg = events$x.beg, end = events$x.end, i.e = 1:nrow(events)),
               data.frame(chr = events$y.chr, beg = events$y.beg, end = events$y.end, i.e = 1:nrow(events)))
  
  isShared <- function(i, j){
    l.i = loci[loci$i.e == i,]
    l.j = loci[loci$i.e == j,]
    for(k in 1:2) for(m in 1:2){
      if(l.i$chr[k] != l.j$chr[m]) next
      if(min(l.i$end[k] - l.i$beg[k], l.j$end[m] - l.j$beg[m]) + 1 < part.len) next   # points are not compared
      len.ovlp = min(l.i$end[k], l.j$end[m]) - max(l.i$beg[k], l.j$beg[m]) + 1
      len.max = max(l.i$end[k] - l.i$beg[k], l.j$end[m] - l.j$beg[m]) + 1
      p.ovlp = ifelse((k == 1) & (m == 1), 0.8, 0.5)   # Y is less precise than X
      if(len.ovlp >= p.ovlp * len.max) return(T)
    }
    return(F)
  }
  
  g.edges = c()
  if(nrow(events) > 1) for(i in 1:(nrow(events)-1)) for(j in (i+1):nrow(events)){
    if(!isShared(i, j)) next
    g.edges = rbind(g.edges, c(i, j))
  }
  g = igraph::make_empty_graph(n = nrow(events), directed = F)
  if(!is.null(g.edges)) g = igraph::add_edges(g, t(g.edges))
  i.family = igraph::components(g)$membership
  
  # Number of distinct loci in every family
  n.loci = rep(0, max(i.family))
  for(i.f in unique(i.family)){
    l.f = loci[i.family[loci$i.e] == i.f,]
    for(i.chr in unique(l.f$chr)){
      r = l.f[l.f$chr == i.chr,]
      pad = pmax(slack, 0.05 * (r$end - r$beg))
      n.loci[i.f] = n.loci[i.f] + nrow(rangesMerge(r$beg - pad, r$end + pad))
    }
  }
  idx.mobile = (n.loci[i.family] > 2) & (events$class %in% c(1, 4))
  events$class[idx.mobile] = 4
  events$family = i.family
  
  pokaz('After the population check, TRANS:', sum(events$class == 1), 
        'MOBILE:', sum(events$class == 4), file=file.log.main, echo=echo.main)
}

# ***********************************************************************
# ---- Synteny suspects ----

if(!is.null(events) & !is.null(path.suspect)){
  files.sus = list.files(path.suspect, pattern = '_suspect\\.rds$', recursive = T, full.names = T)

  r.sus = list()
  for(file.sus in files.sus){
    ref = basename(dirname(file.sus))
    info = pref2info(sub('_suspect\\.rds$', '', basename(file.sus)))

    x = readRDS(file.sus)
    x = x[x$n.uniq >= min.anchor,,drop=F]
    if(nrow(x) == 0) next

    # X: in the reference
    s.comb.b = comb.of[info$base.chr]
    if(!is.na(s.comb.b) && (ref %in% pan[[s.comb.b]]$accs)){
      p.beg = panNear(pan[[s.comb.b]]$ivl[[ref]], x$r.beg)
      p.end = panNear(pan[[s.comb.b]]$ivl[[ref]], x$r.end)
      r.sus[[length(r.sus) + 1]] = data.frame(chr = as.integer(info$base.chr), beg = pmin(p.beg, p.end), end = pmax(p.beg, p.end))
    }
    # Y: in the accession
    s.comb.q = comb.of[info$query.chr]
    if(!is.na(s.comb.q) && (info$acc %in% pan[[s.comb.q]]$accs)){
      p.beg = panNear(pan[[s.comb.q]]$ivl[[info$acc]], x$q.beg)
      p.end = panNear(pan[[s.comb.q]]$ivl[[info$acc]], x$q.end)
      r.sus[[length(r.sus) + 1]] = data.frame(chr = as.integer(info$query.chr), beg = pmin(p.beg, p.end), end = pmax(p.beg, p.end))
    }
  }
  r.sus = do.call(rbind, r.sus)

  if(!is.null(r.sus)){
    for(i in 1:nrow(events)){
      idx.x = (r.sus$chr == events$x.chr[i]) & (r.sus$end >= events$x.beg[i]) & (r.sus$beg <= events$x.end[i])
      idx.y = (r.sus$chr == events$y.chr[i]) & (r.sus$end >= events$y.beg[i] - part.len) & (r.sus$beg <= events$y.end[i] + part.len)
      events$from.synteny[i] = any(idx.x) * 1 + any(idx.y) * 1   # number of sides found by the synteny
    }
    pokaz('Synteny suspects:', nrow(r.sus) / 2, 'events with them:', sum(events$from.synteny),
          file=file.log.main, echo=echo.main)
  }
}

# ***********************************************************************
# ---- New alignment ----
# Intra-chromosomal translocations: blocks of moved accessions are put into the columns of X.
# Blocks aligned out of order are already there.

ivl.new = lapply(pan, function(x) x$ivl)
if(!is.null(events)){
  events$n.bp = 0
  idx.e = which((events$class == 1) & (events$x.chr == events$y.chr) & (events$aligned == 0))
  
  # Events with less moved accessions first; an event touching X or Y of a processed one is skipped
  idx.e = idx.e[order(events$n.M[idx.e] / events$n.X[idx.e])]
  r.busy = data.frame(chr = numeric(0), beg = numeric(0), end = numeric(0))
  
  for(i.e in idx.e){
    s.comb = comb.of[as.character(events$x.chr[i.e])]
    i.chr = events$x.chr[i.e]
    x.beg = events$x.beg[i.e]
    x.end = events$x.end[i.e]
    
    r.e = data.frame(chr = i.chr, 
                     beg = c(x.beg, events$y.beg[i.e]) - part.len, 
                     end = c(x.end, events$y.end[i.e]) + part.len)
    idx.busy = sapply(1:2, function(k) any((r.busy$chr == r.e$chr[k]) & (r.busy$beg <= r.e$end[k]) & (r.busy$end >= r.e$beg[k])))
    if(any(idx.busy)){
      pokaz('Event', events$id[i.e], 'is skipped: overlaps another event', file=file.log.main, echo=echo.main)
      next
    }
    r.busy = rbind(r.busy, r.e)
    
    # Donor: the accession at X, which covers X the best
    acc.x = accessions[geno[i.e,] == 1]
    acc.x = intersect(acc.x, pan[[s.comb]]$accs)
    if(length(acc.x) == 0) next
    len.cov = sapply(acc.x, function(acc) overlapLen(ivlCoverage(ivl.new[[s.comb]][[acc]]), x.beg, x.end))
    donor = acc.x[which.max(len.cov)]
    s.donor = readFasta(paste0(path.chr, donor, '_chr', i.chr, '.fasta'))
    
    r = runs[runs$event == events$id[i.e],,drop=F]
    for(acc in unique(r$acc)){
      if(!(acc %in% pan[[s.comb]]$accs)) next
      s.acc = readFasta(paste0(path.chr, acc, '_chr', i.chr, '.fasta'))
      y.beg = min(r$y.beg[r$acc == acc])
      y.end = max(r$y.end[r$acc == acc])
      
      x = alignMovedBlock(ivl.new[[s.comb]][[acc]], ivl.new[[s.comb]][[donor]], x.beg, x.end, 
                          s.acc, s.donor, y.beg, y.end, 
                          path.work, paste0(events$id[i.e], '_', acc), part.len, p.ident)
      ivl.new[[s.comb]][[acc]] = x$ivl
      events$n.bp[i.e] = events$n.bp[i.e] + x$n.bp
      
      pokaz('Event', events$id[i.e], 'accession', acc, 'bases put into X:', x$n.bp, 
            file=file.log.main, echo=echo.main)
    }
  }
  rmSafe(s.acc)
  rmSafe(s.donor)
}

# ***********************************************************************
# ---- Save ----
# trans_<comb>.h5: the new alignment (accs/, len) and the events (trans/)

cols.events = c('id', 'x.chr', 'x.beg', 'x.end', 'y.chr', 'y.beg', 'y.end', 'strand', 'n.anchor', 'aligned', 'class',
                'n.X', 'n.M', 'n.0', 'n.D', 'n.mix', 'both.sides', 'from.synteny', 'family', 'n.bp')
cols.moved = c('event', 'pan.beg', 'pan.end', 'acc.chr', 'acc.beg', 'acc.end', 'strand', 'n.parts')
gr.trans = 'trans/'

for(s.comb in combs){
  file.out = paste0(path.cons, aln.type.out, '_', s.comb, '.h5')
  if(file.exists(file.out)) file.remove(file.out)
  
  if(is.null(events)){
    idx = c()
  } else {
    idx = which(events$x.chr == chr.of[s.comb])
  }
  
  suppressMessages({
    h5createFile(file.out)
    h5createGroup(file.out, gr.accs.e)
  })
  
  # Alignment
  for(acc in pan[[s.comb]]$accs){
    h5IvlWrite(file.out, acc, ivl.new[[s.comb]][[acc]], pan[[s.comb]]$len)
  }
  h5PanLenSet(file.out, pan[[s.comb]]$len)
  
  # Events
  suppressMessages({
    h5createGroup(file.out, gr.trans)
    h5write(accessions, file.out, paste0(gr.trans, 'accessions'))
    h5write(cols.events, file.out, paste0(gr.trans, 'events_cols'))
    h5write(cols.moved, file.out, paste0(gr.trans, 'moved_cols'))
    h5write(paste(names(geno.codes), geno.codes, sep = '=', collapse = ' '), file.out, paste0(gr.trans, 'geno_codes'))
    h5write('1=TRANS 2=DUP 3=AMBIG 4=MOBILE', file.out, paste0(gr.trans, 'class_codes'))
    h5write(length(idx), file.out, paste0(gr.trans, 'n_events'))
    
    if(length(idx) > 0){
      h5write(as.matrix(events[idx, cols.events]), file.out, paste0(gr.trans, 'events'))
      h5write(geno[idx,,drop=F], file.out, paste0(gr.trans, 'geno'))
      
      # Moved blocks: pangenome position at X, position in the accession at Y
      h5createGroup(file.out, paste0(gr.trans, 'moved'))
      for(acc in accessions){
        r = runs[(runs$event %in% events$id[idx]) & (runs$acc == acc),,drop=F]
        if(nrow(r) == 0) next
        x = cbind(r$event, r$x.beg, r$x.end, r$y.chr, round(r$y.beg), round(r$y.end), r$strand, r$n.parts)
        h5write(x, file.out, paste0(gr.trans, 'moved/', acc))
      }
    }
  })
  H5close()
}

file.tsv = paste0(path.out, 'trans_events.tsv')
if(!is.null(events)){
  x = events[, cols.events]
  x$class = c('TRANS', 'DUP', 'AMBIG', 'MOBILE')[x$class]
  x$type = ifelse(x$x.chr == x$y.chr, 'intra', 'inter')
  x$len = x$x.end - x$x.beg + 1
  g = geno
  g[] = geno.codes[as.character(geno)]
  x = cbind(x, g)
} else {
  x = data.frame(matrix(nrow = 0, ncol = length(cols.events), dimnames = list(NULL, cols.events)))
}
write.table(x, file.tsv, sep = '\t', quote = F, row.names = F)

pokaz('Done.', file=file.log.main, echo=echo.main)
