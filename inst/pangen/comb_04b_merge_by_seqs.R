suppressMessages({
  library(foreach)
  library(doParallel)
  library(optparse)
  library(crayon)
  library(rhdf5)
  library(pannagram)
})

source(system.file("pangen/comb_func.R", package = "pannagram"))

# ***********************************************************************
# ---- Command line arguments ----

args = commandArgs(trailingOnly=TRUE)

option_list <- list(
  make_option("--path.features.msa", type = "character", default = NULL, help = "Path to msa directory (features)"),
  make_option("--path.inter.msa",    type = "character", default = NULL, help = "Path to msa directory (internal)"),
  make_option("--path.chromosomes",  type = "character", default = NULL, help = "Path to directory with chromosomes"),

  make_option("--len.min.merge",     type = "integer",   default = NULL, help = "Min length of both breaks to be considered; defaults to len.short"),
  make_option("--gap.max.merge",     type = "integer",   default = 5000, help = "Max distance between two breaks"),
  make_option("--len.max.merge",     type = "integer",   default = 25000, help = "Max pangenome span of a merged break (same limit solveLong2 enforces in comb_04)"),
  make_option("--dist.tol",          type = "double",    default = 0.5,   help = "Max gap between two breaks as a share of their length; same meaning as dist.tol in mergeOverlapsTolerance()"),
  make_option("--len.max.sv",        type = "integer",   default = 15000, help = "Breaks longer than this are not merged; same meaning as len.max.sv in mergeOverlapsTolerance()"),
  make_option("--p.ident.merge",     type = "double",    default = 90,   help = "Min percent of identity between two breaks"),
  make_option("--cover.merge",       type = "double",    default = 0.5,  help = "Min coverage of the shorter break"),
  make_option("--member.tol",        type = "double",    default = 0.5,  help = "Min share of the break length for an accession to count"),

  make_option("--cores",             type = "integer",   default = 1,    help = "Number of cores to use for parallel processing"),
  make_option("--path.log",          type = "character", default = NULL, help = "Path for log files"),
  make_option("--log.level",         type = "character", default = NULL, help = "Level of log to be shown on the screen")
)

opt_parser = OptionParser(option_list=option_list)
opt = parse_args(opt_parser, args = args)

#TODO: SHOULD BE PARAMATERS
len.short = 50

# ***********************************************************************
# ---- Logging ----
source(system.file("utils/chunk_logging.R", package = "pannagram")) # a common code for all R logging

# ---- HDF5 ----
source(system.file("utils/chunk_hdf5.R", package = "pannagram")) # a common code for variables in hdf5-files

aln.type.in = aln.type.clean
aln.type.in = paste0(aln.type.in, '_')

# ***********************************************************************
# ---- Values of parameters ----

# Number of cores for parallel processing
num.cores = opt$cores
if(is.null(num.cores)) stop('Wrong number of cores: NULL')
pokaz('Number of cores', num.cores, file=file.log.main, echo=echo.main)
if(num.cores > 1){
  myCluster <- makeCluster(num.cores, type = "PSOCK")
  registerDoParallel(myCluster)
}

# Everything above len.short goes to mafft as a 'long' locus in the next step,
# and that is exactly the set worth a sequence check here. Tying the two
# together keeps the boundary meaningful instead of an arbitrary round number:
# on chr1 a threshold of 300 skipped 789 of 1921 candidate pairs, and 43 of
# those turned out to be real merges spread evenly over 51..299 bp.
len.min.merge = ifelse(is.null(opt$len.min.merge), len.short, opt$len.min.merge)
gap.max.merge = opt$gap.max.merge
# Nothing used to bound the span of a merge here, so a chain of iterations could
# undo what solveLong2 achieved in comb_04 and hand mafft an arbitrarily long locus.
len.max.merge = opt$len.max.merge
# Same distance rule mergeOverlapsTolerance() uses in comb_04: gap.max.merge alone
# lets two short breaks 5 kb apart be joined, which the relative test rejects.
dist.tol      = opt$dist.tol
len.max.sv    = opt$len.max.sv
p.ident.merge = opt$p.ident.merge
cover.merge   = opt$cover.merge
member.tol    = opt$member.tol

# Path with the MSA output (features)
path.features.msa <- opt$path.features.msa
path.inter.msa <- opt$path.inter.msa

if (is.null(path.features.msa) || is.null(path.inter.msa)) {
  stop("Error: both --path.features.msa and --path.inter.msa must be provided")
}

if (!dir.exists(path.features.msa)) stop('Features MSA directory does not exist')
if (!dir.exists(path.inter.msa)) stop('Internal MSA directory does not exist')

# Path to chromosomes
if (is.null(opt$path.chromosomes)) {
  stop("Error: --path.chromosomes must be provided")
}
path.chromosomes <- opt$path.chromosomes

# Every path below is glued with paste0, so a missing trailing slash would turn
# <dir> + 'breaks_ws_' into a sibling file name instead of a file inside <dir>.
addSlash <- function(s.path) {
  if (substr(s.path, nchar(s.path), nchar(s.path)) != '/') s.path <- paste0(s.path, '/')
  return(s.path)
}
path.features.msa <- addSlash(path.features.msa)
path.inter.msa    <- addSlash(path.inter.msa)
path.chromosomes  <- addSlash(path.chromosomes)
path.log          <- addSlash(path.log)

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

# Length of every accession's own piece inside a break.
# Signed difference: on the reverse strand both ends are negative and v.end > v.beg
getLenAcc <- function(v.beg, v.end) {
  len.acc <- v.end - v.beg - 1
  len.acc[(v.beg == 0) | (v.end == 0)] <- 0
  len.acc[len.acc < 0] <- 0
  return(len.acc)
}

# Accessions that substantially occupy a break. An accession contributing a
# couple of nucleotides while all of its sequence sits in the neighbouring break
# is alignment noise, not a second event, so it does not count as a member.
getMembers <- function(len.row, accessions, member.tol) {
  len.max <- max(len.row)
  if (len.max == 0) return(character(0))
  return(accessions[len.row >= member.tol * len.max])
}

# The sequence of a break in the accession that carries the longest piece.
getSeqOfBreak <- function(i.break, acc, v.beg, v.end, genome) {
  p.beg <- v.beg[i.break, acc]
  p.end <- v.end[i.break, acc]
  if (p.beg < 0) {
    p1 <- -p.end + 1
    p2 <- -p.beg - 1
  } else {
    p1 <- p.beg + 1
    p2 <- p.end - 1
  }
  if (p2 < p1) return('')
  s <- substring(genome, p1, p2)
  if (p.beg < 0) {
    s <- stringi::stri_reverse(chartr("ACGTRYSWKMBDHVNXUacgtryswkmbdhvnxu",
                                      "TGCAYRSWMKVHDBNNATGCAYRSWMKVHDBNNA", s))
  }
  return(as.character(s))
}

# Pieces of a merged break. comb_10 clears the whole merged interval, the aligned
# partition between the breaks included, so every accession takes its sequence from
# the outer left flank of the first break to the outer right flank of the last one.
# The flanks are checked as comb_04 checks them. An accession without a valid piece
# is fine only if nothing of it lies inside the interval; otherwise its positions
# would be lost, and such an accession is returned in acc.lost.
getMergedPieces <- function(i.br, j.br, grp, v.beg, flanks.raw, breaks.extra) {
  p.beg <- flanks.raw$raw.beg[i.br, ]
  p.end <- flanks.raw$raw.end[j.br, ]
  # Aligned positions inside the merged interval and own pieces in its breaks
  n.inside <- flanks.raw$cnt.end[j.br, ] - flanks.raw$cnt.beg[i.br, ]
  has.own  <- colSums(v.beg[grp, , drop=FALSE] != 0) > 0

  is.valid <- (p.beg != 0) & (p.end != 0) & (sign(p.beg) == sign(p.end)) & (p.end > p.beg) &
              (flanks.raw$blk.beg[i.br, ] == flanks.raw$blk.end[j.br, ])

  # Long insertions deferred to extra stay out, as in comb_04
  for(acc in intersect(unique(breaks.extra$acc), names(p.beg)[is.valid])){
    br.acc <- breaks.extra[breaks.extra$acc == acc, , drop=FALSE]
    if(any((p.beg[acc] <= br.acc$val.end) & (p.end[acc] >= br.acc$val.beg))) is.valid[acc] <- FALSE
  }

  # More aligned positions inside than the piece can hold: the flanks are not collinear
  len.piece <- p.end - p.beg - 1
  is.valid[is.valid & (n.inside > len.piece)] <- FALSE

  idx.zero <- !is.valid | (len.piece == 0)
  p.beg[idx.zero] <- 0
  p.end[idx.zero] <- 0

  is.lost <- !is.valid & ((n.inside > 0) | has.own)
  return(list(beg = p.beg, end = p.end, acc.lost = names(p.beg)[is.lost]))
}

# Do two sequences look like the same thing? One blastn per pair is what makes
# this step expensive, so the pairs are handed out in chunks and a worker keeps
# reusing the same two temporary files instead of creating a pair per call.
# The shorter sequence counts as covered by the union of all HSPs, not by a single
# one: when one break holds a longer variant of the other -- a full element next to
# its solo LTR, a copy with an internal insertion -- the shorter sequence is matched
# in pieces or twice (once per terminal repeat), and no single HSP reaches the
# threshold although the whole of it lies inside the longer one.
isSameSeq <- function(s1, s2, f1, f2, p.ident.merge, cover.merge) {
  writeLines(c('>s1', s1), f1)
  writeLines(c('>s2', s2), f2)

  res <- system2('blastn',
                 args = c('-query', f1, '-subject', f2,
                          '-outfmt', shQuote('6 qstart qend sstart send'),
                          '-perc_identity', p.ident.merge),
                 stdout = TRUE, stderr = FALSE)

  if (length(res) == 0) return(FALSE)
  hits <- do.call(rbind, strsplit(res, '\t'))
  hits <- matrix(as.numeric(hits), ncol = 4)

  # Coordinates on the shorter sequence: query columns for s1, subject columns for s2
  # (the subject ones come reversed for hits on the minus strand)
  if (nchar(s1) <= nchar(s2)) {
    len.min <- nchar(s1); h.beg <- hits[, 1]; h.end <- hits[, 2]
  } else {
    len.min <- nchar(s2); h.beg <- hits[, 3]; h.end <- hits[, 4]
  }
  covered <- rep(FALSE, len.min)
  for (k in seq_along(h.beg)) {
    covered[min(h.beg[k], h.end[k]):max(h.beg[k], h.end[k])] <- TRUE
  }
  return(sum(covered) >= cover.merge * len.min)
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
  file.ws.pre = paste0(path.inter.msa, 'breaks_ws_pre_', s.comb, '.RData')
  file.ws     = paste0(path.inter.msa, 'breaks_ws_', s.comb, '.RData')
  if(!file.exists(file.ws.pre)){
    # NOT marked as done on purpose: a missing input is a problem to look at, and
    # marking it would make the combination unreachable on the next run.
    pokazAttention('File', file.ws.pre, 'does not exist, skip', file=file.log.loop)
    next
  }
  # Objects of the previous combination must not survive a load of an old workspace
  rmSafe(flanks.raw)
  rmSafe(breaks.extra)
  load(file.ws.pre)
  if(!exists('flanks.raw') || !exists('breaks.extra')){
    stop(paste('File', file.ws.pre, 'has no raw flanks: it was made by an older comb_04,',
               'run the step of comb_04 again'))
  }
  # Raw flanks follow the rows of v.beg
  if(any(sapply(flanks.raw, nrow) != nrow(v.beg))) stop('Raw flanks do not match the breaks')

  # Merging changes which breaks are neighbours, so a chain A-B-C needs more than
  # one pass: the first pass joins A-B, the second sees the new A+B next to C.
  # Iterating here instead of relying on a re-run of the pipeline, which would
  # never come -- the combination is marked done at the end of this loop.
  n.iter.max <- 10
  n.merged.total <- 0
  # Pairs whose merge would lose positions; keyed by their span, which a merge
  # elsewhere does not change
  pairs.rejected <- character(0)
  is.merged <- rep(FALSE, nrow(breaks))

for(i.iter in 1:n.iter.max){

  # Only 'long' breaks are worth the sequence check: the short ones are indels
  # that abpoa aligns anyway. Singletons take part: a singleton is often one
  # genome's own copy of the insertion the other genomes carry in the next break
  # (a solo LTR next to the full element, one genome's copy of a tandem
  # duplication), and leaving them out kept exactly such pairs apart.
  is.long <- breaks$len.acc > len.short

  idx.ord <- order(breaks$idx.beg)
  idx.long <- idx.ord[is.long[idx.ord]]

  pokaz('Long breaks (singletons included)', length(idx.long), 'of', nrow(breaks),
        file=file.log.loop, echo=echo.loop)

  # Lengths only for the rows that can take part: the full breaks x accessions
  # matrix is never needed.
  len.acc.long <- getLenAcc(v.beg[idx.long, , drop=FALSE],
                            v.end[idx.long, , drop=FALSE])
  len.max.long <- apply(len.acc.long, 1, max)

  # ---- Neighbouring pairs ----
  # Neighbours are taken in two chains: with singletons and without them. With the
  # singletons only, a singleton lying between two regular breaks would hide that
  # pair from the check; the chain without singletons keeps such pairs, and the
  # singleton is swallowed by the merged interval if the pair is merged.
  idx.nosgl <- idx.long[breaks$single[idx.long] != 1]
  pairs <- rbind(cbind(head(idx.long, -1),  tail(idx.long, -1)),
                 cbind(head(idx.nosgl, -1), tail(idx.nosgl, -1)))
  pairs <- unique(pairs)
  pairs <- pairs[order(breaks$idx.beg[pairs[, 1]], breaks$idx.beg[pairs[, 2]]), , drop=FALSE]
  t.i <- match(pairs[, 1], idx.long)
  t.j <- match(pairs[, 2], idx.long)

  # ---- Candidate pairs: neighbouring, close, and with disjoint members ----
  # Disjoint membership on its own means nothing (most neighbouring breaks are
  # disjoint); it only marks the pairs whose sequences are worth comparing.
  is.cand <- rep(FALSE, nrow(pairs))
  for(t in seq_len(nrow(pairs))){
    i.br <- pairs[t, 1]
    j.br <- pairs[t, 2]
    l.i  <- len.max.long[t.i[t]]
    l.j  <- len.max.long[t.j[t]]

    # The distance rule is the one mergeOverlapsTolerance() applies in comb_04:
    # an absolute cap on the gap, a relative cap on the gap against the size of
    # what is being joined, and no merging of breaks that are already large.
    s.gap <- breaks$idx.beg[j.br] - breaks$idx.end[i.br] + 1
    if((s.gap < 0) || (s.gap > gap.max.merge)) next
    if(min(l.i, l.j) < len.min.merge) next
    if(max(l.i, l.j) > len.max.sv) next
    if((s.gap / max(l.i, l.j)) > dist.tol) next

    # comb_04 gets its span bound from solveLong2; this step runs after it and
    # iterates, so without this the chain could undo that bound.
    if((breaks$idx.end[j.br] - breaks$idx.beg[i.br] + 1) > len.max.merge) next
    if(paste(breaks$idx.beg[i.br], breaks$idx.end[j.br]) %in% pairs.rejected) next

    acc.i <- getMembers(len.acc.long[t.i[t], ], accessions, member.tol)
    acc.j <- getMembers(len.acc.long[t.j[t], ], accessions, member.tol)
    if(length(acc.i) == 0 || length(acc.j) == 0) next
    if(length(intersect(acc.i, acc.j)) > 0) next

    is.cand[t] <- TRUE
  }

  t.cand <- which(is.cand)
  cand.i <- pairs[t.cand, 1]
  cand.j <- pairs[t.cand, 2]

  pokaz('Iteration', i.iter, ': candidate pairs', length(cand.i),
        file=file.log.loop, echo=echo.loop)
  if(length(cand.i) == 0) break

  # ---- Compare the sequences of the candidates ----
  idx.merge <- integer(0)
  if(length(cand.i) > 0){

    # The representative of a break is the accession with the longest piece;
    # reading one chromosome per accession keeps this to one pass over the disk.
    acc.i <- accessions[apply(len.acc.long[t.i[t.cand], , drop=FALSE], 1, which.max)]
    acc.j <- accessions[apply(len.acc.long[t.j[t.cand], , drop=FALSE], 1, which.max)]

    seq.i <- rep('', length(cand.i))
    seq.j <- rep('', length(cand.j))

    for(acc in unique(c(acc.i, acc.j))){
      file.chromosome = paste(path.chromosomes, acc, '_chr', q.chr, '.fasta', sep = '')
      if(!file.exists(file.chromosome)){
        pokaz('File', file.chromosome, 'does not exist')
        stop()
      }
      genome = readFasta(file.chromosome)

      for(t in which(acc.i == acc)) seq.i[t] <- getSeqOfBreak(cand.i[t], acc, v.beg, v.end, genome)
      for(t in which(acc.j == acc)) seq.j[t] <- getSeqOfBreak(cand.j[t], acc, v.beg, v.end, genome)

      rmSafe(genome)
    }

    # ---- The blastn calls, spread over the cores ----
    # This is the whole cost of the step, so it is the thing that gets the cores.
    idx.test <- which((nchar(seq.i) > 0) & (nchar(seq.j) > 0))
    if(length(idx.test) > 0){
      n.chunk <- min(num.cores, length(idx.test))
      # cut() needs at least 2 intervals, so a single chunk is built directly
      chunks <- if(n.chunk > 1){
        split(idx.test, cut(seq_along(idx.test), n.chunk, labels = FALSE))
      } else {
        list(idx.test)
      }

      if(num.cores > 1){
        # No .export for isSameSeq: foreach already picks up the globals the
        # expression uses, and naming it again only produces a warning per call.
        res.chunks <- foreach(i.chunk = seq_along(chunks),
                              .combine = c) %dopar% {
          f1 <- paste0(path.log, 'tmp_', s.comb, '_', i.chunk, '_1.fasta')
          f2 <- paste0(path.log, 'tmp_', s.comb, '_', i.chunk, '_2.fasta')
          ok <- integer(0)
          for(t in chunks[[i.chunk]]){
            if(isSameSeq(seq.i[t], seq.j[t], f1, f2, p.ident.merge, cover.merge)) ok <- c(ok, t)
          }
          if(file.exists(f1)) file.remove(f1)
          if(file.exists(f2)) file.remove(f2)
          ok
        }
        idx.merge <- sort(res.chunks)
      } else {
        f1 <- paste0(path.log, 'tmp_', s.comb, '_1.fasta')
        f2 <- paste0(path.log, 'tmp_', s.comb, '_2.fasta')
        for(t in idx.test){
          if(isSameSeq(seq.i[t], seq.j[t], f1, f2, p.ident.merge, cover.merge)) idx.merge <- c(idx.merge, t)
        }
        if(file.exists(f1)) file.remove(f1)
        if(file.exists(f2)) file.remove(f2)
      }
    }
  }

  if(length(idx.merge) == 0) break

  # ---- Merge the pairs ----
  # The two breaks become one: the interval spans both, with the aligned partition
  # between them, and every accession takes its whole piece of that span.
  if(length(idx.merge) > 0){

    i.keep <- cand.i[idx.merge]
    i.drop <- cand.j[idx.merge]

    # Candidates are neighbours among the LONG breaks, so short breaks -- and, for
    # pairs from the chain without singletons, singletons -- may sit between them. They are swallowed by the merged interval
    # and must be merged in as well -- leaving them as separate rows would nest a
    # break inside another one, which the coordinate map of comb_10 cannot
    # represent (it adds every break's `extra` at a single point and takes a
    # cumsum, so a nested break shifts its container's end but not its beginning).
    mid.list <- vector('list', length(i.keep))
    for(k in seq_along(i.keep)){
      mid.list[[k]] <- which((breaks$idx.beg > breaks$idx.end[i.keep[k]]) &
                             (breaks$idx.end < breaks$idx.beg[i.drop[k]]))
    }

    # Pieces of every pair. A pair whose merge would lose positions of an accession
    # is not merged, and is not tried again in the next iterations.
    pieces.list <- vector('list', length(i.keep))
    idx.ok <- rep(TRUE, length(i.keep))
    for(k in seq_along(i.keep)){
      grp <- c(i.keep[k], mid.list[[k]], i.drop[k])
      pieces.list[[k]] <- getMergedPieces(i.keep[k], i.drop[k], grp, v.beg, flanks.raw, breaks.extra)
      if(length(pieces.list[[k]]$acc.lost) > 0){
        idx.ok[k] <- FALSE
        pairs.rejected <- c(pairs.rejected, paste(breaks$idx.beg[i.keep[k]], breaks$idx.end[i.drop[k]]))
        pokaz('Not merged, positions would be lost:', breaks$idx.beg[i.keep[k]], breaks$idx.end[i.drop[k]],
              'accessions:', pieces.list[[k]]$acc.lost, file=file.log.loop, echo=echo.loop)
      }
    }
    if(sum(!idx.ok) > 0){
      pokaz('Iteration', i.iter, ': pairs not merged to keep all positions', sum(!idx.ok),
            file=file.log.loop, echo=echo.loop)
    }
    i.keep      <- i.keep[idx.ok]
    i.drop      <- i.drop[idx.ok]
    mid.list    <- mid.list[idx.ok]
    pieces.list <- pieces.list[idx.ok]
    if(length(i.keep) == 0) next

    # A break can belong to two pairs at once (A-B and B-C). Take them greedily
    # within this pass so that no break is merged twice; what is left over is
    # picked up by the next iteration, when A+B and C are neighbours. The
    # swallowed breaks take part in the bookkeeping on equal terms.
    idx.used <- integer(0)
    idx.take.pair <- rep(FALSE, length(i.keep))
    for(k in seq_along(i.keep)){
      grp <- c(i.keep[k], mid.list[[k]], i.drop[k])
      if(any(grp %in% idx.used)) next
      idx.take.pair[k] <- TRUE
      idx.used <- c(idx.used, grp)
    }
    if(sum(!idx.take.pair) > 0){
      pokaz('Chained pairs left for the next iteration', sum(!idx.take.pair),
            file=file.log.loop, echo=echo.loop)
    }
    i.keep      <- i.keep[idx.take.pair]
    i.drop      <- i.drop[idx.take.pair]
    mid.list    <- mid.list[idx.take.pair]
    pieces.list <- pieces.list[idx.take.pair]

    n.swallowed <- sum(lengths(mid.list))
    if(n.swallowed > 0){
      pokaz('Breaks swallowed by the merged intervals', n.swallowed,
            file=file.log.loop, echo=echo.loop)
    }

    rows.drop <- integer(0)
    for(t in seq_along(i.keep)){
      i.br <- i.keep[t]
      j.br <- i.drop[t]
      grp  <- c(i.br, mid.list[[t]], j.br)

      v.beg[i.br, ] <- pieces.list[[t]]$beg
      v.end[i.br, ] <- pieces.list[[t]]$end
      is.merged[i.br] <- TRUE

      # The merged row ends where the last break ended
      for(s.f in c('raw.end', 'blk.end', 'cnt.end')){
        flanks.raw[[s.f]][i.br, ] <- flanks.raw[[s.f]][j.br, ]
      }

      len.new <- getLenAcc(v.beg[i.br, , drop=FALSE], v.end[i.br, , drop=FALSE])

      breaks$idx.end[i.br]  <- breaks$idx.end[j.br]
      breaks$len.acc[i.br]  <- max(len.new)
      breaks$cnt[i.br]      <- sum(breaks$cnt[grp])
      breaks$len[i.br]      <- breaks$idx.end[i.br] - breaks$idx.beg[i.br] + 1
      breaks$single[i.br]   <- sum(len.new > 0)
      breaks$len.mean[i.br] <- mean(len.new)

      rows.drop <- c(rows.drop, mid.list[[t]], j.br)
    }

    breaks <- breaks[-rows.drop,]
    v.beg  <- v.beg[-rows.drop, , drop=FALSE]
    v.end  <- v.end[-rows.drop, , drop=FALSE]
    flanks.raw <- lapply(flanks.raw, function(m) m[-rows.drop, , drop=FALSE])
    is.merged  <- is.merged[-rows.drop]

    n.merged.total <- n.merged.total + length(i.keep)
    pokaz('Iteration', i.iter, ': merged', length(i.keep),
          ', breaks left', nrow(breaks), file=file.log.loop, echo=echo.loop)
  }

}   # end of the merging iterations

  pokaz('Merged in total', n.merged.total, file=file.log.loop, echo=echo.loop)

  # A merged piece must not reach into the piece of another break: the same
  # nucleotides would go into two alignments
  if(n.merged.total > 0){
    for(acc in accessions){
      idx.acc <- which(v.beg[, acc] != 0)
      if(length(idx.acc) < 2) next
      p.min <- pmin(abs(v.beg[idx.acc, acc]), abs(v.end[idx.acc, acc]))
      p.max <- pmax(abs(v.beg[idx.acc, acc]), abs(v.end[idx.acc, acc]))
      ord <- order(p.min)
      is.cross <- p.min[ord][-1] < p.max[ord][-length(ord)] - 1
      is.cross <- is.cross & (is.merged[idx.acc][ord][-1] | is.merged[idx.acc][ord][-length(ord)])
      if(any(is.cross)){
        stop(paste('comb_04b: overlapping pieces after merging in accession', acc))
      }
    }
  }

  # Nested/overlapping breaks are unrepresentable downstream: comb_10 would only
  # notice three steps later, as 'Wrong mapping: length mismatch'. Same guard
  # mergeOverlapsTolerance() already has.
  ord <- order(breaks$idx.beg)
  if(nrow(breaks) > 1 &&
     any(breaks$idx.beg[ord][-1] <= breaks$idx.end[ord][-nrow(breaks)])){
    stop('comb_04b: overlapping breaks after merging')
  }

  # ---- Save the workspace for the next step ----
  # Always written, even when nothing was merged: breaks_ws_<comb>.RData is what
  # the next step reads, and it has to exist for every combination.
  all.local.objects <- c('breaks', 'v.beg', 'v.end', 'accessions')
  save(list = all.local.objects, file = file.ws)

  # ---- Checkpoint marker: combination fully processed ----
  markDone(s.comb.id, file=file.log.loop, echo=echo.loop)
}

if(num.cores > 1){
  stopCluster(myCluster)
}
