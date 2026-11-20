# Functions for the translocation check (comb_14_trans_check_n.R)

#' Read the alignment of an accession: interval table, or a vector of the classic pannagram
#'
#' @param file HDF5 file.
#' @param acc Name of the accession.
#' @return Interval table
#'
h5IvlReadAny <- function(file, acc){
  x = rhdf5::h5read(file, paste0('accs/', acc))
  if(is.null(dim(x)) || (length(dim(x)) == 1) || (ncol(x) == 1)){
    x = as.numeric(x)
    x[is.na(x)] = 0
    return(ivlFromVec(x))
  }
  return(h5IvlRead(file, acc))
}


#' Length of the pangenome: /len, or the length of a vector of the classic pannagram
#'
h5PanLenAny <- function(file, acc){
  if('len' %in% rhdf5::h5ls(file, recursive = F)$name) return(h5PanLen(file))
  x = rhdf5::h5read(file, paste0('accs/', acc))
  return(length(x))
}

#' Absent ranges of an accession on the pangenome axis
#'
#' Short covered islands do not split the absent range.
#'
#' @param ivl Interval table of the accession.
#' @param len.pan Length of the pangenome.
#' @param tol.island Max length of a covered island inside an absent range.
#' @return data.frame with beg and end
#'
absentRanges <- function(ivl, len.pan, tol.island = 100){
  cov = ivlCoverage(ivl)
  a = rangesComplement(cov$beg, cov$end, 1, len.pan)
  if(nrow(a) <= 1) return(a)

  grp = cumsum(c(T, (a$beg[-1] - a$end[-nrow(a)] - 1) > tol.island))
  a = data.frame(beg = as.numeric(tapply(a$beg, grp, min)),
                 end = as.numeric(tapply(a$end, grp, max)))
  return(a)
}


#' Pangenome positions of accession coordinates
#'
#' Like ivlPanAt(), but an unaligned position gets the nearest aligned base before it.
#'
#' @param ivl Interval table of the accession.
#' @param q Positions in the accession.
#' @return Positions in the pangenome
#'
panNear <- function(ivl, q){
  res = numeric(length(q))
  if(nrow(ivl) == 0 || length(q) == 0) return(res)

  acc.end = ivl$acc.beg + ivl$delta * (ivl$len - 1)
  lo = pmin(ivl$acc.beg, acc.end)
  hi = pmax(ivl$acc.beg, acc.end)

  o = order(lo)
  lo = lo[o]
  hi = hi[o]
  pb = ivl$pan.beg[o]
  ab = ivl$acc.beg[o]
  dl = ivl$delta[o]

  i = findInterval(q, lo)
  i[i == 0] = 1
  qq = pmax(pmin(q, hi[i]), lo[i])
  res = pb[i] + dl[i] * (qq - ab[i])
  return(res)
}


#' Total length of the overlap of ranges with [b, e]
#'
overlapLen <- function(r, b, e){
  if(nrow(r) == 0) return(0)
  return(sum(pmax(0, pmin(r$end, e) - pmax(r$beg, b) + 1)))
}


#' Blocks aligned out of order (transpositions kept by the synteny)
#'
#' All sequence between X and Y is merged into one block, so a transposition is a swap
#' of two blocks, which are adjacent along the pangenome: accession ranks r+1, r
#' with the neighbours r-1 and r+2. The smaller block of the two is reported as moved.
#' Y is the accession base just before the moved block.
#'
#' @param ivl Interval table of the accession.
#' @param acc Name of the accession.
#' @param comb Combination of chromosomes.
#' @param i.chr Chromosome.
#' @param min.len Min length of the moved block.
#' @param part.len Length of parts (to report the number of parts).
#' @return data.frame in the format of moved runs, or NULL
#'
alignedMoves <- function(ivl, acc, comb, i.chr, min.len, part.len){
  if(nrow(ivl) < 2) return(NULL)

  acc.end = ivl$acc.beg + ivl$delta * (ivl$len - 1)
  d = data.frame(block = ivl$block,
                 pb = ivl$pan.beg,
                 pe = ivl$pan.beg + ivl$len - 1,
                 lo = pmin(ivl$acc.beg, acc.end),
                 hi = pmax(ivl$acc.beg, acc.end),
                 w = ivl$delta * ivl$len)
  b = data.frame(pan.beg = tapply(d$pb, d$block, min),
                 pan.end = tapply(d$pe, d$block, max),
                 lo = tapply(d$lo, d$block, min),
                 hi = tapply(d$hi, d$block, max),
                 dir = sign(tapply(d$w, d$block, sum)),
                 len = tapply(abs(d$w), d$block, sum))
  b = b[order(b$pan.beg),,drop=F]
  n = nrow(b)
  if(n < 2) return(NULL)

  rk = rank(b$lo)
  i = 1:(n-1)
  idx.swap = (rk[i] == rk[i+1] + 1) &
    c(T, rk[i[-1] - 1] == rk[i[-1] + 1] - 1) &               # left neighbour is before both
    c(rk[i[-length(i)] + 2] == rk[i[-length(i)]] + 1, T)     # right neighbour is after both
  i = i[idx.swap]
  if(length(i) == 0) return(NULL)

  # The smaller block moved
  j = ifelse(b$len[i] <= b$len[i+1], i, i+1)
  j = j[b$len[j] >= min.len]
  if(length(j) == 0) return(NULL)

  res = data.frame(acc = acc, comb = comb, x.chr = i.chr, locus = 0,
                   x.beg = b$pan.beg[j], x.end = b$pan.end[j],
                   y.chr = i.chr, y.beg = b$lo[j] - 1, y.end = b$lo[j] - 1,
                   strand = b$dir[j], n.parts = floor(b$len[j] / part.len), aligned = 1)
  return(res)
}


#' BLAST of parts against one genome
#'
#' Parts are split into chunks, which are BLASTed in parallel.
#' Hits shorter than a half of the part are not considered.
#' Hits closer than part.len on one chromosome are one locus, the best hit of every locus is returned.
#'
#' @param seqs Named vector with sequences of parts.
#' @param file.db BLAST database of the genome.
#' @param path.work Folder for temporary files.
#' @param tag Prefix for temporary files.
#' @param part.len Length of parts.
#' @param p.ident Percent identity.
#' @param num.cores Number of cores.
#' @return data.frame with q s lo hi str bit
#'
blastParts <- function(seqs, file.db, path.work, tag, part.len, p.ident, num.cores){
  res = data.frame(q = character(0), s = numeric(0), lo = numeric(0), hi = numeric(0),
                   str = numeric(0), bit = numeric(0))
  if(length(seqs) == 0) return(res)

  n.chunks = max(1, min(num.cores, ceiling(length(seqs) / 20)))
  chunks = split(seq_along(seqs), rep(1:n.chunks, length.out = length(seqs)))

  x = parallel::mclapply(seq_along(chunks), function(k){
    file.query = paste0(path.work, 'q_', tag, '_', k, '.fasta')
    file.out = paste0(path.work, 'b_', tag, '_', k, '.txt')
    writeFasta(seqs[chunks[[k]]], file.query)
    system2('blastn', c('-task', 'megablast',
                        '-query', file.query,
                        '-db', file.db,
                        '-perc_identity', p.ident,
                        '-evalue', '1e-10',
                        '-max_target_seqs', 50,
                        '-max_hsps', 20,
                        '-num_threads', 1,
                        '-out', file.out,
                        '-outfmt', shQuote('6 qseqid sseqid length qstart qend sstart send bitscore')))
    x = readBlast(file.out)
    file.remove(file.query, file.out)
    return(x)
  }, mc.cores = n.chunks)

  x = do.call(rbind, x[!sapply(x, is.null)])
  if(is.null(x) || nrow(x) == 0) return(res)

  colnames(x) = c('q', 's', 'len', 'qs', 'qe', 'ss', 'se', 'bit')
  x = x[x$len >= 0.5 * nchar(seqs[x$q]),,drop=F]
  if(nrow(x) == 0) return(res)

  x$lo = pmin(x$ss, x$se)
  x$hi = pmax(x$ss, x$se)
  x$str = ifelse(x$ss < x$se, 1, -1)

  # Loci
  x = x[order(x$q, x$s, x$lo),,drop=F]
  idx.new = c(T, (x$q[-1] != x$q[-nrow(x)]) |
                 (x$s[-1] != x$s[-nrow(x)]) |
                 (x$lo[-1] - x$hi[-nrow(x)] > part.len))
  x$loc = cumsum(idx.new)

  # The best hit of every locus
  x = x[order(-x$bit),,drop=F]
  x = x[!duplicated(x$loc), c('q', 's', 'lo', 'hi', 'str', 'bit'), drop=F]

  return(x)
}


#' Place the moved block of an accession into the columns of X
#'
#' The sequence of the accession at Y is aligned (BLAST) to the sequence of the donor at X.
#' Through the donor, every aligned base of the accession gets the column of X. 
#' These bases are removed from their previous place in the pangenome (if any) and put 
#' into the columns of X, which are empty in the accession.
#'
#' @param ivl.acc Interval table of the accession.
#' @param ivl.donor Interval table of the donor.
#' @param x.beg,x.end Columns of X.
#' @param s.acc Chromosome of the accession (string).
#' @param s.donor Chromosome of the donor (string).
#' @param y.beg,y.end Position of the block in the accession.
#' @param path.work Folder for temporary files.
#' @param tag Prefix for temporary files.
#' @param part.len Margin around Y.
#' @param p.ident Percent identity.
#' @return list with the new interval table and the number of placed bases
#'
alignMovedBlock <- function(ivl.acc, ivl.donor, x.beg, x.end, s.acc, s.donor, y.beg, y.end, 
                            path.work, tag, part.len, p.ident){
  
  res = list(ivl = ivl.acc, n.bp = 0)
  
  # Donor at X
  v.donor = ivlToVecRange(ivl.donor, x.beg, x.end)
  pos.x = x.beg - 1 + which(v.donor != 0)
  v.donor = v.donor[v.donor != 0]
  if(length(v.donor) == 0) return(res)
  d.beg = min(abs(v.donor))
  d.end = max(abs(v.donor))
  
  # Accession at Y, with margins
  a.beg = max(1, round(y.beg) - part.len)
  a.end = min(nchar(s.acc), round(y.end) + part.len)
  
  file.q = paste0(path.work, 'move_', tag, '_acc.fasta')
  file.s = paste0(path.work, 'move_', tag, '_donor.fasta')
  file.out = paste0(path.work, 'move_', tag, '.txt')
  writeFasta(setNames(substr(s.acc, a.beg, a.end), 'acc'), file.q)
  writeFasta(setNames(substr(s.donor, d.beg, d.end), 'donor'), file.s)
  system2('blastn', c('-query', file.q, 
                      '-subject', file.s, 
                      '-perc_identity', p.ident, 
                      '-evalue', '1e-10',
                      '-out', file.out,
                      '-outfmt', shQuote('6 qseqid qstart qend sstart send pident length qseq sseq sseqid')))
  x = readBlast(file.out)
  file.remove(file.q, file.s, file.out)
  if(is.null(x)) return(res)
  
  # Non-overlapping hits, the longest first
  x = x[order(-x$V7),,drop=F]
  x$dir = (x$V4 > x$V5) * 1
  idx.keep = rep(F, nrow(x))
  for(irow in 1:nrow(x)){
    s.beg = min(x$V4[irow], x$V5[irow])
    s.end = max(x$V4[irow], x$V5[irow])
    y = x[idx.keep,,drop=F]
    if(nrow(y) > 0){
      if(any((y$V2 <= x$V3[irow]) & (y$V3 >= x$V2[irow]))) next
      if(any((pmin(y$V4, y$V5) <= s.end) & (pmax(y$V4, y$V5) >= s.beg))) next
    }
    idx.keep[irow] = T
  }
  x = x[idx.keep,,drop=F]
  
  # Correspondence: donor position -> accession position (signed)
  pos.corresp = getCorresp2BaseSign(x, d.end - d.beg + 1)
  q = pos.corresp[abs(v.donor) - d.beg + 1]
  v.new = sign(v.donor) * sign(q) * (a.beg - 1 + abs(q))
  
  # Only aligned bases and only into empty columns
  idx = (q != 0) & (ivlAccAt(ivl.acc, pos.x) == 0)
  pos.x = pos.x[idx]
  v.new = v.new[idx]
  if(length(pos.x) == 0) return(res)
  
  # Remove these bases from their previous place
  pos.old = ivlPanAt(ivl.acc, abs(v.new))
  pos.old = pos.old[pos.old != 0]
  ivl.acc = ivlSet(ivl.acc, pos.old, rep(0, length(pos.old)))
  
  # Put them into X
  ivl.acc = ivlSet(ivl.acc, pos.x, v.new)
  
  res = list(ivl = ivl.acc, n.bp = length(pos.x))
  return(res)
}
