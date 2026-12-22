# ============================================================================
#  Interval representation of the pangenome <-> accession correspondence.
#
#  LEGACY format (chunk_hdf5.R):
#    /accs/<acc> -- a vector of length(pangenome); the value is the signed
#    position in the accession chromosome, 0 means a gap.
#
#  INTERVAL format (this file):
#    /accs/<acc> -- an integer matrix [n x 5] with the columns
#        pan.beg | acc.beg | len | delta | block
#    acc(pan.beg + k) = acc.beg + delta * k,   k = 0 .. len-1,  acc.beg > 0
#    `delta` is +1/-1 and carries the strand, so no sign trick on `acc.beg`.
#    `block` is the id of the synteny block the interval belongs to.
#    /len -- the length of the pangenome (no longer implied by the dataset dim).
#
#  Relation to the legacy vector:   v[pan.beg + k] = delta * acc.beg + k
#  An interval is broken by ANY discontinuity, a 1 nt indel included.
# ============================================================================

ivl.cols <- c("pan.beg", "acc.beg", "len", "delta", "block")

#' Empty interval table
#' @export
ivlEmpty <- function(){
  data.frame(pan.beg = integer(0), acc.beg = integer(0), len = integer(0),
             delta = integer(0), block = integer(0))
}

#' Synteny blocks of an interval table
#'
#' Reproduces the block definition used by the legacy code (`findRuns` over the
#' sign-flipped ranks of abs(v)): two intervals adjacent along the pangenome stay
#' in one block if they have the same strand and their touching ends are
#' neighbours in the order of the accession coordinate.
#' @param ivl Interval table.
#' @export
ivlBlocks <- function(ivl){
  m <- nrow(ivl)
  if(m == 0) return(integer(0))
  if(m == 1) return(1L)
  acc.end <- ivl$acc.beg + ivl$delta * (ivl$len - 1L)
  lo <- pmin(ivl$acc.beg, acc.end)
  o <- order(lo)
  cum <- integer(m); cum[o] <- cumsum(c(0L, ivl$len[o][-m]))   # elements before interval j
  rk <- function(x, j) cum[j] + (x - lo[j]) + 1L               # global rank of an element
  j <- 1:(m-1); d <- ivl$delta
  same <- (d[j] == d[j+1]) &
          (abs(d[j] * rk(acc.end[j], j) - d[j+1] * rk(ivl$acc.beg[j+1], j+1)) == 1L)
  cumsum(c(TRUE, !same))
}

#' Legacy vector -> interval table
#' @param v Legacy vector: signed accession positions, 0 for gaps.
#' @param blocks If TRUE, compute block ids by ivlBlocks(), otherwise set them to 0.
#' @export
ivlFromVec <- function(v, blocks = TRUE){
  v[is.na(v)] <- 0
  n <- length(v)
  if(n == 0) return(ivlEmpty())
  nz <- v != 0
  if(!any(nz)) return(ivlEmpty())
  cont <- c(FALSE, nz[-1] & nz[-n] & (sign(v[-1]) == sign(v[-n])) & (diff(v) == 1))
  beg <- which(nz & !cont)
  end <- which(nz & !c(cont[-1], FALSE))
  # The table is stored as int32: guard the (currently theoretical) case of a
  # chromosome or a pangenome longer than 2^31-1 instead of silently writing NAs.
  if(max(n, max(abs(v))) > .Machine$integer.max)
    stop("interval_func: coordinates exceed int32; the interval table needs a wider type")
  ivl <- data.frame(pan.beg = as.integer(beg),
                    acc.beg = as.integer(abs(v[beg])),
                    len     = as.integer(end - beg + 1L),
                    delta   = as.integer(sign(v[beg])))
  ivl$block <- if(blocks) as.integer(ivlBlocks(ivl)) else 0L
  ivl
}

#' Interval table -> legacy vector
#' @param ivl Interval table.
#' @param len.pan Length of the pangenome (length of the result).
#' @export
ivlToVec <- function(ivl, len.pan){
  v <- numeric(len.pan)
  if(nrow(ivl) == 0) return(v)
  # expand without a per-row loop: sequence() gives the concatenated offsets
  pos <- sequence(ivl$len, from = ivl$pan.beg)
  off <- sequence(ivl$len, from = 0L)
  v[pos] <- rep(ivl$delta * ivl$acc.beg, ivl$len) + off
  v
}

#' Expand only a window `[from, to]` of the pangenome axis
#'
#' The point of the interval format: a region can be materialised without touching
#' the rest of the alignment. Returns a vector of length (to - from + 1).
#' @param ivl Interval table.
#' @param from First pangenome position of the window.
#' @param to Last pangenome position of the window.
#' @export
ivlToVecRange <- function(ivl, from, to){
  n <- to - from + 1L
  if(n <= 0) return(numeric(0))
  v <- numeric(n)
  if(nrow(ivl) == 0) return(v)
  pan.end <- ivl$pan.beg + ivl$len - 1L
  keep <- (pan.end >= from) & (ivl$pan.beg <= to)
  if(!any(keep)) return(v)
  d <- ivl[keep, , drop = FALSE]
  pe <- pan.end[keep]
  b <- pmax(d$pan.beg, from)          # clipped begin on the pangenome axis
  e <- pmin(pe, to)                   # clipped end
  acc.b <- d$delta * d$acc.beg + (b - d$pan.beg)   # legacy value at the clipped begin
  ln <- as.integer(e - b + 1L)
  pos <- sequence(ln, from = as.integer(b - from + 1L))
  v[pos] <- rep(acc.b, ln) + sequence(ln, from = 0L)
  v
}

#' Legacy value at given pangenome positions (0 where the accession has a gap)
#'
#' The inverse of ivlPanAt(). Point lookup by binary search: what `v[p]` was in the
#' legacy vector, without expanding anything.
#' @param ivl Interval table.
#' @param p Pangenome positions.
#' @export
ivlAccAt <- function(ivl, p){
  res <- numeric(length(p))
  if(nrow(ivl) == 0 || length(p) == 0) return(res)
  o  <- order(ivl$pan.beg)
  pb <- ivl$pan.beg[o]; ln <- ivl$len[o]; ab <- ivl$acc.beg[o]; dl <- ivl$delta[o]
  i  <- findInterval(p, pb)
  ok <- (i > 0)
  ok[ok] <- p[ok] <= (pb[i[ok]] + ln[i[ok]] - 1L)
  j <- i[ok]
  res[ok] <- dl[j] * ab[j] + (p[ok] - pb[j])
  res
}

#' Accession-coordinate spans of the synteny blocks
#'
#' Mirrors the legacy `/blocks/<acc>` vector, which filled the WHOLE span of each
#' block in accession coordinates (gaps inside the block included).
#' @param ivl Interval table.
#' @export
ivlBlockSpans <- function(ivl){
  if(nrow(ivl) == 0) return(data.frame(block = integer(0), lo = integer(0), hi = integer(0)))
  acc.end <- ivl$acc.beg + ivl$delta * (ivl$len - 1L)
  lo <- pmin(ivl$acc.beg, acc.end); hi <- pmax(ivl$acc.beg, acc.end)
  s <- data.frame(block = ivl$block, lo = lo, hi = hi)
  s <- do.call(rbind, lapply(split(s, s$block),
                             function(d) data.frame(block = d$block[1],
                                                    lo = min(d$lo), hi = max(d$hi))))
  s[order(s$lo), , drop = FALSE]
}

#' Block id at given accession coordinates (0 where not covered)
#'
#' Replacement for the legacy `b.acc[abs(x)]` lookup.
#' @param ivl Interval table.
#' @param q Accession coordinates.
#' @export
ivlBlockAt <- function(ivl, q){
  res <- integer(length(q))
  if(nrow(ivl) == 0 || length(q) == 0) return(res)
  s <- ivlBlockSpans(ivl)
  i <- findInterval(q, s$lo)
  ok <- (i > 0)
  ok[ok] <- q[ok] <= s$hi[i[ok]]
  res[ok] <- s$block[i[ok]]
  res
}

#' Pangenome position of given accession coordinates (0 where not aligned)
#'
#' Replacement for the legacy `which(v == pos)` scan.
#' @param ivl Interval table.
#' @param q Accession coordinates.
#' @export
ivlPanAt <- function(ivl, q){
  res <- integer(length(q))
  if(nrow(ivl) == 0 || length(q) == 0) return(res)
  acc.end <- ivl$acc.beg + ivl$delta * (ivl$len - 1L)
  lo <- pmin(ivl$acc.beg, acc.end); hi <- pmax(ivl$acc.beg, acc.end)
  o <- order(lo); lo <- lo[o]; hi <- hi[o]
  pb <- ivl$pan.beg[o]; ab <- ivl$acc.beg[o]; dl <- ivl$delta[o]
  i <- findInterval(q, lo)
  ok <- (i > 0)
  ok[ok] <- q[ok] <= hi[i[ok]]
  j <- i[ok]
  res[ok] <- pb[j] + dl[j] * (q[ok] - ab[j])
  res
}

# ---------------------------------------------------------------------------
# ---- HDF5 layer -----------------------------------------------------------
# ---------------------------------------------------------------------------

#' Names of the accessions stored in a file
#' @param file Path to the HDF5 file.
#' @param gr.b Group with the accession datasets.
#' @export
h5AccNames <- function(file, gr.b = "/accs"){
  g <- rhdf5::h5ls(file)
  g$name[g$group == gr.b]
}

#' Length of the pangenome stored in a file
#' @param file Path to the HDF5 file.
#' @export
h5PanLen <- function(file){
  g <- rhdf5::h5ls(file, recursive = FALSE)
  if(!("len" %in% g$name)) stop(paste("No '/len' in", file))
  as.numeric(rhdf5::h5read(file, "len"))[1]
}

#' Store the Length of the Pangenome in a File
#'
#' @param file Path to the HDF5 file.
#' @param len.pan Length of the pangenome.
#'
#' @return Nothing; writes '/len' into the file.
#' @export
h5PanLenSet <- function(file, len.pan){
  suppressMessages({
    try(rhdf5::h5delete(file, "len"), silent = TRUE)
    rhdf5::h5write(as.numeric(len.pan), file, "len")
  })
}

#' Write an interval table for one accession
#'
#' The length of the pangenome axis this table lives on is stored as the dataset
#' attribute `len.pan`. In the legacy format that length was carried by the dataset
#' dimension; keeping it per dataset (and not only in the file-level /len) is what
#' makes resume and the two-stage rewrites of comb_03 behave exactly as before.
#' @param file Path to the HDF5 file.
#' @param acc Accession name.
#' @param ivl Interval table.
#' @param len.pan Length of the pangenome axis, stored as the attribute `len.pan`.
#' @param gr Group prefix of the dataset.
#' @export
h5IvlWrite <- function(file, acc, ivl, len.pan, gr = "accs/"){
  m <- as.matrix(ivl[, ivl.cols, drop = FALSE])
  storage.mode(m) <- "integer"
  if(nrow(m) == 0) m <- matrix(0L, nrow = 1, ncol = length(ivl.cols))  # sentinel: len == 0
  s <- paste0(gr, acc)
  suppressMessages({
    try(rhdf5::h5delete(file, s), silent = TRUE)
    rhdf5::h5createDataset(file, s, dim(m), storage.mode = "integer",
                           chunk = c(min(65536L, nrow(m)), ncol(m)),
                           level = 6, filter = "gzip", shuffle = TRUE)
    rhdf5::h5write(m, file, s)
    fid <- rhdf5::H5Fopen(file)
    did <- rhdf5::H5Dopen(fid, s)
    rhdf5::h5writeAttribute(as.numeric(len.pan), did, "len.pan")
    rhdf5::H5Dclose(did); rhdf5::H5Fclose(fid)
  })
  invisible(NULL)
}

#' Read an interval table for one accession
#' @param file Path to the HDF5 file.
#' @param acc Accession name.
#' @param gr Group prefix of the dataset.
#' @export
h5IvlRead <- function(file, acc, gr = "accs/"){
  ivlFromH5Matrix(rhdf5::h5read(file, paste0(gr, acc)), paste0(gr, acc))
}

# Interval table from the n x 5 matrix of a dataset (the sentinel row with len == 0 is dropped)
ivlFromH5Matrix <- function(m, s.name = 'Dataset'){
  if((length(dim(m)) != 2) || (ncol(m) != 5)){
    stop(s.name, ' is not an interval table (n x 5): its dimensions are ',
         paste(if(is.null(dim(m))) length(m) else dim(m), collapse = ' x '))
  }
  ivl <- data.frame(pan.beg = as.integer(m[, 1]), acc.beg = as.integer(m[, 2]),
                    len = as.integer(m[, 3]), delta = as.integer(m[, 4]),
                    block = as.integer(m[, 5]))
  ivl[ivl$len > 0, , drop = FALSE]
}

#' Interval table of an accession from a file of either format
#'
#' The interval format (an n x 5 table, pannagram_n) is read as is; the vector
#' format (signed own positions over the pangenome, 0 or NA for gaps, pannagram)
#' is converted with ivlFromVec(). Blocks are not defined for the vector format
#' (\code{block} is 0).
#' @param file Path to the HDF5 file.
#' @param acc Accession name.
#' @param gr Group prefix of the dataset.
#' @return Interval table: pan.beg, acc.beg, len, delta, block.
#' @export
h5IvlReadAny <- function(file, acc, gr = "accs/"){
  m <- rhdf5::h5read(file, paste0(gr, acc))
  if(length(dim(m)) >= 2) return(ivlFromH5Matrix(m, paste0(gr, acc)))
  v <- as.vector(m)
  v[is.na(v)] <- 0
  ivlFromVec(v, blocks = FALSE)
}

#' Length of the pangenome axis of one accession dataset
#' @param file Path to the HDF5 file.
#' @param acc Accession name.
#' @param gr Group prefix of the dataset.
#' @export
h5AccLen <- function(file, acc, gr = "accs/"){
  a <- rhdf5::h5readAttributes(file, paste0(gr, acc))
  if(is.null(a$len.pan)) stop(paste("No 'len.pan' attribute for", acc, "in", file))
  as.numeric(a$len.pan)[1]
}

#' Write a legacy vector, storing it as an interval table
#' @param file Path to the HDF5 file.
#' @param acc Accession name.
#' @param v Legacy vector.
#' @param gr Group prefix of the dataset.
#' @param blocks Passed to ivlFromVec().
#' @export
h5VecWrite <- function(file, acc, v, gr = "accs/", blocks = TRUE){
  h5IvlWrite(file, acc, ivlFromVec(v, blocks = blocks), length(v), gr = gr)
}

#' Read an interval table and expand it into a legacy vector
#' @param file Path to the HDF5 file.
#' @param acc Accession name.
#' @param len.pan Length of the result; if NULL, taken from h5AccLen().
#' @param gr Group prefix of the dataset.
#' @export
h5VecRead <- function(file, acc, len.pan = NULL, gr = "accs/"){
  if(is.null(len.pan)) len.pan <- h5AccLen(file, acc, gr = gr)
  ivlToVec(h5IvlRead(file, acc, gr = gr), len.pan)
}

#' Number of intervals of an accession without reading the payload
#' @param file Path to the HDF5 file.
#' @param acc Accession name.
#' @param gr.b Group with the accession datasets.
#' @export
h5IvlNrow <- function(file, acc, gr.b = "/accs"){
  g <- rhdf5::h5ls(file)
  d <- g$dim[(g$group == gr.b) & (g$name == acc)]
  if(length(d) == 0) return(NA_integer_)
  as.integer(strsplit(d[1], " x ")[[1]][1])
}


# ============================================================================
#  INTERVAL ALGEBRA
#
#  All functions below work on interval tables directly: nothing is expanded
#  along the pangenome axis, the cost is the number of intervals, not the length
#  of the pangenome. A table becomes a vector only by the explicit export
#  (ivlToVec / ivlToVecRange / h5VecRead).
#
#  v.beg  - legacy value at the first position of an interval (delta * acc.beg).
#           Inside an interval the legacy value grows by +1 per pangenome position
#           for both strands (-140, -139, ... is a reverse run).
#  pieces - data.frame(pan.beg, len, v.beg): linear runs, not yet merged.
#           ivlFromPieces() merges them exactly where ivlFromVec() would.
#  ranges - data.frame(beg, end): closed ranges on one axis (as findOnes returns).
# ============================================================================

#' Legacy value at the first position of every interval
#' @param ivl Interval table.
#' @export
ivlVBeg <- function(ivl){
  return(as.numeric(ivl$delta) * as.numeric(ivl$acc.beg))
}

#' Last pangenome position of every interval
#' @param ivl Interval table.
#' @export
ivlPanEnd <- function(ivl){
  return(as.numeric(ivl$pan.beg) + as.numeric(ivl$len) - 1)
}

#' Empty pieces
piecesEmpty <- function(){
  return(data.frame(pan.beg = numeric(0), len = numeric(0), v.beg = numeric(0)))
}

#' Interval table from pieces
#'
#' Pieces should not overlap on the pangenome axis. Neighbouring pieces are merged
#' when they are continuous both in the pangenome and in the legacy value, so the
#' result is identical to ivlFromVec(<the expanded vector>).
#' @param pan.beg First pangenome positions of the pieces.
#' @param len Lengths of the pieces; pieces with len <= 0 are dropped.
#' @param v.beg Legacy values at the first positions of the pieces.
#' @param blocks If TRUE, compute block ids by ivlBlocks(), otherwise set them to 0.
#' @export
ivlFromPieces <- function(pan.beg, len, v.beg, blocks = TRUE){
  pan.beg = as.numeric(pan.beg)
  len = as.numeric(len)
  v.beg = as.numeric(v.beg)

  idx.keep = len > 0
  pan.beg = pan.beg[idx.keep]
  len = len[idx.keep]
  v.beg = v.beg[idx.keep]

  n = length(pan.beg)
  if(n == 0) return(ivlEmpty())

  v.end = v.beg + len - 1
  if(any(v.beg == 0) | any(sign(v.beg) != sign(v.end))) stop('Pieces cross zero')

  idx.ord = order(pan.beg)
  pan.beg = pan.beg[idx.ord]
  len = len[idx.ord]
  v.beg = v.beg[idx.ord]

  # ---- Merge neighbours ----
  if(n > 1){
    i = 1:(n-1)
    if(any(pan.beg[i] + len[i] > pan.beg[i+1])) stop('Pieces overlap')

    idx.cont = (pan.beg[i] + len[i] == pan.beg[i+1]) &
               (v.beg[i] + len[i] == v.beg[i+1]) &
               (sign(v.beg[i]) == sign(v.beg[i+1]))
    if(any(idx.cont)){
      idx.first = c(TRUE, !idx.cont)
      idx.last = c(which(idx.first)[-1] - 1, n)
      len.cum = cumsum(len)[idx.last]
      len = len.cum - c(0, len.cum[-length(len.cum)])
      pan.beg = pan.beg[idx.first]
      v.beg = v.beg[idx.first]
    }
  }

  if(max(pan.beg + len - 1, abs(v.beg) + len) > .Machine$integer.max)
    stop("interval_func: coordinates exceed int32; the interval table needs a wider type")

  ivl = data.frame(pan.beg = as.integer(pan.beg),
                   acc.beg = as.integer(abs(v.beg)),
                   len     = as.integer(len),
                   delta   = as.integer(sign(v.beg)))
  ivl$block = if(blocks) as.integer(ivlBlocks(ivl)) else 0L
  return(ivl)
}

#' Interval table from (position, value) pairs
#'
#' For data which is per position by nature (a row of an MSA, an inserted run).
#' Zero values are dropped.
#' @param pos Pangenome positions.
#' @param v Legacy values at these positions.
#' @param blocks Passed to ivlFromPieces().
#' @export
ivlFromPairs <- function(pos, v, blocks = TRUE){
  idx.keep = v != 0
  ivl = ivlFromPieces(pos[idx.keep], rep(1, sum(idx.keep)), v[idx.keep], blocks = blocks)
  return(ivl)
}

#' Interval table from pieces given as a data.frame
#' @param pieces Pieces, data.frame(pan.beg, len, v.beg).
#' @param blocks Passed to ivlFromPieces().
#' @export
ivlFromPiecesDf <- function(pieces, blocks = TRUE){
  ivl = ivlFromPieces(pieces$pan.beg, pieces$len, pieces$v.beg, blocks = blocks)
  return(ivl)
}

#' Merge an interval table again (after rbind of tables) and recompute blocks
#' @param ivl Interval table.
#' @param blocks Passed to ivlFromPieces().
#' @export
ivlNormalize <- function(ivl, blocks = TRUE){
  ivl = ivlFromPieces(ivl$pan.beg, ivl$len, ivlVBeg(ivl), blocks = blocks)
  return(ivl)
}

#' Pieces of an interval table
#' @param ivl Interval table.
#' @export
ivlToPieces <- function(ivl){
  return(data.frame(pan.beg = as.numeric(ivl$pan.beg),
                    len = as.numeric(ivl$len),
                    v.beg = ivlVBeg(ivl)))
}

# ---- Ranges ----

#' Merge ranges: sorted, without overlaps, adjacent ranges are glued
#' @param beg Begins of the ranges.
#' @param end Ends of the ranges; ranges with end < beg are dropped.
#' @export
rangesMerge <- function(beg, end){
  beg = as.numeric(beg)
  end = as.numeric(end)
  idx.keep = end >= beg
  beg = beg[idx.keep]
  end = end[idx.keep]
  if(length(beg) == 0) return(data.frame(beg = numeric(0), end = numeric(0)))

  idx.ord = order(beg)
  beg = beg[idx.ord]
  end = cummax(end[idx.ord])

  idx.new = c(TRUE, beg[-1] > end[-length(end)] + 1)
  idx.last = c(which(idx.new)[-1] - 1, length(beg))

  return(data.frame(beg = beg[idx.new], end = end[idx.last]))
}

#' Complement of ranges inside `[pos.from, pos.to]`
#' @param beg Begins of the ranges.
#' @param end Ends of the ranges.
#' @param pos.from First position of the window.
#' @param pos.to Last position of the window.
#' @export
rangesComplement <- function(beg, end, pos.from, pos.to){
  r = rangesMerge(pmax(beg, pos.from), pmin(end, pos.to))

  r.beg = c(pos.from, r$end + 1)
  r.end = c(r$beg - 1, pos.to)
  idx.keep = r.end >= r.beg

  return(data.frame(beg = r.beg[idx.keep], end = r.end[idx.keep]))
}

#' Remove ranges r.cut from ranges r
#' @param r Ranges, data.frame(beg, end).
#' @param r.cut Ranges to remove, data.frame(beg, end).
#' @export
rangesCut <- function(r, r.cut){
  if((nrow(r) == 0) | (nrow(r.cut) == 0)) return(r)
  r.keep = rangesComplement(r.cut$beg, r.cut$end, min(r$beg), max(r$end))
  r = rangesMerge(r$beg, r$end)
  x = rangesOverlap(r$beg, r$end, r.keep$beg, r.keep$end)
  return(rangesMerge(x$beg, x$end))
}

#' Total length of ranges
#' @param r Ranges, data.frame(beg, end).
#' @export
rangesLen <- function(r){
  return(sum(r$end - r$beg + 1))
}

#' New coordinates after keeping only the ranges (0 if outside)
#' @param pos Positions.
#' @param r Ranges to keep, data.frame(beg, end).
#' @export
rangesCompressPos <- function(pos, r){
  r = rangesMerge(r$beg, r$end)
  len.prev = cumsum(c(0, (r$end - r$beg + 1)[-nrow(r)]))

  i.r = findInterval(pos, r$beg)
  idx.in = i.r > 0
  idx.in[idx.in] = pos[idx.in] <= r$end[i.r[idx.in]]

  pos.new = rep(0, length(pos))
  pos.new[idx.in] = pos[idx.in] - r$beg[i.r[idx.in]] + len.prev[i.r[idx.in]] + 1
  return(pos.new)
}

#' Pangenome coverage of an interval table, as ranges
#' @param ivl Interval table.
#' @export
ivlCoverage <- function(ivl){
  return(rangesMerge(ivl$pan.beg, ivlPanEnd(ivl)))
}

#' Overlaps between query ranges and target ranges
#'
#' Target ranges should be sorted and without overlaps; queries can be any.
#' Returns indexes of overlapping pairs and the overlap `[beg, end]`.
#' @param q.beg Begins of the query ranges.
#' @param q.end Ends of the query ranges.
#' @param t.beg Begins of the target ranges.
#' @param t.end Ends of the target ranges.
#' @export
rangesOverlap <- function(q.beg, q.end, t.beg, t.end){
  if((length(q.beg) == 0) | (length(t.beg) == 0)){
    return(list(i.q = integer(0), i.t = integer(0), beg = numeric(0), end = numeric(0)))
  }
  i.t.first = findInterval(q.beg - 1, t.end) + 1
  i.t.last = findInterval(q.end, t.beg)
  n.ovl = pmax(0, i.t.last - i.t.first + 1)

  i.q = rep(seq_along(q.beg), n.ovl)
  i.t = sequence(n.ovl, from = i.t.first)

  return(list(i.q = i.q,
              i.t = i.t,
              beg = pmax(q.beg[i.q], t.beg[i.t]),
              end = pmin(q.end[i.q], t.end[i.t])))
}

# ---- Operations on the pangenome axis ----

#' Pieces of an interval table inside ranges, with the index of the range (i.r)
#' @param ivl Interval table.
#' @param r Ranges on the pangenome axis, data.frame(beg, end).
#' @export
ivlRestrict <- function(ivl, r){
  if((nrow(ivl) == 0) | (nrow(r) == 0)){
    return(cbind(piecesEmpty(), i.r = integer(0)))
  }
  pan.beg = as.numeric(ivl$pan.beg)
  x = rangesOverlap(pan.beg, ivlPanEnd(ivl), r$beg, r$end)

  pieces = data.frame(pan.beg = x$beg,
                      len = x$end - x$beg + 1,
                      v.beg = ivlVBeg(ivl)[x$i.q] + (x$beg - pan.beg[x$i.q]),
                      i.r = x$i.t)
  return(pieces)
}

#' Keep positions inside ranges, coordinates are not changed
#' @param ivl Interval table.
#' @param r Ranges to keep, data.frame(beg, end).
#' @param blocks Passed to ivlFromPieces().
#' @export
ivlKeep <- function(ivl, r, blocks = TRUE){
  r = rangesMerge(r$beg, r$end)
  pieces = ivlRestrict(ivl, r)
  return(ivlFromPiecesDf(pieces, blocks = blocks))
}

#' Remove positions inside ranges, coordinates are not changed (`v[idx] = 0`)
#' @param ivl Interval table.
#' @param r Ranges to remove, data.frame(beg, end).
#' @param blocks Passed to ivlFromPieces().
#' @export
ivlCut <- function(ivl, r, blocks = TRUE){
  if((nrow(ivl) == 0) | (nrow(r) == 0)) return(ivl)
  r.keep = rangesComplement(r$beg, r$end, 1, max(ivlPanEnd(ivl)))
  pieces = ivlRestrict(ivl, r.keep)
  return(ivlFromPiecesDf(pieces, blocks = blocks))
}

#' Keep positions inside ranges and renumber the axis (`v[idx.mask]`)
#'
#' The length of the new axis is rangesLen(r).
#' @param ivl Interval table.
#' @param r Ranges to keep, data.frame(beg, end).
#' @param blocks Passed to ivlFromPieces().
#' @export
ivlCompress <- function(ivl, r, blocks = TRUE){
  r = rangesMerge(r$beg, r$end)
  if(nrow(r) == 0) return(ivlEmpty())

  pieces = ivlRestrict(ivl, r)
  len.prev = cumsum(c(0, (r$end - r$beg + 1)[-nrow(r)]))
  pieces$pan.beg = pieces$pan.beg - r$beg[pieces$i.r] + len.prev[pieces$i.r] + 1

  return(ivlFromPiecesDf(pieces, blocks = blocks))
}

#' Shifts of the axis: from position `pos[i]` on, everything moves by `len.add[i]` more
#'
#' The legacy code makes it as `x[pos] = len.add; cumsum(x)`, so for a repeated
#' position the LAST value wins; this is kept.
#' @param pos Positions where the shifts start.
#' @param len.add Shift added from every position on.
#' @export
getShift <- function(pos, len.add){
  idx.last = !duplicated(pos, fromLast = TRUE)
  pos = pos[idx.last]
  len.add = len.add[idx.last]

  idx.ord = order(pos)
  shift = list(pos = as.numeric(pos[idx.ord]),
               len.cum = c(0, cumsum(as.numeric(len.add[idx.ord]))))
  return(shift)
}

#' New coordinates of positions after the shift
#' @param pos Positions.
#' @param shift Shift, as returned by getShift().
#' @export
shiftPos <- function(pos, shift){
  return(pos + shift$len.cum[findInterval(pos, shift$pos) + 1])
}

#' Move intervals by the shift, splitting them where the shift changes
#' @param ivl Interval table.
#' @param shift Shift, as returned by getShift().
#' @param blocks Passed to ivlFromPieces().
#' @export
ivlShift <- function(ivl, shift, blocks = TRUE){
  if(nrow(ivl) == 0) return(ivl)

  pos.max = max(ivlPanEnd(ivl), shift$pos)
  r = data.frame(beg = c(1, shift$pos),
                 end = c(shift$pos - 1, pos.max),
                 len.cum = shift$len.cum)
  r = r[r$end >= r$beg,,drop=F]

  pieces = ivlRestrict(ivl, r)
  pieces$pan.beg = pieces$pan.beg + r$len.cum[pieces$i.r]

  return(ivlFromPiecesDf(pieces, blocks = blocks))
}

#' Set values in positions (`v[pos] = v.new`)
#'
#' `pos` and `v.new` can be several assignments put together in their order: for a
#' repeated position the last one wins, as in sequential assignments.
#' A zero value removes the position.
#' @param ivl Interval table.
#' @param pos Pangenome positions.
#' @param v.new New values; 0 removes the position.
#' @param blocks Passed to ivlFromPieces().
#' @export
ivlSet <- function(ivl, pos, v.new, blocks = TRUE){
  if(length(pos) == 0) return(ivl)

  idx.last = !duplicated(pos, fromLast = TRUE)
  pos = pos[idx.last]
  v.new = v.new[idx.last]

  idx.ord = order(pos)
  pos = pos[idx.ord]
  v.new = v.new[idx.ord]

  n = length(pos)
  
  # Positions to clean, as ranges
  idx.first = c(TRUE, diff(pos) != 1)
  r = data.frame(beg = pos[idx.first], 
                 end = pos[c(which(idx.first)[-1] - 1, n)])
  ivl = ivlCut(ivl, r, blocks = FALSE)
  
  # New values as pieces: +1 in the position and +1 in the value
  v.nz = v.new != 0
  idx.cont = (diff(pos) == 1) & (diff(v.new) == 1) & v.nz[-1] & v.nz[-n]
  idx.first = which(c(TRUE, !idx.cont))
  idx.last = c(idx.first[-1] - 1, n)
  idx.nz = v.nz[idx.first]
  
  ivl = ivlFromPieces(c(ivl$pan.beg, pos[idx.first][idx.nz]),
                      c(ivl$len, (idx.last - idx.first + 1)[idx.nz]),
                      c(ivlVBeg(ivl), v.new[idx.first][idx.nz]), blocks = blocks)
  return(ivl)
}

#' Replace ranges by new pieces: `v[ranges] = 0`, then the pieces are put inside
#'
#' Ranges should not overlap and pieces should lie inside them.
#' @param ivl Interval table.
#' @param r Ranges to clean, data.frame(beg, end).
#' @param pieces New pieces, data.frame(pan.beg, len, v.beg).
#' @param blocks Passed to ivlFromPieces().
#' @export
ivlReplace <- function(ivl, r, pieces, blocks = TRUE){
  ivl = ivlCut(ivl, r, blocks = FALSE)
  ivl = ivlFromPieces(c(ivl$pan.beg, pieces$pan.beg),
                      c(ivl$len, pieces$len),
                      c(ivlVBeg(ivl), pieces$v.beg), blocks = blocks)
  return(ivl)
}

#' Pieces from (position, value) pairs given in increasing positions
#'
#' Runs of +1 in the position and +1 in the value become one piece; zeros are dropped.
#' @param pos Positions, increasing.
#' @param v Values at these positions.
#' @export
piecesFromPairs <- function(pos, v){
  n = length(pos)
  if(n == 0) return(piecesEmpty())
  v.nz = v != 0
  idx.cont = (diff(pos) == 1) & (diff(v) == 1) & v.nz[-1] & v.nz[-n]
  idx.first = which(c(TRUE, !idx.cont))
  idx.last = c(idx.first[-1] - 1, n)
  idx.nz = v.nz[idx.first]
  return(data.frame(pan.beg = pos[idx.first][idx.nz],
                    len = (idx.last - idx.first + 1)[idx.nz],
                    v.beg = v[idx.first][idx.nz]))
}

# ---- Accession axis ----

#' Accession coordinates (|value|) spanned by every interval
#' @param ivl Interval table.
#' @export
ivlAccRange <- function(ivl){
  v.beg = ivlVBeg(ivl)
  v.end = v.beg + ivl$len - 1
  return(data.frame(beg = pmin(abs(v.beg), abs(v.end)),
                    end = pmax(abs(v.beg), abs(v.end))))
}

#' Ranges of the accession axis which are covered more than once
#'
#' signed = TRUE:  duplicates of the signed value, as duplicated(v)
#' signed = FALSE: duplicates of |value|, as duplicated(abs(v))
#' Returns data.frame(dir, beg, end); dir is the sign of the group (1 if unsigned).
#' @param ivl Interval table.
#' @param signed If TRUE, duplicates of the signed value, otherwise of |value|.
#' @export
ivlDupRanges <- function(ivl, signed = TRUE){
  dup = data.frame(dir = numeric(0), beg = numeric(0), end = numeric(0))
  if(nrow(ivl) < 2) return(dup)

  acc.r = ivlAccRange(ivl)
  if(signed){
    dirs = ivl$delta
  } else {
    dirs = rep(1, nrow(ivl))
  }

  for(s.dir in unique(dirs)){
    idx = which(dirs == s.dir)
    if(length(idx) < 2) next

    # Coverage depth along the accession axis
    pos = c(acc.r$beg[idx], acc.r$end[idx] + 1)
    depth = c(rep(1, length(idx)), rep(-1, length(idx)))
    idx.ord = order(pos)
    pos = pos[idx.ord]
    depth = cumsum(depth[idx.ord])

    idx.last = c(pos[-1] != pos[-length(pos)], TRUE)
    pos = pos[idx.last]
    depth = depth[idx.last]

    i.dup = which(depth[-length(depth)] >= 2)
    if(length(i.dup) == 0) next

    r = rangesMerge(pos[i.dup], pos[i.dup + 1] - 1)
    dup = rbind(dup, data.frame(dir = s.dir, beg = r$beg, end = r$end))
  }
  return(dup)
}

#' TRUE if some value occurs twice (anyDuplicated over non-zero values)
#' @param ivl Interval table.
#' @param signed Passed to ivlDupRanges().
#' @export
ivlHasDup <- function(ivl, signed = TRUE){
  return(nrow(ivlDupRanges(ivl, signed = signed)) > 0)
}

#' Remove all positions whose value is duplicated
#'
#' The legacy `v[v %in% dup.values] = 0`: every copy of a duplicated value is removed.
#' @param ivl Interval table.
#' @param signed Passed to ivlDupRanges().
#' @param blocks Passed to ivlFromPieces().
#' @export
ivlRemoveDup <- function(ivl, signed = TRUE, blocks = TRUE){
  dup = ivlDupRanges(ivl, signed = signed)
  if(nrow(dup) == 0) return(ivl)

  acc.r = ivlAccRange(ivl)
  v.beg = ivlVBeg(ivl)
  pan.beg = as.numeric(ivl$pan.beg)
  if(signed){
    dirs = ivl$delta
  } else {
    dirs = rep(1, nrow(ivl))
  }

  r.cut = data.frame(beg = numeric(0), end = numeric(0))
  for(s.dir in unique(dup$dir)){
    idx = which(dirs == s.dir)
    dup.dir = dup[dup$dir == s.dir,,drop=F]
    x = rangesOverlap(acc.r$beg[idx], acc.r$end[idx], dup.dir$beg, dup.dir$end)
    if(length(x$i.q) == 0) next

    # From accession coordinates back to the pangenome
    i = idx[x$i.q]
    idx.plus = v.beg[i] > 0
    r.cut = rbind(r.cut,
                  data.frame(beg = ifelse(idx.plus, pan.beg[i] + x$beg - v.beg[i], pan.beg[i] - x$end - v.beg[i]),
                             end = ifelse(idx.plus, pan.beg[i] + x$end - v.beg[i], pan.beg[i] - x$beg - v.beg[i])))
  }

  return(ivlCut(ivl, r.cut, blocks = blocks))
}

# ---- Lookups ----

#' The last non-zero value at or before the position (`fillPrev(v)[pos]`), 0 if none
#' @param ivl Interval table.
#' @param pos Pangenome positions.
#' @export
ivlPrevAt <- function(ivl, pos){
  v = rep(0, length(pos))
  if((nrow(ivl) == 0) | (length(pos) == 0)) return(v)

  pan.beg = as.numeric(ivl$pan.beg)
  pan.end = ivlPanEnd(ivl)
  v.beg = ivlVBeg(ivl)

  i = findInterval(pos, pan.beg)
  idx = i > 0
  v[idx] = v.beg[i[idx]] + (pmin(pos[idx], pan.end[i[idx]]) - pan.beg[i[idx]])
  return(v)
}

#' Number of non-zero positions at or before the position (`cumsum(v != 0)[pos]`)
#' @param ivl Interval table.
#' @param pos Pangenome positions.
#' @export
ivlCountTo <- function(ivl, pos){
  n = rep(0, length(pos))
  if((nrow(ivl) == 0) | (length(pos) == 0)) return(n)

  pan.beg = as.numeric(ivl$pan.beg)
  pan.end = ivlPanEnd(ivl)
  len.cum = cumsum(pan.end - pan.beg + 1)

  i = findInterval(pos, pan.beg)
  idx = i > 0
  n[idx] = len.cum[i[idx]] - (pan.end[i[idx]] - pmin(pos[idx], pan.end[i[idx]]))
  return(n)
}

#' The first non-zero value at or after the position (`fillNext(v)[pos]`), 0 if none
#' @param ivl Interval table.
#' @param pos Pangenome positions.
#' @export
ivlNextAt <- function(ivl, pos){
  v = rep(0, length(pos))
  if((nrow(ivl) == 0) | (length(pos) == 0)) return(v)

  pan.beg = as.numeric(ivl$pan.beg)
  pan.end = ivlPanEnd(ivl)
  v.beg = ivlVBeg(ivl)

  i = findInterval(pos - 1, pan.end) + 1
  idx = i <= nrow(ivl)
  v[idx] = v.beg[i[idx]] + (pmax(pos[idx], pan.beg[i[idx]]) - pan.beg[i[idx]])
  return(v)
}

#' Paint spans `[beg, end]` in the order of `id` (a larger id overwrites a smaller one)
#' and read the painted id at positions (0 if nothing was painted there)
#' @param span.beg Begins of the spans.
#' @param span.end Ends of the spans.
#' @param id Id of every span.
#' @param pos Positions to read.
#' @export
spansAtLast <- function(span.beg, span.end, id, pos){
  res = rep(0, length(pos))
  if((length(span.beg) == 0) | (length(pos) == 0)) return(res)
  
  # Elementary segments
  seg.beg = sort(unique(c(span.beg, span.end + 1)))
  i.first = match(span.beg, seg.beg)
  i.last = match(span.end + 1, seg.beg) - 1
  n.seg = i.last - i.first + 1
  
  i.seg = sequence(n.seg, from = i.first)
  id.seg = rep(id, n.seg)
  idx.ord = order(i.seg, -id.seg)
  idx.max = !duplicated(i.seg[idx.ord])
  seg.id = rep(0, length(seg.beg))
  seg.id[i.seg[idx.ord][idx.max]] = id.seg[idx.ord][idx.max]
  
  i = findInterval(pos, seg.beg)
  res[i > 0] = seg.id[i[i > 0]]
  return(res)
}

#' Block id at accession coordinates, as the legacy blocks vector
#'
#' The legacy code fills the span of every block over the accession axis in the
#' order of blocks along the pangenome, a later block overwrites an earlier one.
#' So the answer is the largest block id whose span covers the position (0 if none).
#' @param ivl Interval table.
#' @param pos Accession coordinates.
#' @export
ivlBlockAtLast <- function(ivl, pos){
  if((nrow(ivl) == 0) | (length(pos) == 0)) return(rep(0, length(pos)))
  
  acc.r = ivlAccRange(ivl)
  b.beg = tapply(acc.r$beg, ivl$block, min)
  b.end = tapply(acc.r$end, ivl$block, max)
  b.num = as.numeric(names(b.beg))
  
  return(spansAtLast(b.beg, b.end, b.num, pos))
}

#' Breaks of one accession: jumps between neighbouring intervals within one block
#'
#' Interval version of the legacy code:
#'   `v = v[v != 0]; i.br.acc = which(abs(diff(v)) != 1)`; same block on both sides.
#' Inside an interval the value grows by 1, so jumps can be only between intervals.
#' Columns and their types are as in the legacy data.frame.
#' @param ivl Interval table.
#' @export
ivlBreaks <- function(ivl){
  df = data.frame(val.beg = numeric(0), val.end = numeric(0),
                  idx.beg = integer(0), idx.end = integer(0))
  n = nrow(ivl)
  if(n < 2) return(df)

  v.beg = ivlVBeg(ivl)
  v.end = v.beg + ivl$len - 1
  i.br.acc = which(abs(v.beg[-1] - v.end[-n]) != 1)
  if(length(i.br.acc) == 0) return(df)

  df = data.frame(val.beg = v.end[i.br.acc],
                  val.end = v.beg[i.br.acc + 1],
                  idx.beg = as.integer(ivlPanEnd(ivl)[i.br.acc]),
                  idx.end = ivl$pan.beg[i.br.acc + 1])

  df = df[ivlBlockAtLast(ivl, abs(df$val.beg)) == ivlBlockAtLast(ivl, abs(df$val.end)),]
  return(df)
}

#' Rank of values among all positions covered by ranges, ties averaged
#'
#' Ranges can overlap (then the positions are counted as many times as covered).
#' The same as rank() over the expanded values, at the values `val`.
#' @param r.beg Begins of the ranges.
#' @param r.end Ends of the ranges.
#' @param val Values to rank.
#' @export
rangesRank <- function(r.beg, r.end, val){
  r.beg = sort(r.beg)
  r.end = sort(r.end)
  sum.beg = c(0, cumsum(r.beg))
  sum.end = c(0, cumsum(r.end))
  
  # Number of positions with value <= x
  nLeq <- function(x){
    n.beg = findInterval(x, r.beg)      # ranges with beg <= x
    n.end = findInterval(x - 1, r.end)  # ranges with end <  x
    return(n.beg * (x + 1) - sum.beg[n.beg + 1] - (n.end * x - sum.end[n.end + 1]))
  }
  
  n.less = nLeq(val - 1)
  n.eq = nLeq(val) - n.less
  return(n.less + (n.eq + 1) / 2)
}

#' Rank of |values| among all non-zero positions, ties averaged
#'
#' The same as `rank(abs(v[v != 0]))` at these values, without expanding anything.
#' @param ivl Interval table.
#' @param val Values; their absolute values are ranked.
#' @export
ivlRank <- function(ivl, val){
  acc.r = ivlAccRange(ivl)
  return(rangesRank(acc.r$beg, acc.r$end, abs(val)))
}

# ---- Maps between two axes ----

#' Values of a table taken through a linear map
#'
#' Positions a of segments `[a.beg, a.beg + len - 1]` go to the positions of the
#' table q = q.beg + dir * (a - a.beg). Returns pieces over the a-axis with values
#' dir * v(q); they grow by +1 along a for both directions. i.s - index of the segment.
#' @param ivl Interval table on the q-axis.
#' @param a.beg First a-positions of the segments.
#' @param len Lengths of the segments.
#' @param q.beg q-positions corresponding to `a.beg`.
#' @param dir Direction of every segment, +1 or -1.
#' @export
ivlPull <- function(ivl, a.beg, len, q.beg, dir){
  if((nrow(ivl) == 0) | (length(a.beg) == 0)) return(piecesEmpty())

  q.end = q.beg + dir * (len - 1)
  pan.beg = as.numeric(ivl$pan.beg)
  v.beg = ivlVBeg(ivl)
  x = rangesOverlap(pmin(q.beg, q.end), pmax(q.beg, q.end), pan.beg, ivlPanEnd(ivl))

  i.s = x$i.q
  i.t = x$i.t
  idx.plus = dir[i.s] > 0

  pieces = data.frame(pan.beg = ifelse(idx.plus,
                                       a.beg[i.s] + (x$beg - q.beg[i.s]),
                                       a.beg[i.s] + (q.beg[i.s] - x$end)),
                      len = x$end - x$beg + 1,
                      v.beg = ifelse(idx.plus,
                                     v.beg[i.t] + (x$beg - pan.beg[i.t]),
                                     -(v.beg[i.t] + (x$end - pan.beg[i.t]))),
                      i.s = i.s)
  return(pieces)
}

#' Positions where two sets of pieces have the same value; pieces of p1 are returned
#' @param p1 Pieces, data.frame(pan.beg, len, v.beg).
#' @param p2 Pieces to compare with.
#' @export
piecesEqual <- function(p1, p2){
  if((nrow(p1) == 0) | (nrow(p2) == 0)) return(piecesEmpty())

  p2 = p2[order(p2$pan.beg),,drop=F]
  x = rangesOverlap(p1$pan.beg, p1$pan.beg + p1$len - 1,
                    p2$pan.beg, p2$pan.beg + p2$len - 1)

  idx.same = (p1$v.beg[x$i.q] - p1$pan.beg[x$i.q]) == (p2$v.beg[x$i.t] - p2$pan.beg[x$i.t])
  i = x$i.q[idx.same]
  pos.b = x$beg[idx.same]
  pos.e = x$end[idx.same]

  return(data.frame(pan.beg = pos.b,
                    len = pos.e - pos.b + 1,
                    v.beg = p1$v.beg[i] + (pos.b - p1$pan.beg[i])))
}

# ---- Counters along the pangenome axis ----

#' Add +1 in ranges to a counter data.frame(beg, end, cnt)
#'
#' Interval version of `idx.trust[idx] = idx.trust[idx] + 1`.
#' @param cnt Counter, data.frame(beg, end, cnt).
#' @param r Ranges, data.frame(beg, end).
#' @export
cntAddRanges <- function(cnt, r){
  pos = c(cnt$beg, cnt$end + 1, r$beg, r$end + 1)
  if(length(pos) == 0) return(data.frame(beg = numeric(0), end = numeric(0), cnt = numeric(0)))
  depth = c(cnt$cnt, -cnt$cnt, rep(1, nrow(r)), rep(-1, nrow(r)))

  idx.ord = order(pos)
  pos = pos[idx.ord]
  depth = cumsum(depth[idx.ord])
  idx.last = c(pos[-1] != pos[-length(pos)], TRUE)
  pos = pos[idx.last]
  depth = depth[idx.last]

  i = which(depth[-length(depth)] != 0)
  cnt = data.frame(beg = pos[i], end = pos[i + 1] - 1, cnt = depth[i])

  # Glue neighbours with the same value
  if(nrow(cnt) > 1){
    idx.same = c(FALSE, (cnt$beg[-1] == cnt$end[-nrow(cnt)] + 1) & (cnt$cnt[-1] == cnt$cnt[-nrow(cnt)]))
    idx.last = c(!idx.same[-1], TRUE)
    cnt = data.frame(beg = cnt$beg[!idx.same], end = cnt$end[idx.last], cnt = cnt$cnt[!idx.same])
  }
  return(cnt)
}

#' Write a counter as an `[n x 3]` table: beg | end | cnt
#' @param file Path to the HDF5 file.
#' @param s.name Name of the dataset.
#' @param cnt Counter, data.frame(beg, end, cnt).
#' @param len.pan Length of the pangenome axis, stored as the attribute `len.pan`.
#' @export
h5CntWrite <- function(file, s.name, cnt, len.pan){
  m = cbind(cnt$beg, cnt$end, cnt$cnt)
  if(nrow(m) == 0) m = matrix(0, nrow = 1, ncol = 3)
  storage.mode(m) = "integer"
  suppressMessages({
    try(rhdf5::h5delete(file, s.name), silent = TRUE)
    rhdf5::h5write(m, file, s.name)
    fid = rhdf5::H5Fopen(file)
    did = rhdf5::H5Dopen(fid, s.name)
    rhdf5::h5writeAttribute(as.numeric(len.pan), did, "len.pan")
    rhdf5::H5Dclose(did)
    rhdf5::H5Fclose(fid)
  })
  invisible(NULL)
}

#' Read a counter
#' @param file Path to the HDF5 file.
#' @param s.name Name of the dataset.
#' @export
h5CntRead <- function(file, s.name){
  m = rhdf5::h5read(file, s.name)
  cnt = data.frame(beg = as.numeric(m[,1]), end = as.numeric(m[,2]), cnt = as.numeric(m[,3]))
  return(cnt[cnt$cnt != 0,,drop=F])
}

#' Paint pieces one over another: where pieces overlap, the one with the larger
#' `ord` wins (as sequential assignments `v[pos] = ...` in the order of `ord`).
#' A piece with v.beg == 0 is an eraser: it sets zeros over its whole length.
#' @param pieces Pieces, data.frame(pan.beg, len, v.beg, ord).
#' @export
piecesPaint <- function(pieces){
  n = nrow(pieces)
  if(n == 0) return(piecesEmpty())
  
  pan.end = pieces$pan.beg + pieces$len - 1
  
  # Elementary segments
  pos.bound = sort(unique(c(pieces$pan.beg, pan.end + 1)))
  i.first = match(pieces$pan.beg, pos.bound)
  i.last = match(pan.end + 1, pos.bound) - 1
  n.seg = i.last - i.first + 1
  
  i.seg = sequence(n.seg, from = i.first)
  i.p = rep(seq_len(n), n.seg)
  
  # The winner of every segment
  idx.ord = order(i.seg, -pieces$ord[i.p])
  idx.win = !duplicated(i.seg[idx.ord])
  i.seg = i.seg[idx.ord][idx.win]
  i.p = i.p[idx.ord][idx.win]
  
  pos.b = pos.bound[i.seg]
  pos.e = pos.bound[i.seg + 1] - 1
  v.beg = pieces$v.beg[i.p] + (pos.b - pieces$pan.beg[i.p])
  
  # Pieces with zero value erase what was below
  idx.nz = pieces$v.beg[i.p] != 0
  pieces = data.frame(pan.beg = pos.b[idx.nz],
                      len = (pos.e - pos.b + 1)[idx.nz],
                      v.beg = v.beg[idx.nz])
  return(pieces)
}

#' Correspondence of an alignment to the base (getCorresp2BaseSign) as intervals
#'
#' Every row of `x` (an HSP with aligned strings V8 / V9) gives pieces where both
#' strings have letters; a later row overwrites an earlier one, as in the legacy loop.
#' @param x HSP table with aligned strings V8 / V9, coordinates V2, V4, V5 and the column dir.
#' @export
getCorresp2BaseIvl <- function(x){
  if(nrow(x) == 0) return(ivlEmpty())
  
  # One pass over the aligned strings in C++ (src/interval.cpp)
  pieces = pannagram:::hspPiecesCpp(x$V8, x$V9, 
                                    as.numeric(x$V2), as.numeric(x$V4), as.numeric(x$V5), 
                                    as.numeric(x$dir))
  pieces = as.data.frame(pieces)
  if(nrow(pieces) == 0) return(ivlEmpty())
  
  return(ivlFromPiecesDf(piecesPaint(pieces)))
}

# ---- Sequences of pieces ----

#' Reverse complement of a whole chromosome (one string)
#' @param genome Chromosome as one string.
#' @export
genomeRc <- function(genome){
  genome.rc = chartr('ACGTRYSWKMBDHVN', 'TGCAYRSWMKVHDBN', 
                     intToUtf8(rev(utf8ToInt(genome))))
  return(genome.rc)
}

#' Sequences of pieces: one string per piece
#'
#' A piece with v.beg > 0 is the substring of `genome` from v.beg; a piece with
#' v.beg < 0 runs v.beg, v.beg+1, ... (positions |v.beg|, |v.beg|-1, ...), which is
#' the substring of the reverse-complement genome. 
#' @param pieces Pieces, data.frame(pan.beg, len, v.beg).
#' @param genome Chromosome as one string (upper case).
#' @param genome.rc genomeRc(genome).
#' @export
piecesSeq <- function(pieces, genome, genome.rc){
  n = nrow(pieces)
  s.pieces = character(n)
  if(n == 0) return(s.pieces)
  
  v.beg = pieces$v.beg
  v.end = pieces$v.beg + pieces$len - 1
  if(any(v.beg == 0) | any(sign(v.beg) != sign(v.end))) stop('Pieces cross zero')
  
  len.genome = nchar(genome)
  if(max(abs(c(v.beg, v.end))) > len.genome) stop('Pieces are out of the genome')
  
  idx.plus = v.beg > 0
  idx.mins = !idx.plus
  if(any(idx.plus)){
    s.pieces[idx.plus] = substring(genome, v.beg[idx.plus], v.end[idx.plus])
  }
  if(any(idx.mins)){
    s.pieces[idx.mins] = substring(genome.rc, 
                                   len.genome + v.beg[idx.mins] + 1, 
                                   len.genome + v.end[idx.mins] + 1)
  }
  return(s.pieces)
}
