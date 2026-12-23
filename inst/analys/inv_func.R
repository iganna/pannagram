# Inversions from the alignment: synteny blocks of every accession -> common breakpoints ->
# segments of the pangenome -> junctions of segments in every accession -> inversions
#
# An inversion is seen by its two junctions (tail-tail and head-head), so it does not depend
# on other rearrangements of the accession or on its missing data. No accession is a
# reference; an inversion which all accessions share relative to the pangenome coordinate
# is not an event and is not reported (parsimony).

# ***********************************************************************
# ---- Blocks and breakpoints of one accession ----

#' Synteny Blocks of an Accession without Small Rearrangements
#'
#' Positions duplicated in the accession are removed. Blocks shorter than \code{len.min}
#' (aligned positions) are removed step by step, from the smallest ones: after a small
#' block inside a large one is removed, the two parts of the large block merge.
#' If most of the chromosome is aligned on the minus strand, the accession is flipped:
#' the orientation of a whole chromosome is a convention of the assembly. The same is
#' the start of a circular chromosome: if the rotation of the accession coordinates to
#' the start of the pangenome decreases the number of blocks, they are rotated.
#'
#' @param ivl Interval table of the accession.
#' @param len.min Minimal length of a block.
#'
#' @return Interval table without small blocks, \code{block} recomputed.
#'
#' @author Anna A. Igolkina
#' @export
invBlocks <- function(ivl, len.min){

  ivl = ivl[order(ivl$pan.beg),,drop=F]
  ivl = ivlRemoveDup(ivl, signed = F, blocks = F)
  if(nrow(ivl) == 0) return(ivl)

  # Flip the whole chromosome
  if(sum(ivl$len[ivl$delta < 0]) > sum(ivl$len) / 2){
    acc.max = max(ivlAccRange(ivl)$end) + 1
    ivl$acc.beg = as.integer(acc.max - ivl$acc.beg)
    ivl$delta = -ivl$delta
  }

  for(len.thr in len.min / c(16, 8, 4, 2, 1)){
    if(nrow(ivl) == 0) break
    ivl$block = ivlBlocks(ivl)
    len.block = tapply(ivl$len, ivl$block, sum)
    idx.small = as.numeric(names(len.block)[len.block < len.thr])
    ivl = ivl[!(ivl$block %in% idx.small),,drop=F]
  }
  if(nrow(ivl) == 0) return(ivl)
  ivl$block = ivlBlocks(ivl)

  # Circular chromosome with another start: the accession coordinates are rotated to
  # the start of the pangenome, if it decreases the number of blocks
  if((max(ivl$block) > 1) & (ivl$delta[1] > 0)){
    acc.start = ivl$acc.beg[1]
    acc.max = max(ivlAccRange(ivl)$end)
    ivl.rot = ivl
    ivl.rot$acc.beg = as.integer(ifelse(ivl$acc.beg >= acc.start,
                                        ivl$acc.beg - acc.start + 1,
                                        ivl$acc.beg - acc.start + 1 + acc.max))
    ivl.rot$block = ivlBlocks(ivl.rot)
    if(max(ivl.rot$block) < max(ivl$block)) ivl = ivl.rot
  }
  rownames(ivl) = NULL

  return(ivl)
}


#' Breakpoints between Synteny Blocks of an Accession
#'
#' @param ivl Interval table after \code{invBlocks}.
#'
#' @return data.frame(lo, hi): the last pangenome position before the breakpoint and
#' the first position after it.
#'
#' @author Anna A. Igolkina
#' @export
invBreaks <- function(ivl){
  brk = data.frame(lo = numeric(0), hi = numeric(0))
  if(nrow(ivl) == 0) return(brk)

  b.lo = tapply(as.numeric(ivl$pan.beg), ivl$block, min)
  b.hi = tapply(ivlPanEnd(ivl), ivl$block, max)
  idx.ord = order(b.lo)
  b.lo = b.lo[idx.ord]
  b.hi = b.hi[idx.ord]

  n = length(b.lo)
  if(n < 2) return(brk)
  brk = data.frame(lo = as.numeric(b.hi[-n]), hi = as.numeric(b.lo[-1]))
  return(brk)
}

# ***********************************************************************
# ---- Common breakpoints and segments ----

#' Clusters of Breakpoints of all Accessions
#'
#' Breakpoints closer than \code{tol} are one breakpoint with ragged ends (single linkage).
#' A breakpoint wider than \code{tol} (a gap of the accession at the breakpoint) does not
#' join breakpoints: it is used only if it does not overlap the narrow ones.
#'
#' @param brk data.frame(lo, hi) of breakpoints of all accessions.
#' @param tol Tolerance, bp.
#'
#' @return data.frame(a.lo, a.hi, b.lo, b.hi): the range of the last positions before
#' the breakpoint (a) and of the first positions after it (b) over the accessions.
#'
#' @author Anna A. Igolkina
#' @export
invClusters <- function(brk, tol){

  getClusters <- function(brk){
    if(nrow(brk) == 0) return(data.frame(a.lo = numeric(0), a.hi = numeric(0),
                                         b.lo = numeric(0), b.hi = numeric(0)))
    brk = brk[order(brk$lo),,drop=F]
    n = nrow(brk)

    hi.max = cummax(brk$hi)
    idx.new = c(TRUE, brk$lo[-1] > hi.max[-n] + tol)
    cl = cumsum(idx.new)

    return(data.frame(a.lo = as.numeric(tapply(brk$lo, cl, min)),
                      a.hi = as.numeric(tapply(brk$lo, cl, max)),
                      b.lo = as.numeric(tapply(brk$hi, cl, min)),
                      b.hi = as.numeric(tapply(brk$hi, cl, max))))
  }

  idx.wide = (brk$hi - brk$lo) > tol
  brk.narrow = brk[!idx.wide,,drop=F]
  brk.wide = brk[idx.wide,,drop=F]

  cl = getClusters(brk.narrow)
  x = rangesOverlap(brk.wide$lo, brk.wide$hi, cl$a.lo, cl$b.hi)
  brk.wide = brk.wide[!(seq_len(nrow(brk.wide)) %in% x$i.q),,drop=F]
  if(nrow(brk.wide) == 0) return(cl)

  return(getClusters(rbind(brk.narrow, brk.wide)))
}


#' Orientation and Position of an Accession in Segments
#'
#' A segment is the part of the pangenome between two clusters of breakpoints; its core
#' is free of the ragged ends of all accessions. The accession is present in a segment,
#' if its largest block covers at least \code{min(len.min, half of the core)} of the core.
#'
#' @param ivl Interval table after \code{invBlocks}.
#' @param core.beg Begins of the cores of segments, sorted.
#' @param core.end Ends of the cores of segments.
#' @param len.min Minimal length of a block.
#'
#' @return data.frame(dir, pos): orientation (0 - absent) and the accession coordinate
#' in the middle of the longest piece of the largest block.
#'
#' @author Anna A. Igolkina
#' @export
invSegments <- function(ivl, core.beg, core.end, len.min){
  n.seg = length(core.beg)
  res = data.frame(dir = rep(0, n.seg), pos = rep(0, n.seg))
  if(nrow(ivl) == 0) return(res)

  x = rangesOverlap(as.numeric(ivl$pan.beg), ivlPanEnd(ivl), core.beg, core.end)
  if(length(x$i.q) == 0) return(res)
  x = data.frame(i.ivl = x$i.q, i.seg = x$i.t, beg = x$beg, end = x$end)
  x$len = x$end - x$beg + 1
  x$block = ivl$block[x$i.ivl]

  # The largest block in every segment
  b.len = aggregate(len ~ i.seg + block, data = x, FUN = sum)
  b.len = b.len[order(b.len$i.seg, -b.len$len),]
  b.len = b.len[!duplicated(b.len$i.seg),]
  core.len = core.end[b.len$i.seg] - core.beg[b.len$i.seg] + 1
  b.len = b.len[b.len$len >= pmin(len.min, core.len / 2),]
  if(nrow(b.len) == 0) return(res)

  # The longest piece of this block
  x = x[paste(x$i.seg, x$block) %in% paste(b.len$i.seg, b.len$block),]
  x = x[order(x$i.seg, -x$len),]
  x = x[!duplicated(x$i.seg),]

  pos.mid = floor((x$beg + x$end) / 2)
  v.mid = ivlVBeg(ivl)[x$i.ivl] + (pos.mid - ivl$pan.beg[x$i.ivl])

  res$dir[x$i.seg] = sign(v.mid)
  res$pos[x$i.seg] = abs(v.mid)
  return(res)
}

# ***********************************************************************
# ---- Junctions of one accession ----

#' Adjacencies of Segments in an Accession
#'
#' Ends of segments: the head (left end in the pangenome) of segment k is 2k-1, the tail
#' is 2k. The ends of the chromosome are segments 0 (tail 0) and n+1 (head 2n+1).
#' An adjacency is collinear, if it joins the tail of a segment with the head of the next
#' present segment. Adjacencies do not depend on the orientation of the accession, only
#' the ends of the chromosome do: they are taken in the orientation with more collinear
#' adjacencies (the inversion of a whole chromosome is a convention of the assembly).
#'
#' @param dir Orientation of segments in the accession (0 - absent).
#' @param pos Accession coordinates of segments.
#'
#' @return data.frame(e1, e2, coll): ends of adjacencies (e1 < e2) and whether they are
#' collinear; NULL if no segment is present.
#'
#' @author Anna A. Igolkina
#' @export
invAdjacencies <- function(dir, pos){
  n.seg = length(dir)
  idx.pres = which(dir != 0)
  if(length(idx.pres) == 0) return(NULL)

  s = idx.pres[order(pos[idx.pres])]
  d = dir[s]
  ends = as.vector(rbind(ifelse(d > 0, 2 * s - 1, 2 * s),
                         ifelse(d > 0, 2 * s, 2 * s - 1)))
  # Number of present segments in 1..k is n.pres[k + 1]
  n.pres = cumsum(c(0, dir != 0, 0))

  getAdj <- function(e){
    e = matrix(e, ncol = 2, byrow = T)
    adj = data.frame(e1 = pmin(e[,1], e[,2]), e2 = pmax(e[,1], e[,2]))
    u = adj$e1 / 2
    v = (adj$e2 + 1) / 2
    adj$coll = (adj$e1 %% 2 == 0) & (adj$e2 %% 2 == 1)
    adj$coll[adj$coll] = (n.pres[v[adj$coll]] == n.pres[u[adj$coll] + 1])
    return(adj)
  }

  adj = getAdj(c(0, ends, 2 * n.seg + 1))
  adj.flip = getAdj(c(2 * n.seg + 1, ends, 0))
  if(sum(adj.flip$coll) > sum(adj$coll)) adj = adj.flip
  return(adj)
}


#' Orientation of a Range of Segments between its Neighbours
#'
#' The range is a unit: its first and last anchors (or the strand of a single anchor) give
#' its direction, the nearest anchors outside the outer range give the direction of the
#' neighbourhood. Anchors are present segments not shorter than \code{len.anchor}: small
#' pieces may be moved at the ragged ends. Nested rearrangements inside the range do not
#' change the order of its ends.
#'
#' @param dir Orientation of segments in the accession (0 - absent).
#' @param pos Accession coordinates of segments.
#' @param len Lengths of segments.
#' @param o1,c1,c2,o2 Segments of the outer range and of the core.
#' @param len.anchor Minimal length of an anchor.
#'
#' @return -1 - the core is inverted between the neighbours, 1 - collinear with them,
#' 0 - no data or the core is not between the neighbours.
#'
#' @author Anna A. Igolkina
#' @export
invUnit <- function(dir, pos, len, o1, c1, c2, o2, len.anchor){
  idx.pres = which(dir != 0)
  k = idx.pres[(idx.pres >= c1) & (idx.pres <= c2)]
  if(length(k) == 0) return(0)
  k.anchor = k[len[k] >= len.anchor]
  if(length(k.anchor) > 0) k = k.anchor

  idx.anchor = idx.pres[len[idx.pres] >= len.anchor]
  k.l = idx.anchor[idx.anchor < o1]
  k.r = idx.anchor[idx.anchor > o2]
  if(length(k.l) == 0) k.l = idx.pres[idx.pres < o1]
  if(length(k.r) == 0) k.r = idx.pres[idx.pres > o2]
  k.l = tail(k.l, 1)
  k.r = head(k.r, 1)
  if(length(c(k.l, k.r)) == 0) return(0)

  k.ends = c(k[1], k[length(k)])
  if(length(k) == 1){
    d.core = dir[k]
  } else {
    d.core = sign(pos[k.ends[2]] - pos[k.ends[1]])
  }

  if((length(k.l) == 1) & (length(k.r) == 1)){
    p.lo = min(pos[c(k.l, k.r)])
    p.hi = max(pos[c(k.l, k.r)])
    if(any(pos[k.ends] < p.lo) | any(pos[k.ends] > p.hi)) return(0)
    d.flank = sign(pos[k.r] - pos[k.l])
  } else {
    # One neighbour (the end of the chromosome): its side of the core
    p.core = mean(pos[k.ends])
    if(length(k.l) == 1){
      d.flank = sign(p.core - pos[k.l])
    } else {
      d.flank = sign(pos[k.r] - p.core)
    }
  }
  return(ifelse(d.core == d.flank, 1, -1))
}


#' Inversions of an Accession from its Junctions
#'
#' An inversion of segments [i, j] has two junctions: the tail of the left neighbour with
#' the tail of j, and the head of i with the head of the right neighbour (with the other
#' end of a neighbour, if it is inverted as well: adjacent inversions). The ends of an
#' inversion are often ragged: small pieces at the breakpoints are rearranged again.
#' So a tail-tail junction and a head-head junction make an inversion, if their ranges
#' share the core, the rest (breakpoint regions) is at most \code{frac.ragged} of the core,
#' and the core is reversed relative to the segments around (otherwise it is a small piece,
#' which is moved and inverted, not an inversion of the core).
#'
#' @param dir Orientation of segments in the accession (0 - absent).
#' @param pos Accession coordinates of segments.
#' @param adj Adjacencies after \code{invAdjacencies}.
#' @param seg.beg Begins of segments in the pangenome.
#' @param seg.end Ends of segments in the pangenome.
#' @param frac.ragged Maximal length of breakpoint regions relative to the core.
#'
#' @return A list with \code{inv}: data.frame(o1, c1, c2, o2): segments of the outer range
#' and of the core of inversions; and \code{used}: adjacencies explained by the inversions.
#'
#' @author Anna A. Igolkina
#' @export
invJunctions <- function(dir, pos, adj, seg.beg, seg.end, frac.ragged){
  inv = data.frame(o1 = numeric(0), c1 = numeric(0), c2 = numeric(0), o2 = numeric(0))
  used = rep(FALSE, nrow(adj))
  res.empty = list(inv = inv, used = used)

  # Left junction of an inversion [.., v]: the tail of v with an end of a segment u < v
  # (the tail of u, or its head, if u is inverted too: adjacent inversions);
  # right junction of an inversion [x, ..]: the head of x with an end of a segment y > x
  s1 = ceiling(adj$e1 / 2)
  s2 = ceiling(adj$e2 / 2)
  idx.tt = which((adj$e2 %% 2 == 0) & (s1 < s2))
  idx.hh = which((adj$e1 %% 2 == 1) & (s1 < s2))
  if((length(idx.tt) == 0) | (length(idx.hh) == 0)) return(res.empty)

  # Pairs of a left junction (u, v): range [u+1, v], and a right junction (x, y): range [x, y-1]
  p = expand.grid(i.tt = idx.tt, i.hh = idx.hh)
  p = p[p$i.tt != p$i.hh,,drop=F]
  u = s1[p$i.tt]
  v = s2[p$i.tt]
  x = s1[p$i.hh]
  y = s2[p$i.hh]
  # The neighbour is an adjacent inversion: it starts (ends) right at the breakpoint
  n.seg = length(dir)
  seg.pres = c(0, which(dir != 0), n.seg + 1)
  pres.after = seg.pres[findInterval(v, seg.pres) + 1]
  pres.before = seg.pres[findInterval(x - 1, seg.pres)]
  y = ifelse(adj$e2[p$i.hh] %% 2 == 0, pmin(y, pres.after), y)
  u = ifelse(adj$e1[p$i.tt] %% 2 == 1, pmax(u, pres.before), u)
  p$c1 = pmax(u + 1, x)
  p$c2 = pmin(v, y - 1)
  p$o1 = pmin(u + 1, x)
  p$o2 = pmax(v, y - 1)
  p = p[p$c1 <= p$c2,,drop=F]
  if(nrow(p) == 0) return(res.empty)

  # Lengths by present segments: absent ones are not ragged ends, they make the breakpoint
  # uncertain only
  is.pres = c(dir != 0, TRUE)
  pres.next = rev(cummin(rev(ifelse(is.pres, seq_len(n.seg + 1), Inf))))
  pres.prev = cummax(ifelse(is.pres, seq_len(n.seg + 1), 0))
  p = p[pres.next[p$c1] <= pres.prev[p$c2],,drop=F]
  if(nrow(p) == 0) return(res.empty)
  o1 = pres.next[p$o1]
  c1 = pres.next[p$c1]
  c2 = pres.prev[p$c2]
  o2 = pres.prev[p$o2]
  p$len.core = seg.end[c2] - seg.beg[c1] + 1
  p$len.ragged = (seg.beg[c1] - seg.beg[o1]) + (seg.end[o2] - seg.end[c2])
  # Present length outside the core: up to the ragged ends, the inversion of the whole
  # chromosome is not an event
  len.cum = c(0, cumsum((seg.end - seg.beg + 1) * (dir != 0)))
  len.out = len.cum[c1] + (len.cum[n.seg + 1] - len.cum[c2 + 1])
  p = p[(p$len.ragged <= frac.ragged * p$len.core) &
        (len.out > frac.ragged * p$len.core),,drop=F]
  if(nrow(p) == 0) return(res.empty)

  # The core is inverted between the segments around the inversion; anchors are segments
  # larger than small pieces at the ragged ends
  len.seg = seg.end - seg.beg + 1
  p = p[mapply(function(o1, c1, c2, o2, len.core)
                 invUnit(dir, pos, len.seg, o1, c1, c2, o2, frac.ragged / 10 * len.core) == -1,
               p$o1, p$c1, p$c2, p$o2, p$len.core),,drop=F]
  if(nrow(p) == 0) return(res.empty)

  # Every junction is in one inversion: the least ragged pairs first
  # (a junction between adjacent inversions is the left one of an inversion and the right
  # one of another)
  p = p[order(p$len.ragged, -p$len.core),,drop=F]
  p = p[!duplicated(p$i.tt),,drop=F]
  p = p[!duplicated(p$i.hh),,drop=F]

  # Inversions of one genome, seen by their junctions, are nested or disjoint: crossing
  # ones are a complex rearrangement
  n = nrow(p)
  idx.cross = rep(FALSE, n)
  for(i in seq_len(n)){
    idx.cross[i] = any(((p$c1 < p$c1[i]) & (p$c2 >= p$c1[i]) & (p$c2 < p$c2[i])) |
                       ((p$c1 > p$c1[i]) & (p$c1 <= p$c2[i]) & (p$c2 > p$c2[i])))
  }
  p = p[!idx.cross,,drop=F]
  if(nrow(p) == 0) return(res.empty)

  inv = p[, c('o1', 'c1', 'c2', 'o2')]
  rownames(inv) = NULL

  # Explained junctions: the pairs and the ones inside the breakpoint regions
  used[c(p$i.tt, p$i.hh)] = TRUE
  for(i in seq_len(nrow(inv))){
    inLeft = function(s) (s >= inv$o1[i] - 1) & (s <= inv$c1[i])
    inRight = function(s) (s >= inv$c2[i]) & (s <= inv$o2[i] + 1)
    used = used | ((inLeft(s1) | inRight(s1)) & (inLeft(s2) | inRight(s2)))
  }
  used = used & !adj$coll

  return(list(inv = inv, used = used))
}

# ***********************************************************************
# ---- Inversions on one chromosome ----

#' Inversions on one Chromosome
#'
#' Segments of the pangenome between common breakpoints -> junctions of every accession ->
#' inversions of accessions -> inversions shared by accessions. Inversions of accessions
#' are one inversion, if their cores overlap and their ends differ by at most
#' \code{frac.ragged} of the core (ragged ends); an accession is in one inversion once.
#' An accession has the inversion (-1) or has the core in the orientation of the segments
#' around (1); 0 - no data. Only inversions, in which accessions differ, are reported.
#' Junctions, which are not explained by inversions, are complex rearrangements.
#'
#' @param blocks.list Named list of interval tables after \code{invBlocks}, one per accession.
#' @param len.pan Length of the pangenome.
#' @param len.min Minimal length of a block.
#' @param tol Tolerance of ragged ends of breakpoints, bp.
#' @param frac.ragged Maximal length of ragged ends relative to the inverted core.
#'
#' @return A list with \code{inv} and \code{cplx}. Inversions: data.frame(beg.out, beg.in,
#' end.in, end.out, <accessions>): the inner range is inverted in every accession with the
#' inversion, the outer range is the maximal extent. Complex rearrangements: one row - one
#' junction; beg.out..beg.in and end.in..end.out are the two breakpoints; -1 - the accession
#' has the junction, 1 - the pangenome order at a breakpoint, 0 - no data.
#'
#' @author Anna A. Igolkina
#' @export
invCall <- function(blocks.list, len.pan, len.min, tol, frac.ragged = 0.1){

  accessions = names(blocks.list)
  n.acc = length(accessions)
  inv.empty = data.frame(beg.out = numeric(0), beg.in = numeric(0),
                         end.in = numeric(0), end.out = numeric(0))
  for(acc in accessions) inv.empty[[acc]] = numeric(0)
  res = list(inv = inv.empty, cplx = inv.empty)

  # ---- Common breakpoints and segments ----
  brk = do.call(rbind, lapply(blocks.list, invBreaks))
  if(is.null(brk) || nrow(brk) == 0) return(res)
  cl = invClusters(brk, tol)

  seg.beg = c(1, cl$b.hi)
  seg.end = c(cl$a.lo, len.pan)
  n.seg = length(seg.beg)
  len.seg = seg.end - seg.beg + 1

  # ---- Junctions and inversions of accessions ----
  seg.dir = matrix(0, n.seg, n.acc, dimnames = list(NULL, accessions))
  seg.pos = seg.dir
  adj.acc = list()
  inv.acc = list()
  cplx.acc = list()
  for(acc in accessions){
    x = invSegments(blocks.list[[acc]], seg.beg, seg.end, len.min)
    seg.dir[, acc] = x$dir
    seg.pos[, acc] = x$pos
    adj = invAdjacencies(x$dir, x$pos)
    if(is.null(adj)) next
    adj.acc[[acc]] = adj
    x = invJunctions(x$dir, x$pos, adj, seg.beg, seg.end, frac.ragged)
    if(nrow(x$inv) > 0) inv.acc[[acc]] = cbind(acc = acc, x$inv)
    idx.cplx = !adj$coll & !x$used
    if(any(idx.cplx)) cplx.acc[[acc]] = cbind(acc = acc, adj[idx.cplx, c('e1', 'e2')])
  }

  # Pangenome order of an accession at breakpoints: a collinear adjacency over a cluster
  isPanAt <- function(acc, k1, k2){
    adj = adj.acc[[acc]]
    if(is.null(adj)) return(FALSE)
    adj = adj[adj$coll,,drop=F]
    u = adj$e1 / 2
    v = (adj$e2 + 1) / 2
    return(any((u <= k2) & (v > k1)))
  }

  # Positions at breakpoints: cluster k is between segments k and k+1; 0 and n.seg - the ends
  # of the chromosome. Left breakpoints: the first position after it, the most outer and
  # the most inner; right breakpoints: the last position before it, inner and outer.
  firstOut <- function(k) ifelse(k == 0, 1, cl$a.lo[pmax(k, 1)] + 1)
  firstIn  <- function(k) ifelse(k == 0, 1, cl$b.hi[pmax(k, 1)])
  lastIn   <- function(k) ifelse(k == n.seg, len.pan, cl$a.lo[pmin(k, n.seg - 1)])
  lastOut  <- function(k) ifelse(k == n.seg, len.pan, cl$b.hi[pmin(k, n.seg - 1)] - 1)

  # ---- Shared inversions ----
  if(length(inv.acc) > 0){
    x = do.call(rbind, inv.acc)
    x$ob = seg.beg[x$o1]
    x$cb = seg.beg[x$c1]
    x$ce = seg.end[x$c2]
    x$oe = seg.end[x$o2]
    x$len = x$ce - x$cb + 1
    x = x[order(-x$len),,drop=F]

    # Greedy: the largest inversions first
    g = data.frame(ob = numeric(0), cb = numeric(0), ce = numeric(0), oe = numeric(0),
                   o1 = numeric(0), c1 = numeric(0), c2 = numeric(0), o2 = numeric(0))
    g.acc = list()
    for(i in seq_len(nrow(x))){
      # Distances between the ragged ends
      d.max = frac.ragged * pmin(x$len[i], g$ce - g$cb + 1)
      d.beg = pmax(0, x$ob[i] - g$cb, g$ob - x$cb[i])
      d.end = pmax(0, x$ce[i] - g$oe, g$ce - x$oe[i])
      k = which((d.beg <= d.max) & (d.end <= d.max) &
                (pmax(x$cb[i], g$cb) < pmin(x$ce[i], g$ce)) &
                !vapply(g.acc, function(a) x$acc[i] %in% a, logical(1)))
      if(length(k) == 0){
        g = rbind(g, x[i, colnames(g)])
        g.acc[[nrow(g)]] = x$acc[i]
        next
      }
      k = k[1]
      g.acc[[k]] = c(g.acc[[k]], x$acc[i])
      g$ob[k] = min(g$ob[k], x$ob[i]); g$o1[k] = min(g$o1[k], x$o1[i])
      g$cb[k] = max(g$cb[k], x$cb[i]); g$c1[k] = max(g$c1[k], x$c1[i])
      g$ce[k] = min(g$ce[k], x$ce[i]); g$c2[k] = min(g$c2[k], x$c2[i])
      g$oe[k] = max(g$oe[k], x$oe[i]); g$o2[k] = max(g$o2[k], x$o2[i])
    }

    # Values: carriers; others - the core collinear with its neighbours and not inverted
    # relative to the segments around the ragged ends
    V = matrix(0, nrow(g), n.acc, dimnames = list(NULL, accessions))
    for(k in seq_len(nrow(g))){
      for(acc in accessions){
        if(acc %in% g.acc[[k]]){
          V[k, acc] = -1
          next
        }
        d = seg.dir[, acc]
        p = seg.pos[, acc]
        len.anchor = frac.ragged / 10 * (g$ce[k] - g$cb[k] + 1)
        if((invUnit(d, p, len.seg, g$c1[k], g$c1[k], g$c2[k], g$c2[k], len.anchor) == 1) &
           (invUnit(d, p, len.seg, g$o1[k], g$c1[k], g$c2[k], g$o2[k], len.anchor) != -1)) V[k, acc] = 1
      }
    }

    rows = data.frame(beg.out = firstOut(g$o1 - 1), beg.in = firstIn(g$c1 - 1),
                      end.in = lastIn(g$c2), end.out = lastOut(g$o2))
    rows = cbind(rows, V)
    idx.keep = (rowSums(V == -1) > 0) & (rowSums(V == 1) > 0)
    res$inv = rows[idx.keep,,drop=F]
  }

  # ---- Complex rearrangements: junctions not explained by inversions ----
  if(length(cplx.acc) > 0){
    x = do.call(rbind, cplx.acc)
    # Breakpoint of an end: clusters between the segment and the neighbouring present one
    getRange <- function(acc, e){
      idx.pres = c(0, which(seg.dir[, acc] != 0), n.seg + 1)
      s = ceiling(e / 2)
      if(e %% 2 == 0) return(c(s, idx.pres[match(s, idx.pres) + 1] - 1))
      return(c(idx.pres[match(s, idx.pres) - 1], s - 1))
    }
    r1 = t(mapply(getRange, x$acc, x$e1))
    r2 = t(mapply(getRange, x$acc, x$e2))
    x = data.frame(acc = x$acc, type = (x$e1 %% 2) * 2 + (x$e2 %% 2),
                   a1 = r1[,1], a2 = r1[,2], b1 = r2[,1], b2 = r2[,2])
    x = x[order(x$a1, x$b1),,drop=F]

    g = data.frame(type = numeric(0), a1 = numeric(0), a2 = numeric(0), b1 = numeric(0), b2 = numeric(0))
    g.acc = list()
    for(i in seq_len(nrow(x))){
      k = which((g$type == x$type[i]) & (g$a1 <= x$a2[i]) & (g$a2 >= x$a1[i]) &
                (g$b1 <= x$b2[i]) & (g$b2 >= x$b1[i]))
      if(length(k) == 0){
        g = rbind(g, x[i, colnames(g)])
        g.acc[[nrow(g)]] = x$acc[i]
        next
      }
      k = k[1]
      g.acc[[k]] = union(g.acc[[k]], x$acc[i])
      g$a1[k] = max(g$a1[k], x$a1[i]); g$a2[k] = min(g$a2[k], x$a2[i])
      g$b1[k] = max(g$b1[k], x$b1[i]); g$b2[k] = min(g$b2[k], x$b2[i])
    }

    V = matrix(0, nrow(g), n.acc, dimnames = list(NULL, accessions))
    for(k in seq_len(nrow(g))){
      for(acc in accessions){
        if(acc %in% g.acc[[k]]) {
          V[k, acc] = -1
        } else if(isPanAt(acc, g$a1[k], g$a2[k]) | isPanAt(acc, g$b1[k], g$b2[k])) {
          V[k, acc] = 1
        }
      }
    }

    rows = data.frame(beg.out = firstOut(g$a1), beg.in = firstIn(g$a2),
                      end.in = lastIn(g$b1), end.out = lastOut(g$b2))
    rows = cbind(rows, V)
    idx.keep = (rowSums(V == -1) > 0) & (rowSums(V == 1) > 0)
    res$cplx = rows[idx.keep,,drop=F]
  }

  for(s in c('inv', 'cplx')){
    res[[s]] = res[[s]][order(res[[s]]$beg.out, -res[[s]]$end.out),,drop=F]
    rownames(res[[s]]) = NULL
  }
  return(res)
}
