# Inversions from the alignment: synteny blocks of every accession -> common breakpoints ->
# segments of the pangenome -> signed permutations of segments in loci -> nested inversions
#
# Orientation is always relative to the pangenome coordinate, no accession is a reference.
# The pangenome coordinate itself is not a haplotype: an inversion which all accessions
# share relative to it is not an event and is not reported (parsimony).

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
# ---- Nested inversions in a signed permutation ----

#' Prefixes of a Signed Permutation which Cover the Smallest Labels
#'
#' @param s Signed labels in the order of the accession; |s| are distinct.
#'
#' @return Positions i: the first i elements are the labels min..min+i-1.
#'
#' @author Anna A. Igolkina
#' @export
invPrefixCuts <- function(s){
  n = length(s)
  return(which(cummax(abs(s)) - min(abs(s)) + 1 == seq_len(n)))
}


#' Nested Inversions in a Signed Permutation
#'
#' The minimal set of nested (laminar) inversions which turns the identity into \code{s}.
#' A block without prefix cuts is reversed as a whole, then the parts are processed.
#' A block is complex (not explained by nested inversions), if it has no cuts after
#' the reversal either, or if all its parts after the reversal are rearranged again:
#' such a block is a transposition rather than three inversions.
#'
#' @param s Signed labels in the order of the accession; |s| is a permutation of a range.
#'
#' @return A list with \code{ev} and \code{cplx}: data.frame(lo, hi) of labels of
#' inversions and of complex blocks.
#'
#' @author Anna A. Igolkina
#' @export
invDecompose <- function(s){
  ev = data.frame(lo = numeric(0), hi = numeric(0))
  cplx = ev
  n = length(s)
  if(n == 0) return(list(ev = ev, cplx = cplx))

  lo = min(abs(s))
  hi = max(abs(s))
  if(n == 1){
    if(s < 0) ev = data.frame(lo = lo, hi = hi)
    return(list(ev = ev, cplx = cplx))
  }

  # Parts of the block
  getParts <- function(s.part){
    cuts = invPrefixCuts(s.part)
    return(split(s.part, rep(seq_along(cuts), diff(c(0, cuts)))))
  }
  isIdentity <- function(s.part){
    return(all(s.part > 0) & all(diff(s.part) == 1))
  }

  parts = getParts(s)
  if(length(parts) == 1){
    s.rev = -rev(s)
    parts = getParts(s.rev)
    n.rearr = sum(!sapply(parts, isIdentity))
    if((length(parts) == 1) | (n.rearr == length(parts))){
      cplx = data.frame(lo = lo, hi = hi)
      return(list(ev = ev, cplx = cplx))
    }
    ev = data.frame(lo = lo, hi = hi)
  }

  for(s.part in parts){
    x = invDecompose(s.part)
    ev = rbind(ev, x$ev)
    cplx = rbind(cplx, x$cplx)
  }
  return(list(ev = ev, cplx = cplx))
}


#' Orientation of Label Ranges in an Accession
#'
#' The orientation of a range as a unit, relative to the pangenome coordinate: the sign
#' of a one-label range, or whether the smallest and the largest present labels go in
#' the reverse order. 0 - not enough data.
#'
#' @param dir Orientation of labels 1..n in the accession (0 - absent).
#' @param rnk Rank of labels in the accession coordinates (NA - absent).
#' @param lo First labels of ranges.
#' @param hi Last labels of ranges.
#'
#' @return Vector of 1, -1 and 0.
#'
#' @author Anna A. Igolkina
#' @export
invOrient <- function(dir, rnk, lo, hi){
  res = rep(0, length(lo))
  for(i in seq_along(lo)){
    if(lo[i] == hi[i]){
      res[i] = dir[lo[i]]
      next
    }
    l.pres = which(dir[lo[i]:hi[i]] != 0) + lo[i] - 1
    if(length(l.pres) < 2) next
    res[i] = sign(rnk[max(l.pres)] - rnk[min(l.pres)])
  }
  return(res)
}

# ***********************************************************************
# ---- Inversions on one chromosome ----

#' Inversions on one Chromosome
#'
#' The inversion of a whole chromosome is a convention of the assembly: an accession,
#' which needs it relative to the pangenome coordinate, is flipped.
#'
#' @param blocks.list Named list of interval tables after \code{invBlocks}, one per accession.
#' @param len.pan Length of the pangenome.
#' @param len.min Minimal length of a block.
#' @param tol Tolerance of ragged ends of breakpoints, bp.
#'
#' @return A list with \code{inv} and \code{cplx}: data.frame(beg.out, beg.in, end.in,
#' end.out, <accessions>). For inversions values are the orientation relative to the
#' pangenome coordinate (1, -1, 0 - no data); for complex blocks 1 - collinear,
#' -1 - complex rearrangement, 0 - no data.
#' The inner range is inverted in every accession with the inversion, the outer
#' range is the maximal extent.
#'
#' @author Anna A. Igolkina
#' @export
invCall <- function(blocks.list, len.pan, len.min, tol){

  accessions = names(blocks.list)
  n.acc = length(accessions)
  inv.empty = data.frame(beg.out = numeric(0), beg.in = numeric(0),
                         end.in = numeric(0), end.out = numeric(0))
  for(acc in accessions) inv.empty[[acc]] = numeric(0)
  res.empty = list(inv = inv.empty, cplx = inv.empty)

  # ---- Common breakpoints ----
  brk = do.call(rbind, lapply(blocks.list, invBreaks))
  if(is.null(brk) || nrow(brk) == 0) return(res.empty)
  cl = invClusters(brk, tol)

  core.beg = c(1, cl$b.hi)
  core.end = c(cl$a.lo, len.pan)
  n.seg = length(core.beg)

  # ---- Accessions in segments ----
  seg.dir = matrix(0, n.seg, n.acc, dimnames = list(NULL, accessions))
  seg.rnk = matrix(NA, n.seg, n.acc, dimnames = list(NULL, accessions))
  for(acc in accessions){
    x = invSegments(blocks.list[[acc]], core.beg, core.end, len.min)
    idx.pres = which(x$dir != 0)
    if(length(idx.pres) == 0) next
    x.rnk = rank(x$pos[idx.pres])

    # Parsimony: the inversion of the whole chromosome is free (a convention of the
    # assembly). If the accession needs it, the accession is flipped.
    s = idx.pres[order(x.rnk)] * x$dir[idx.pres[order(x.rnk)]]
    s = match(abs(s), sort(abs(s))) * sign(s)
    n.pres = length(s)
    if((n.pres > 1) && (invPrefixCuts(s)[1] == n.pres) && (invPrefixCuts(-rev(s))[1] < n.pres)){
      x$dir = -x$dir
      x.rnk = n.pres + 1 - x.rnk
    }
    seg.dir[, acc] = x$dir
    seg.rnk[idx.pres, acc] = x.rnk
  }

  # ---- Loci: cuts, valid for all accessions ----
  idx.cut = rep(TRUE, n.seg)
  for(acc in accessions){
    idx.pres = seg.dir[, acc] != 0
    r.max = cummax(ifelse(idx.pres, seg.rnk[, acc], 0))
    idx.cut = idx.cut & (r.max == cumsum(idx.pres))
  }
  idx.cut[n.seg] = TRUE
  locus.end = which(idx.cut)
  locus.beg = c(1, locus.end[-length(locus.end)] + 1)

  # ---- Events in loci ----
  res.inv = list()
  res.cplx = list()
  for(i.loc in seq_along(locus.beg)){
    k = locus.beg[i.loc]:locus.end[i.loc]
    n = length(k)
    l.dir = seg.dir[k,,drop=F]
    l.rnk = seg.rnk[k,,drop=F]
    if(all(l.dir >= 0) & (n == 1)) next

    # Signed permutations of accessions
    s.acc = list()
    for(acc in accessions){
      idx.pres = which(l.dir[, acc] != 0)
      idx.ord = idx.pres[order(l.rnk[idx.pres, acc])]
      s.acc[[acc]] = idx.ord * l.dir[idx.ord, acc]
    }
    if(all(sapply(s.acc, function(s) all(s > 0) & all(diff(s) > 0)))) next

    # Haplotypes: the present segments of an accession are renumbered, the labels of
    # events are taken back
    hap.acc = sapply(s.acc, paste, collapse = ' ')
    ev.hap = list()
    cplx.hap = list()
    for(hap in unique(hap.acc)){
      s = as.numeric(strsplit(hap, ' ')[[1]])
      if(length(s) == 0) next
      l.pres = sort(abs(s))
      x = invDecompose(match(abs(s), l.pres) * sign(s))
      ev.hap[[hap]] = paste(l.pres[x$ev$lo], l.pres[x$ev$hi])
      cplx.hap[[hap]] = paste(l.pres[x$cplx$lo], l.pres[x$cplx$hi])
    }

    # Orientation of events; an accession has no data on events, which cross its complex
    # block or lie inside it: e.g. a transposition is not a pair of inversions
    getOrient <- function(acc, lab){
      res = invOrient(l.dir[, acc], l.rnk[, acc], lab[,1], lab[,2])
      x = cplx.hap[[hap.acc[acc]]]
      if(length(x) == 0) return(res)
      c.lab = matrix(as.numeric(unlist(strsplit(x, ' '))), ncol = 2, byrow = T)
      for(i in seq_len(nrow(c.lab))){
        idx.cross = (lab[,1] <= c.lab[i,2]) & (lab[,2] >= c.lab[i,1])
        idx.encl = (lab[,1] <= c.lab[i,1]) & (lab[,2] >= c.lab[i,2]) &
                   ((lab[,1] != c.lab[i,1]) | (lab[,2] != c.lab[i,2]))
        res[idx.cross & !idx.encl] = 0
      }
      return(res)
    }

    # Parsimony: an event is reported if accessions differ by it.
    # An accession has the event, if the orientation of the event and of the smallest
    # enclosing one differ; it works with absent segments as well.
    ev.all = unique(unlist(ev.hap))
    ev.keep = c()
    if(length(ev.all) > 0){
      ev.lab = matrix(as.numeric(unlist(strsplit(ev.all, ' '))), ncol = 2, byrow = T)
      ev.parent = rep(0, length(ev.all))
      for(i in seq_along(ev.all)){
        idx = which((ev.lab[,1] <= ev.lab[i,1]) & (ev.lab[,2] >= ev.lab[i,2]) &
                    ((ev.lab[,1] != ev.lab[i,1]) | (ev.lab[,2] != ev.lab[i,2])))
        if(length(idx) > 0) ev.parent[i] = idx[which.min(ev.lab[idx,2] - ev.lab[idx,1])]
      }
      ev.orient = sapply(accessions, function(acc) getOrient(acc, ev.lab))
      ev.orient = matrix(ev.orient, nrow = length(ev.all))
      ev.orient.parent = rbind(ev.orient, 1)[ifelse(ev.parent == 0, length(ev.all) + 1, ev.parent),,drop=F]
      has.ev = ev.orient * ev.orient.parent
      idx.keep = (rowSums(has.ev == -1) > 0) & (rowSums(has.ev == 1) > 0)
      ev.keep = ev.all[idx.keep]
    }

    getRows <- function(ev.set){
      if(length(ev.set) == 0) return(NULL)
      ev.lab = matrix(as.numeric(unlist(strsplit(ev.set, ' '))), ncol = 2, byrow = T)
      k.lo = k[ev.lab[,1]]
      k.hi = k[ev.lab[,2]]
      rows = data.frame(beg.out = ifelse(k.lo > 1, cl$a.lo[pmax(k.lo - 1, 1)] + 1, 1),
                        beg.in  = ifelse(k.lo > 1, cl$b.hi[pmax(k.lo - 1, 1)], 1),
                        end.in  = ifelse(k.hi < n.seg, cl$a.lo[pmin(k.hi, nrow(cl))], len.pan),
                        end.out = ifelse(k.hi < n.seg, cl$b.hi[pmin(k.hi, nrow(cl))] - 1, len.pan))
      return(list(rows = rows, lab = ev.lab))
    }

    x = getRows(ev.keep)
    if(!is.null(x)){
      for(acc in accessions){
        x$rows[[acc]] = getOrient(acc, x$lab)
      }
      res.inv[[length(res.inv) + 1]] = x$rows
    }

    cplx.all = unique(unlist(cplx.hap))
    x = getRows(cplx.all)
    if(!is.null(x)){
      for(acc in accessions){
        n.pres = sapply(seq_along(cplx.all), function(i) sum(l.dir[x$lab[i,1]:x$lab[i,2], acc] != 0))
        x$rows[[acc]] = ifelse(cplx.all %in% cplx.hap[[hap.acc[acc]]], -1, ifelse(n.pres > 0, 1, 0))
      }
      res.cplx[[length(res.cplx) + 1]] = x$rows
    }
  }

  res = res.empty
  if(length(res.inv) > 0) res$inv = do.call(rbind, res.inv)
  if(length(res.cplx) > 0) res$cplx = do.call(rbind, res.cplx)
  for(s in c('inv', 'cplx')){
    res[[s]] = res[[s]][order(res[[s]]$beg.out, -res[[s]]$end.out),,drop=F]
    rownames(res[[s]]) = NULL
  }
  return(res)
}
