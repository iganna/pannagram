library(testthat)

if(!exists("findRuns"))      source(system.file("utils/utils.R", package = "pannagram"))
if(!exists("ivlFromPieces")) source(system.file("utils/interval_func.R", package = "pannagram"))
if(!exists("findBreaks"))          source(system.file("pangen/comb_func.R", package = "pannagram"))
if(!exists("getCorresp2BaseSign")) source(system.file("pangen/synteny_func.R", package = "pannagram"))

# Every interval operation is checked against the legacy vector code it replaces.

randomVec <- function(len.pan, p.dup = 0){
  v = rep(0, len.pan)
  pos = 1
  a = sample(1:40, 1)
  while(pos <= len.pan - 3){
    len = sample(1:12, 1)
    if(pos + len - 1 > len.pan) break
    if(runif(1) < 0.35){
      v[pos:(pos+len-1)] = -((a+len-1):a)
    } else {
      v[pos:(pos+len-1)] = a:(a+len-1)
    }
    a = a + len + sample(0:2, 1)
    if(runif(1) < 0.1) a = a + sample(-30:30, 1)   # jumps back and forth
    if(a < 1) a = sample(1:40, 1)
    pos = pos + len + sample(0:2, 1)
  }
  if(p.dup > 0){   # copies of existing values
    idx.nz = which(v != 0)
    n.dup = rbinom(1, length(idx.nz), p.dup)
    if(n.dup > 0){
      idx.from = sample(idx.nz, n.dup)
      idx.to = sample(which(v == 0), min(n.dup, sum(v == 0)))
      v[idx.to] = v[idx.from[seq_along(idx.to)]] * sample(c(-1, 1), length(idx.to), replace = T)
    }
  }
  v
}

randomRanges <- function(len.pan, n){
  pos.b = sample(1:len.pan, n, replace = T)
  pos.e = pmin(len.pan, pos.b + sample(0:15, n, replace = T))
  data.frame(beg = pos.b, end = pos.e)
}

rangesToMask <- function(r, len.pan){
  idx = rep(FALSE, len.pan)
  for(irow in seq_len(nrow(r))) idx[r$beg[irow]:r$end[irow]] = TRUE
  idx
}

expectSameIvl <- function(ivl, v){
  expect_equal(ivl, ivlFromVec(v))
}

set.seed(239)
n.rep = 300

test_that("ivlFromPieces / ivlFromPairs give ivlFromVec", {
  for(i.rep in 1:n.rep){
    v = randomVec(sample(20:200, 1))
    idx = which(v != 0)
    expectSameIvl(ivlFromPairs(idx, v[idx]), v)
    expectSameIvl(ivlFromPiecesDf(ivlToPieces(ivlFromVec(v, blocks = FALSE))), v)
  }
})

test_that("ivlCut, ivlKeep, ivlCompress", {
  for(i.rep in 1:n.rep){
    len.pan = sample(20:200, 1)
    v = randomVec(len.pan)
    ivl = ivlFromVec(v)
    r = randomRanges(len.pan, sample(0:6, 1))
    idx = rangesToMask(r, len.pan)

    v.cut = v; v.cut[idx] = 0
    expectSameIvl(ivlCut(ivl, r), v.cut)

    v.keep = v; v.keep[!idx] = 0
    expectSameIvl(ivlKeep(ivl, r), v.keep)

    expectSameIvl(ivlCompress(ivl, r), v[idx])
    expect_equal(rangesLen(rangesMerge(r$beg, r$end)), sum(idx))

    pos = sample(1:len.pan, 10, replace = T)
    pos.new = rangesCompressPos(pos, r)
    expect_equal(pos.new[idx[pos]], cumsum(idx)[pos[idx[pos]]])
    expect_true(all(pos.new[!idx[pos]] == 0))

    expect_equal(rangesToMask(ivlCoverage(ivl), len.pan), v != 0)
  }
})

test_that("ivlShift (comb_10 / comb_13 mapping)", {
  for(i.rep in 1:n.rep){
    len.pan = sample(20:200, 1)
    v = randomVec(len.pan)
    n.br = sample(0:5, 1)
    pos = sample(2:len.pan, n.br, replace = T)
    len.add = sample(0:7, n.br, replace = T)

    idx.extra = rep(0, len.pan)
    idx.extra[pos] = len.add
    idx.map = (1:len.pan) + cumsum(idx.extra)
    v.new = rep(0, max(idx.map))
    v.new[idx.map] = v

    shift = getShift(pos, len.add)
    expectSameIvl(ivlShift(ivlFromVec(v), shift), v.new)
    expect_equal(shiftPos(1:len.pan, shift), idx.map)
  }
})

test_that("ivlSet", {
  for(i.rep in 1:n.rep){
    len.pan = sample(20:200, 1)
    v = randomVec(len.pan)
    pos = c(); val = c()
    v.new = v
    for(k in seq_len(sample(1:4, 1))){
      p = sample(1:len.pan, 1):min(len.pan, sample(1:len.pan, 1) + 5)
      x = sample(-300:300, length(p)) * (runif(length(p)) > 0.2)
      v.new[p] = x
      pos = c(pos, p); val = c(val, x)
    }
    expectSameIvl(ivlSet(ivlFromVec(v), pos, val), v.new)
  }
})

test_that("ivlRemoveDup / ivlHasDup", {
  for(i.rep in 1:n.rep){
    v = randomVec(sample(20:200, 1), p.dup = 0.05)
    ivl = ivlFromVec(v)

    # signed (comb_02)
    nz = v[v != 0]
    v.s = v
    if(anyDuplicated(nz) > 0){
      v.s[v.s %in% unique(nz[duplicated(nz)])] = 0
    }
    expect_equal(ivlHasDup(ivl, signed = TRUE), anyDuplicated(nz) > 0)
    expectSameIvl(ivlRemoveDup(ivl, signed = TRUE), v.s)

    # unsigned (comb_10)
    v.u = v
    if(anyDuplicated(abs(v.u[v.u != 0])) > 0){
      dup.values = abs(v.u[duplicated(abs(v.u))])
      v.u[abs(v.u) %in% dup.values] = 0
    }
    expectSameIvl(ivlRemoveDup(ivl, signed = FALSE), v.u)
  }
})

test_that("ivlPrevAt / ivlNextAt (fillPrev / fillNext)", {
  for(i.rep in 1:n.rep){
    len.pan = sample(20:200, 1)
    v = randomVec(len.pan)
    ivl = ivlFromVec(v)
    pos = sample(1:len.pan, 20, replace = T)
    expect_equal(ivlPrevAt(ivl, pos), fillPrev(v)[pos])
    expect_equal(ivlNextAt(ivl, pos), fillNext(v)[pos])
  }
})

test_that("ivlBlockAtLast and ivlBreaks (findBreaks)", {
  for(i.rep in 1:n.rep){
    v = randomVec(sample(20:200, 1))
    v[(v != 0) & duplicated(abs(v))] = 0   # values are unique in an alignment
    if(sum(v != 0) < 2) next
    ivl = ivlFromVec(v)

    # Legacy blocks vector
    w = v[v != 0]
    v.r = rank(abs(w)); v.r[w < 0] = v.r[w < 0] * (-1)
    v.b = findRuns(v.r)
    blocks.acc = rep(0, max(abs(w)))
    for(irow in 1:nrow(v.b)) blocks.acc[abs(w[v.b$beg[irow]]):abs(w[v.b$end[irow]])] = irow

    pos = 1:max(abs(w))
    expect_equal(ivlBlockAtLast(ivl, pos), blocks.acc[pos])

    df.ref = findBreaks(v, 'a')
    df = ivlBreaks(ivl)
    expect_equal(nrow(df), nrow(df.ref))
    if(nrow(df) > 0){
      expect_equal(df$val.beg, df.ref$val.beg)
      expect_equal(df$val.end, df.ref$val.end)
      expect_equal(df$idx.beg, df.ref$idx.beg)
      expect_equal(df$idx.end, df.ref$idx.end)
      expect_equal(rownames(df), rownames(df.ref))
    }
  }
})

test_that("ivlRank", {
  for(i.rep in 1:n.rep){
    v = randomVec(sample(20:200, 1), p.dup = 0.05)
    if(all(v == 0)) next
    w = v[v != 0]
    expect_equal(ivlRank(ivlFromVec(v), w), rank(abs(w)))
  }
})

test_that("ivlPull + piecesEqual (comb_02 correspondence)", {
  for(i.rep in 1:n.rep){
    len.pan = sample(30:200, 1)
    v1 = randomVec(len.pan)                       # table on the q-axis
    ivl1 = ivlFromVec(v1)
    # one segment of the a-axis mapped forward or backward
    len = sample(1:20, 1)
    a.beg = sample(1:50, 1)
    dir = sample(c(-1, 1), 1)
    q.beg = if(dir > 0) sample(1:(len.pan - len + 1), 1) else sample(len:len.pan, 1)
    a = a.beg + 0:(len-1)
    q = q.beg + dir * (0:(len-1))
    val = dir * v1[q]

    pieces = ivlPull(ivl1, a.beg, len, q.beg, dir)
    ivl.p = ivlFromPiecesDf(pieces)
    v.p = ivlToVec(ivl.p, max(a))
    expect_equal(v.p[a], val)

    # equality with another table on the a-axis
    v0 = randomVec(max(a) + 5)
    idx.same = runif(len) < 0.5
    v0[a[idx.same]] = val[idx.same]
    p0 = ivlToPieces(ivlFromVec(v0))
    v.eq = ivlToVec(ivlFromPiecesDf(piecesEqual(p0, pieces)), length(v0))
    v.ref = rep(0, length(v0))
    idx = (v0[a] == val) & (val != 0)
    v.ref[a[idx]] = v0[a[idx]]
    expect_equal(v.eq, v.ref)
  }
})

test_that("cntAddRanges (trust counter)", {
  for(i.rep in 1:100){
    len.pan = sample(20:200, 1)
    cnt.v = rep(0, len.pan)
    cnt = data.frame(beg = numeric(0), end = numeric(0), cnt = numeric(0))
    for(k in 1:sample(1:4, 1)){
      r = rangesMerge(randomRanges(len.pan, 5)$beg, randomRanges(len.pan, 5)$end)
      r = randomRanges(len.pan, 5); r = rangesMerge(r$beg, r$end)
      idx = rangesToMask(r, len.pan)
      cnt.v[idx] = cnt.v[idx] + 1
      cnt = cntAddRanges(cnt, r)
    }
    expect_equal(rangesToMask(cnt[cnt$cnt != 0,], len.pan), cnt.v != 0)
    cnt.check = rep(0, len.pan)
    for(irow in seq_len(nrow(cnt))) cnt.check[cnt$beg[irow]:cnt$end[irow]] = cnt$cnt[irow]
    expect_equal(cnt.check, cnt.v)
  }
})

test_that("piecesPaint", {
  for(i.rep in 1:n.rep){
    len.pan = sample(30:200, 1)
    v = rep(0, len.pan)
    pieces = c()
    for(k in 1:sample(1:8, 1)){
      len = sample(1:20, 1)
      pos.b = sample(1:(len.pan - len + 1), 1)
      v.beg = sample(c(-300:-30, 1:300), 1)
      v[pos.b:(pos.b+len-1)] = v.beg + 0:(len-1)
      pieces = rbind(pieces, data.frame(pan.beg = pos.b, len = len, v.beg = v.beg, ord = k))
    }
    expectSameIvl(ivlFromPiecesDf(piecesPaint(pieces)), v)
  }
})

test_that("getCorresp2BaseIvl", {
  for(i.rep in 1:100){
    base.len = 300
    x = c()
    for(k in 1:sample(1:5, 1)){
      len = sample(5:40, 1)
      s.q = paste(sample(c('A','C','-'), len, replace = T, prob = c(.45,.45,.1)), collapse = '')
      s.b = paste(sample(c('A','C','-'), len, replace = T, prob = c(.45,.45,.1)), collapse = '')
      n.q = sum(strsplit(s.q, '')[[1]] != '-'); n.b = sum(strsplit(s.b, '')[[1]] != '-')
      if(n.q == 0 | n.b == 0) next
      q.beg = sample(1:100, 1); b.beg = sample(1:(base.len - n.b), 1)
      s.dir = sample(0:1, 1)
      if(s.dir == 0){
        b.pos = c(b.beg, b.beg + n.b - 1)
      } else {
        b.pos = c(b.beg + n.b - 1, b.beg)   # reverse hits: V4 > V5
      }
      x = rbind(x, data.frame(V2 = q.beg, V3 = q.beg + n.q - 1, V4 = b.pos[1], V5 = b.pos[2],
                              V8 = s.q, V9 = s.b, dir = s.dir))
    }
    if(is.null(x)) next
    expectSameIvl(getCorresp2BaseIvl(x), getCorresp2BaseSign(x, base.len))
  }
})

test_that("rangesCut", {
  for(i.rep in 1:n.rep){
    len.pan = sample(20:200, 1)
    r = randomRanges(len.pan, sample(0:6, 1))
    r.cut = randomRanges(len.pan, sample(0:6, 1))
    idx = rangesToMask(r, len.pan) & !rangesToMask(r.cut, len.pan)
    expect_equal(rangesToMask(rangesCut(r, r.cut), len.pan), idx)
  }
})

test_that("sv gaps: signed ranks of flanks (sv_01)", {
  for(i.rep in 1:n.rep){
    len.pan = sample(20:200, 1)
    v = randomVec(len.pan)
    v[(v != 0) & duplicated(abs(v))] = 0
    if(all(v == 0) | all(v != 0)) next
    ivl = ivlFromVec(v)
    
    v.r = rank(abs(v)) * sign(v)
    idx.nz = which(v != 0)
    n.zero = len.pan - sum(ivl$len)
    r.ivl = (n.zero + ivlRank(ivl, v[idx.nz])) * sign(v[idx.nz])
    expect_equal(r.ivl, v.r[idx.nz])
  }
})

test_that("ivlNormalize", {
  for(i.rep in 1:n.rep){
    v = randomVec(sample(20:200, 1))
    ivl = ivlFromVec(v, blocks = FALSE)
    if(nrow(ivl) == 0) next
    # split every interval into single positions, shuffle, glue back
    pieces = data.frame(pan.beg = sequence(ivl$len, from = ivl$pan.beg),
                        len = 1,
                        v.beg = sequence(ivl$len, from = ivlVBeg(ivl)))
    pieces = pieces[sample(nrow(pieces)),]
    ivl.split = ivlFromPieces(pieces$pan.beg, pieces$len, pieces$v.beg, blocks = FALSE)
    expectSameIvl(ivlNormalize(rbind(ivl.split[0,], ivl.split)), v)
  }
})
