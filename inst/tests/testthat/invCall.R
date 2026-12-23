library(testthat)

if(!exists("findRuns"))     source(system.file("utils/utils.R", package = "pannagram"))
if(!exists("ivlFromVec"))   source(system.file("utils/interval_func.R", package = "pannagram"))
if(!exists("invCall")) source(system.file("analys/inv_func.R", package = "pannagram"))

# Interval table of an accession from pieces of the pangenome in the accession order
ivlFromOrder <- function(p, q, d){
  len = q - p + 1
  a = cumsum(c(1, len[-length(len)]))
  ivl = data.frame(pan.beg = as.integer(p),
                   acc.beg = as.integer(ifelse(d > 0, a, a + len - 1)),
                   len = as.integer(len), delta = as.integer(d), block = 0L)
  ivl = ivl[order(ivl$pan.beg),]
  ivl$block = ivlBlocks(ivl)
  ivl
}

# Genome with an inversion [b, e], and a nested one [b2, e2] (relative to the pangenome)
genomeInv <- function(len.pan, b = NULL, e = NULL, b2 = NULL, e2 = NULL){
  if(is.null(b) & is.null(b2)) return(ivlFromOrder(1, len.pan, 1))
  if(is.null(b)) return(ivlFromOrder(c(1, b2, e2 + 1), c(b2 - 1, e2, len.pan), c(1, -1, 1)))
  if(is.null(b2)) return(ivlFromOrder(c(1, b, e + 1), c(b - 1, e, len.pan), c(1, -1, 1)))
  # outer reversed, the nested piece reversed back
  ivlFromOrder(c(1, e2 + 1, b2, b, e + 1), c(b - 1, e, e2, b2 - 1, len.pan), c(1, -1, 1, -1, 1))
}

callInv <- function(bl, len.pan){
  bl = lapply(bl, invBlocks, len.min = 1000)
  invCall(bl, len.pan, len.min = 1000, tol = 1000)
}

test_that("invAdjacencies: the orientation of the whole chromosome does not matter", {
  # segments 1..3, the accession is read in the reverse orientation
  adj = invAdjacencies(dir = c(-1, -1, -1), pos = c(3, 2, 1))
  expect_true(all(adj$coll))
  # a terminal inversion of segment 1: junctions with the end of the chromosome
  adj = invAdjacencies(dir = c(-1, 1, 1), pos = c(1, 2, 3))
  expect_equal(sum(!adj$coll), 2)
})

test_that("invCall: nested inversions with ragged ends", {
  len.pan = 1e5
  res = callInv(list(a = genomeInv(len.pan),
                     b = genomeInv(len.pan, 20001, 60000),
                     c = genomeInv(len.pan, 20201, 59800, 30001, 40000),
                     d = genomeInv(len.pan, NULL, NULL, 30151, 40100)), len.pan)

  expect_equal(nrow(res$inv), 2)
  expect_equal(nrow(res$cplx), 0)
  # values: whether the accession has the inversion; a nested one - relative to its surroundings
  expect_equal(as.numeric(res$inv[1, c('a', 'b', 'c', 'd')]), c(1, -1, -1, 1))
  expect_equal(as.numeric(res$inv[2, c('a', 'b', 'c', 'd')]), c(1, 1, -1, -1))
  # ragged ends: inner and outer ranges
  expect_equal(as.numeric(res$inv[1, c('beg.out', 'beg.in', 'end.in', 'end.out')]),
               c(20001, 20201, 59800, 60000))
  expect_equal(as.numeric(res$inv[2, c('beg.out', 'beg.in', 'end.in', 'end.out')]),
               c(30001, 30151, 40000, 40100))
})

test_that("invCall: an inversion of all accessions relative to the pangenome is not an event", {
  len.pan = 1e5
  res = callInv(list(a = genomeInv(len.pan, 20001, 60000),
                     b = genomeInv(len.pan, 20001, 60000),
                     c = genomeInv(len.pan, 20001, 60000, 30001, 40000)), len.pan)

  expect_equal(nrow(res$inv), 1)
  expect_equal(as.numeric(res$inv[1, c('beg.out', 'end.out')]), c(30001, 40000))
  expect_equal(as.numeric(res$inv[1, c('a', 'b', 'c')]), c(1, 1, -1))
})

test_that("invCall: the inversion of a whole chromosome is free", {
  len.pan = 1e5
  # assembly in the reverse orientation with an inversion of 60% of the chromosome
  res = callInv(list(a = genomeInv(len.pan), b = genomeInv(len.pan),
                     c = genomeInv(len.pan, 1, len.pan, 20001, 80000)), len.pan)

  expect_equal(nrow(res$inv), 1)
  expect_equal(as.numeric(res$inv[1, c('beg.out', 'end.out')]), c(20001, 80000))
  expect_equal(as.numeric(res$inv[1, c('a', 'b', 'c')]), c(1, 1, -1))

  # the whole chromosome but a small terminal piece: the orientation of the assembly
  # and a moved piece, not an inversion
  res = callInv(list(a = genomeInv(len.pan), b = genomeInv(len.pan),
                     c = ivlFromOrder(c(98001, 1), c(len.pan, 98000), c(-1, 1))), len.pan)
  expect_equal(nrow(res$inv), 0)
})

test_that("invCall: one inversion with ragged ends in different accessions", {
  len.pan = 1e5
  # the left end differs by 2 kb: a small piece is inverted with the core or not
  res = callInv(list(a = genomeInv(len.pan),
                     b = genomeInv(len.pan, 20001, 80000),
                     c = genomeInv(len.pan, 22001, 80000)), len.pan)
  expect_equal(nrow(res$inv), 1)
  expect_equal(as.numeric(res$inv[1, c('beg.out', 'beg.in', 'end.in', 'end.out')]),
               c(20001, 22001, 80000, 80000))
  expect_equal(as.numeric(res$inv[1, c('a', 'b', 'c')]), c(1, -1, -1))
})

test_that("invCall: adjacent inversions with a common breakpoint", {
  len.pan = 1e5
  # [20001, 40000] and [40001, 70000] are inverted in place
  res = callInv(list(a = genomeInv(len.pan),
                     b = ivlFromOrder(c(1, 20001, 40001, 70001), c(20000, 40000, 70000, len.pan),
                                      c(1, -1, -1, 1))), len.pan)
  expect_equal(nrow(res$inv), 2)
  expect_equal(as.numeric(res$inv$beg.in), c(20001, 40001))
  expect_equal(as.numeric(res$inv$end.in), c(40000, 70000))
  expect_equal(nrow(res$cplx), 0)
})

test_that("invCall: transpositions, small inversions and circular starts", {
  len.pan = 1e5
  bl = list(a = genomeInv(len.pan),
            # transposition of [30001, 40000] after 70000
            b = ivlFromOrder(c(1, 40001, 30001, 70001), c(30000, 70000, 40000, len.pan), c(1, 1, 1, 1)),
            # small inversion
            c = genomeInv(len.pan, 50001, 50300),
            # another start of a circular chromosome
            d = ivlFromOrder(c(60001, 1), c(len.pan, 60000), c(1, 1)))
  bl = lapply(bl, invBlocks, len.min = 1000)
  expect_equal(max(bl$c$block), 1)
  expect_equal(max(bl$d$block), 1)

  res = invCall(bl, len.pan, len.min = 1000, tol = 1000)
  expect_equal(nrow(res$inv), 0)
  # junctions of the transposition
  expect_gt(nrow(res$cplx), 0)
  expect_true(all(res$cplx$b == -1))
  expect_true(all(res$cplx[, c('a', 'c', 'd')] == 1))
})

test_that("invCall: a small piece, moved and inverted, is not an inversion of the core", {
  len.pan = 1e5
  # pieces A = [30001, 60000], B = [60001, 62000]
  res = callInv(list(a = genomeInv(len.pan),
                     b = ivlFromOrder(c(1, 60001, 30001, 62001), c(30000, 62000, 60000, len.pan), c(1, -1, 1, 1)),
                     c = ivlFromOrder(c(1, 60001, 30001, 62001), c(30000, 62000, 60000, len.pan), c(1, 1, 1, 1))),
                len.pan)
  expect_equal(nrow(res$inv), 0)
  expect_gt(nrow(res$cplx), 0)
})
