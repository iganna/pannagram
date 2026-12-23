library(testthat)
source(system.file("utils", "utils.R", package = "pannagram"))
if(!exists("ivlFromVec")) source(system.file("utils/interval_func.R", package = "pannagram"))
source(system.file("visualisation", "panplot.R", package = "pannagram"))

# Reference implementation from the former (vector) code path
.refGetBlocks <- function(v, len.min = 10000){
  
  # v <- h5read(file.comb.in, paste0(gr.accs.e, acc))
  # save(list = ls(), file = "tmp_workspace.RData")
  
  v.init = v
  v = v.init
  v.idx = seq_along(v)
  
  v.idx = v.idx[v != 0]
  v = v[v != 0]
  
  if(length(v) == 0){
    return(data.frame(own.b = numeric(), own.e = numeric(),
                      pan.b = numeric(), pan.e = numeric(), dir = numeric()))
  }
  
  # v.idx - values are pangenome coordinate
  # v.r - values are pangenome coordinate, but signed
  v.r = v.idx
  v.r = v.idx * sign(v)
  
  # beg and end - abstract indexes reflecting reduced v vectior
  # v.beg - v.end - pangenome coordinate but signed!
  # A run must be continuous in BOTH coordinate systems: in the pangenome
  # (diff(v.idx) == 1) and in the own genome (diff(v) == 1; this holds for
  # both directions, because reverse positions are stored with a minus sign).
  # Testing the pangenome only (findRuns(v.r)) glues distant own-genome
  # regions into one block and creates false huge inversions.
  pos.beg = which(c(TRUE, (diff(v.idx) != 1) | (diff(v) != 1)))
  pos.end = c(pos.beg[-1] - 1, length(v))
  v.b = data.frame(beg   = pos.beg,
                   end   = pos.end,
                   len   = pos.end - pos.beg + 1,
                   v.beg = v.r[pos.beg],
                   v.end = v.r[pos.end])
  
  # Now beg and end - values in own accession, also signed
  v.b[,'beg'] = v[v.b[,'beg']]
  v.b[,'end'] = v[v.b[,'end']]
  
  df = getBlocksMerge(v.b, len.min = len.min)
  return(df)
}

test_that("getBlocks: direction of one-position blocks", {
  expect_equal(getBlocks(ivlFromVec(c(-5, -4)))$dir, 1)
  expect_equal(getBlocks(ivlFromVec(-5))$dir, 1)
  expect_equal(getBlocks(ivlFromVec(5))$dir, 0)
})

test_that("getBlocks: the same as from the vector", {
  set.seed(5)
  for(it in 1:100){
    n = sample(1:6, 1)
    lens = sample(1:4, n, TRUE)
    starts = cumsum(sample(5:20, n, TRUE))
    v = unlist(lapply(seq_len(n), function(i){
      x = starts[i] + seq_len(lens[i]) - 1
      if(runif(1) < 0.5) -rev(x) else x
    }))
    v = c(v, rep(0, sample(0:3, 1)))
    expect_equal(getBlocks(ivlFromVec(v)), .refGetBlocks(v))
  }
})
