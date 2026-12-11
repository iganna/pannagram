library(testthat)
source(system.file("utils", "utils.R", package = "pannagram"))
if(!exists("ivlFromVec")) source(system.file("utils/interval_func.R", package = "pannagram"))
source(system.file("visualisation", "panplot.R", package = "pannagram"))

test_that("getBlocks: direction of one-position blocks", {
  expect_equal(getBlocks(-5)$dir, 1)
  expect_equal(getBlocks(5)$dir, 0)
  expect_equal(getBlocks(c(-5, -4))$dir, 1)
  expect_equal(getBlocks_n(ivlFromVec(-5))$dir, 1)
  expect_equal(getBlocks_n(ivlFromVec(5))$dir, 0)
})

test_that("getBlocks and getBlocks_n agree", {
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
    expect_equal(getBlocks_n(ivlFromVec(v)), getBlocks(v))
  }
})
