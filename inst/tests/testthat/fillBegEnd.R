library(testthat)
source(system.file("analys", "analys_func.R", package = "pannagram"))

# Brute force: every position of an annotation gets its index
fillBegEndRef <- function(len.acc, gff){
  g = rep(0, len.acc)
  gff = gff[gff$end <= len.acc,]
  gff = gff[order(gff$beg),]
  if(!('idx' %in% colnames(gff))) gff$idx = seq_len(nrow(gff))
  for(i in seq_len(nrow(gff))) g[gff$beg[i]:gff$end[i]] = gff$idx[i]
  g
}

test_that("fillBegEnd: one-position annotation does not shift the rest", {
  expect_equal(fillBegEnd(5, data.frame(beg = 2, end = 2)), c(0, 1, 0, 0, 0))
  expect_equal(fillBegEnd(6, data.frame(beg = c(2, 4), end = c(2, 6))), c(0, 1, 0, 2, 2, 2))
})

test_that("fillBegEnd: adjacent annotations and the end of the vector", {
  expect_equal(fillBegEnd(5, data.frame(beg = c(1, 3), end = c(2, 4))), c(1, 1, 2, 2, 0))
  expect_equal(fillBegEnd(6, data.frame(beg = c(1, 4), end = c(3, 6))), c(1, 1, 1, 2, 2, 2))
  expect_equal(fillBegEnd(4, data.frame(beg = numeric(0), end = numeric(0))), c(0, 0, 0, 0))
})

test_that("fillBegEnd: shared position and wrong coordinates are errors", {
  expect_error(capture.output(fillBegEnd(6, data.frame(beg = c(1, 3), end = c(3, 5)))), "Overlap")
  expect_error(capture.output(fillBegEnd(6, data.frame(beg = 4, end = 2))), "Wrong coordinates")
  expect_error(capture.output(fillBegEnd(5, data.frame(beg = 1.5, end = 3.5))), "Wrong coordinates")
})

test_that("fillBegEnd: random non-overlapping annotations, own indexes", {
  set.seed(1)
  for(it in 1:300){
    len.acc = sample(20:200, 1); k = sample(1:8, 1)
    cuts = sort(sample(1:(len.acc + 5), 2 * k))
    gff = data.frame(beg = cuts[c(TRUE, FALSE)], end = cuts[c(FALSE, TRUE)])
    if(runif(1) < 0.3) gff$end[1] = gff$beg[1]
    if(runif(1) < 0.5) gff$idx = sample(100, k)
    gff = gff[sample(nrow(gff)), , drop = FALSE]
    expect_equal(fillBegEnd(len.acc, gff), fillBegEndRef(len.acc, gff))
  }
})
