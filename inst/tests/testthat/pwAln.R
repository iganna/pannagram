library(testthat)
source(system.file("utils", "utils.R", package = "pannagram"))

test_that("pwAln: identical sequences, unnamed", {
  skip_if_not_installed("pwalign")
  expect_equal(pwAln("ACGT", "ACGT"), c("ACGT", "ACGT"))
})

test_that("pwAln: aligned sequences have the same length and keep the names", {
  skip_if_not_installed("pwalign")
  res = pwAln(c(a = "ACGTTACG"), c(b = "ACGACG"))
  expect_equal(names(res), c("a", "b"))
  expect_equal(nchar(res[["a"]]), nchar(res[["b"]]))
  expect_equal(gsub("-", "", res), c(a = "ACGTTACG", b = "ACGACG"))
})
