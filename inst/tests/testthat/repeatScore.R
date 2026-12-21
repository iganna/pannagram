library(testthat)
source(system.file("utils", "utils.R", package = "pannagram"))

# Reference: count the literal substrings
repeatScoreRef <- function(s, wsize, dup.cutoff = 2){
  i = seq_len(nchar(s) - wsize + 1)
  cnt = table(substring(s, i, i + wsize - 1))
  sum(cnt[cnt > dup.cutoff]) / length(i)
}

test_that("repeatScore: windows longer than a double holds (2^53)", {
  s = paste0("ACG", strrep("T", 31))
  expect_equal(repeatScore(s, 30), repeatScoreRef(s, 30))
  expect_equal(repeatScore(s, 30), 0)
})

test_that("repeatScoreVec: windows longer than 64 bits", {
  s = paste0(strrep("A", 34), "CGT")
  expect_equal(repeatScoreVec(s, 33), repeatScoreRef(s, 33))
  expect_equal(repeatScoreVec(s, 33), 0)
})

test_that("repeatScore and repeatScoreVec agree with the reference around 53 and 64 bits", {
  set.seed(3)
  for(it in 1:200){
    alph = list(c("A", "T"), c("A", "C", "G", "T"), c("A", "C", "G", "T", "N"))[[sample(3, 1)]]
    k = sample(c(11, 26, 27, 32, 33, 34, 53, 54, 64, 65), 1)
    len = sample((k + 1):(k + 120), 1)
    unit = paste(sample(alph, sample(1:5, 1), TRUE), collapse = "")
    s = substr(strrep(unit, ceiling(len / nchar(unit))), 1, len)
    for(p in sample(len, sample(0:3, 1))) substr(s, p, p) = sample(alph, 1)
    r = repeatScoreRef(s, k)
    expect_equal(repeatScore(s, k), r)
    expect_equal(repeatScoreVec(s, k), r)
  }
})

test_that("repeatScore: a sequence shorter than wsize scores 0 with a warning", {
  expect_warning(r <- repeatScore("ACGT", 11), "shorter than wsize")
  expect_equal(r, 0)
  expect_warning(r <- repeatScore("", 11), "shorter than wsize")
  expect_equal(r, 0)
  expect_silent(repeatScore(strrep("A", 11), 11))
})

test_that("repeatScoreVec: short sequences score 0, one warning for all", {
  s = c(strrep("ACGT", 10), "ACGT", "AC")
  expect_warning(r <- repeatScoreVec(s, 11), "2 sequence\\(s\\) shorter than wsize")
  expect_equal(r[2:3], c(0, 0))
  expect_equal(r[1], repeatScoreRef(s[1], 11))
})
