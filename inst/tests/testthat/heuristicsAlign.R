library(testthat)

file.adapter = system.file("msa_heuristics/adapter.R", package = "pannagram")
if(nzchar(file.adapter) && !exists("heuristicsAlign")) source(file.adapter)

test_that("heuristicsAlign: rows keep the order, the names and the bases", {
  skip_if(!nzchar(file.adapter), "msa_heuristics is not installed")
  skip_if_not_installed("processx")
  s = c(a = "ACGTACGTTTGACCAGTAGGATCCA", b = "ACGTACGTTTGACCATAGGATCCA",
        c = "ACGTTTGACCAGTAGGATCCAGGG", d = "ACGTACGTTTGACCAGTAGGATCCA")
  rows = heuristicsAlign(s)
  expect_equal(names(rows), names(s))
  expect_equal(length(unique(nchar(rows))), 1)
  expect_equal(gsub("-", "", rows), s)
  expect_equal(rows[["a"]], rows[["d"]])
  mx = do.call(rbind, strsplit(rows, ""))
  expect_true(all(colSums(mx != "-") > 0))
})

test_that("heuristicsAlign: one sequence, IUPAC letters, N", {
  skip_if(!nzchar(file.adapter), "msa_heuristics is not installed")
  skip_if_not_installed("processx")
  expect_equal(heuristicsAlign(c(x = "ACGT")), c(x = "ACGT"))
  s = c(a = "ACGTRYACGTNNACGT", b = "ACGTACACGTACGT")
  rows = heuristicsAlign(s)
  expect_equal(gsub("-", "", rows), s)
})

test_that("heuristicsAlign: wrong input is an error", {
  skip_if(!nzchar(file.adapter), "msa_heuristics is not installed")
  expect_error(heuristicsAlign(c(a = "ACGT", a = "ACG")))
  expect_error(heuristicsAlign(c(a = "ACGT", b = "")))
  expect_error(heuristicsAlign(c("ACGT", "ACG")))
  expect_error(heuristicsAlign(c(a = "ACGT", b = "AC-T")), "ValueError")
})

test_that("heuristicsAlign: Dplus keeps the bases and returns the statistics", {
  skip_if(!nzchar(file.adapter), "msa_heuristics is not installed")
  skip_if_not_installed("processx")
  skip_if_not_installed("jsonlite")
  s = c(a = "ACGTACGTTTGACCAGTAGGATCCAACGTTTAAACCCGGG",
        b = "ACGTACGTTTGACCAGTAGGATCCAACGTTTAAACCCGGG",
        c = "ACGTACGTTTCGCGCGCGCGATCCAACGTTTAAACCCGGG",
        d = "ACGTACGTTTGACCATAGGATCCAACGTTTAAACCCGG")
  f = tempfile()
  rows = heuristicsAlign(s, file.work = f, mode = "Dplus")
  st = attr(rows, "stats")
  expect_equal(as.character(gsub("-", "", rows)), unname(s))
  expect_equal(names(rows), names(s))
  expect_equal(rows[["a"]], rows[["b"]])
  expect_equal(st$mode, "Dplus")
  expect_true(st$q_after >= st$q_before)
  expect_equal(st$width_dplus, unique(nchar(rows)))
  expect_false(file.exists(paste0(f, ".stats.json")))
  # D after Dplus on the same worker: no statistics, the same as before
  d1 = heuristicsAlign(s, mode = "D")
  expect_null(attr(d1, "stats"))
  expect_error(heuristicsAlign(s, mode = "E"), "Unknown mode")
})
