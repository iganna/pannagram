library(testthat)

if(!exists("findRuns"))    source(system.file("utils/utils.R", package = "pannagram"))
if(!exists("ivlFromVec"))  source(system.file("utils/interval_func.R", package = "pannagram"))

test_that("h5IvlReadAny: the vector and the interval formats give the same intervals", {
  skip_if_not_installed("rhdf5")
  v = c(0, 1, 2, 3, NA, 0, 10, 11, -20, -19, -18, 0, 5)
  ivl = ivlFromVec(replace(v, is.na(v), 0), blocks = FALSE)

  f.vec = tempfile(fileext = ".h5")
  f.ivl = tempfile(fileext = ".h5")
  suppressMessages({
    rhdf5::h5createFile(f.vec)
    rhdf5::h5createGroup(f.vec, "accs")
    rhdf5::h5write(v, f.vec, "accs/a")
    rhdf5::h5createFile(f.ivl)
    rhdf5::h5createGroup(f.ivl, "accs")
  })
  h5IvlWrite(f.ivl, "a", ivl, len.pan = length(v))

  x.vec = h5IvlReadAny(f.vec, "a")
  x.ivl = h5IvlReadAny(f.ivl, "a")
  rownames(x.vec) = NULL
  rownames(x.ivl) = NULL
  expect_equal(x.vec, x.ivl)
  expect_equal(x.ivl, h5IvlRead(f.ivl, "a"))
})

test_that("h5IvlReadAny: a dataset of another shape is an error", {
  skip_if_not_installed("rhdf5")
  f = tempfile(fileext = ".h5")
  suppressMessages({
    rhdf5::h5createFile(f)
    rhdf5::h5createGroup(f, "accs")
    rhdf5::h5write(matrix(1L, 4, 3), f, "accs/a")
  })
  expect_error(h5IvlReadAny(f, "a"), "is not an interval table")
  expect_error(h5IvlRead(f, "a"), "is not an interval table")
  suppressMessages(rhdf5::h5write(matrix(1L, 4, 6), f, "accs/b"))
  expect_error(h5IvlRead(f, "b"), "4 x 6")
  expect_error(h5IvlReadAny(f, "b"), "4 x 6")
  suppressMessages(rhdf5::h5write(array(1L, c(2, 5, 2)), f, "accs/c"))
  expect_error(h5IvlReadAny(f, "c"), "2 x 5 x 2")
})
