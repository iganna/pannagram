# The PSOCK worker owns its Python child. Only short control messages use
# the pipes, so large loci cannot fill a nonblocking processx pipe.
singleAlign <- function(seqs) {
  if (length(seqs) < 2L || anyNA(seqs) || is.null(names(seqs)) ||
      anyNA(names(seqs)) || any(!nzchar(names(seqs))) || anyDuplicated(names(seqs)))
    stop("Expected at least two sequences with unique, nonempty IDs")
  child <- get0(".singleWorker", envir = .GlobalEnv, inherits = FALSE)
  if (is.null(child)) {
    script <- system.file("single/worker.py", package = "pannagram", mustWork = TRUE)
    child <- processx::process$new("python3", c("-I", "-B", script),
      stdin = "|", stdout = "|", stderr = "|",
      env = c("current", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1",
              OMP_NUM_THREADS = "1", BLIS_NUM_THREADS = "1"))
    assign(".singleWorker", child, envir = .GlobalEnv)
  }
  path <- tempfile()
  on.exit(unlink(path))
  writeLines(seqs, path)
  child$write_input(paste0(path, "\n"))
  errors <- character()
  repeat {
    child$poll_io(-1)
    errors <- c(errors, child$read_error_lines())
    reply <- child$read_output_lines(n = 1)
    if (length(reply)) break
    if (!child$is_alive()) stop("single worker exited ", paste(errors, collapse = " "))
  }
  if (reply != "OK") stop(reply)
  rows <- readLines(path)
  if (!identical(gsub("-", "", rows, fixed = TRUE), unname(seqs)))
    stop("single output does not match input")
  setNames(rows, names(seqs))
}
