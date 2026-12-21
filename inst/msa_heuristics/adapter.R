# Boundary D (msa_heuristics) from R.
# Every R process keeps one Python worker for all its calls. Only short control
# messages use the pipes, the sequences go through a file, so large loci cannot
# fill a nonblocking processx pipe.

#' Align sequences with Boundary D
#'
#' @param seqs Named character vector of nonempty sequences (unique names).
#' @param file.work File for the exchange with the worker; removed after the call.
#' @param mode "D" (Boundary D) or "Dplus" (D followed by one pass of D+).
#' @return Named character vector of the aligned rows, in the order of seqs. In mode
#'   Dplus the statistics of the worker are in attr(, "stats").
heuristicsAlign <- function(seqs, file.work = tempfile(), mode = "D") {
  if (!(length(mode) == 1 && mode %in% c("D", "Dplus")))
    stop("Unknown mode of msa_heuristics: ", paste(mode, collapse = " "))
  if (length(seqs) < 1L || anyNA(seqs) || any(!nzchar(seqs)) || is.null(names(seqs)) ||
      anyNA(names(seqs)) || any(!nzchar(names(seqs))) || anyDuplicated(names(seqs)))
    stop("Expected nonempty sequences with unique, nonempty IDs")
  child <- get0(".heuristicsWorker", envir = .GlobalEnv, inherits = FALSE)
  if (is.null(child) || !child$is_alive()) {
    script <- system.file("msa_heuristics/worker.py", package = "pannagram", mustWork = TRUE)
    child <- processx::process$new("python3", c("-I", "-B", script),
      stdin = "|", stdout = "|", stderr = "|",
      env = c("current", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1",
              OMP_NUM_THREADS = "1", BLIS_NUM_THREADS = "1"))
    assign(".heuristicsWorker", child, envir = .GlobalEnv)
  }
  file.stats <- paste0(file.work, ".stats.json")
  on.exit(unlink(c(file.work, file.stats)))
  writeLines(unname(seqs), file.work)
  path <- normalizePath(file.work)
  if (grepl("[\t\r\n]", path)) stop("Tab or newline in the path ", path)
  request <- if (mode == "D") path else paste0(mode, "\t", path)
  child$write_input(paste0(request, "\n"))
  errors <- character()
  repeat {
    child$poll_io(-1)
    errors <- c(errors, child$read_error_lines())
    reply <- child$read_output_lines(n = 1)
    if (length(reply)) break
    if (!child$is_alive()) stop("msa_heuristics worker exited ", paste(errors, collapse = " "))
  }
  if (reply != "OK") stop(reply)
  rows <- readLines(file.work)
  if (!identical(gsub("-", "", rows, fixed = TRUE), unname(seqs)))
    stop("msa_heuristics output does not match input")
  rows <- setNames(rows, names(seqs))
  if (mode == "Dplus") {
    if (!file.exists(file.stats)) stop("msa_heuristics wrote no statistics for Dplus")
    attr(rows, "stats") <- jsonlite::fromJSON(file.stats, simplifyVector = TRUE)
  }
  rows
}
