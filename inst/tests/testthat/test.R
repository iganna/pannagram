library(testthat)

# Tests run against the INSTALLED package: every test file sources its code via
# system.file(). Reinstall before testing changes of the working tree.
path.pkg <- system.file(package = "pannagram", mustWork = TRUE)
cat("Testing the package in", path.pkg, "\n")

utils_file <- system.file("utils/utils.R", package = "pannagram")
source(utils_file)
all_functions <- ls()

test_files <- list.files(system.file("tests/testthat", package = "pannagram"), pattern = "\\.R$")
test_functions <- gsub("\\.R$", "", test_files)
test_functions <- setdiff(test_functions, "test")

# Failed expectations and errors of every file, so that the run can fail as a whole
n_failed <- 0
failed_files <- c()
for (test_file in test_files) {
  if (test_file != "test.R") {
    res <- tryCatch(
      as.data.frame(test_file(system.file(paste0("tests/testthat/", test_file), package = "pannagram"))),
      error = function(e) {
        cat("Error in", test_file, ":", conditionMessage(e), "\n")
        NULL
      })
    n_file <- if (is.null(res)) 1 else sum(res$failed) + sum(res$error)
    if (n_file > 0) {
      n_failed <- n_failed + n_file
      failed_files <- c(failed_files, test_file)
    }
  }
}

untested_functions <- setdiff(all_functions, test_functions)
n_untested <- length(untested_functions)

if (n_untested > 0) {
  cat(paste0("\nWarning: The following ", n_untested, " functions are not covered by tests:\n"))
  cat(paste("- ", untested_functions, collapse = "\n"))
  cat("\n")
} else {
  cat("\nAll functions are covered by tests.\n")
}

if (n_failed > 0) {
  cat(paste0("\nFAILED: ", n_failed, " failures or errors in ", length(failed_files), " files:\n"))
  cat(paste("- ", failed_files, collapse = "\n"))
  cat("\n")
  quit(save = "no", status = 1)
}
cat("\nAll tests passed.\n")
