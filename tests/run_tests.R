#!/usr/bin/env Rscript
entry = sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
root = dirname(dirname(normalizePath(entry)))
scripts = c("test_preprocess.R", "test_model.R")
for (script in scripts) {
  cat("Running", script, "\n")
  status = system2(file.path(R.home("bin"), "Rscript"), c("--vanilla", shQuote(file.path(root, "tests", script))))
  if (status != 0L) stop("Failed test script: ", script)
}
cat("All portable tests passed.\n")
