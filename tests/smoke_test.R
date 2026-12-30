#!/usr/bin/env Rscript

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1L]
script_path <- sub("^--file=", "", script_arg)
if (!file.exists(script_path)) {
  decoded_path <- gsub("~\\+~", " ", script_path)
  if (file.exists(decoded_path)) script_path <- decoded_path
}
script_path <- normalizePath(script_path, mustWork = TRUE)
repo <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
source(file.path(repo, "src", "R", "spar2.R"))
stopifnot(SPAR2_DEFAULTS$alpha == 0.7,
          SPAR2_DEFAULTS$spatial_k == 5L,
          SPAR2_DEFAULTS$expression_k == 20L,
          SPAR2_DEFAULTS$q_k == 6L,
          SPAR2_DEFAULTS$seed == 20261021L,
          SPAR2_DEFAULTS$rare_threshold == 0.05)
for (path in c(list.files(file.path(repo, "src", "R"), full.names = TRUE),
              file.path(repo, "scripts", "run_spar2.R"))) {
  parse(path)
}
cat("SpaR2 release smoke test passed: defaults and R syntax are valid.\n")
