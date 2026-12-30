#!/usr/bin/env Rscript

parse_args <- function(args) {
  values <- list()
  index <- 1L
  while (index <= length(args)) {
    key <- args[[index]]
    if (!startsWith(key, "--") || index == length(args)) stop("Arguments must use --name value pairs.")
    values[[sub("^--", "", key)]] <- args[[index + 1L]]
    index <- index + 2L
  }
  values
}

args <- parse_args(commandArgs(trailingOnly = TRUE))
required <- c("counts", "metadata", "output")
missing <- required[!required %in% names(args)]
if (length(missing)) {
  stop("Usage: Rscript scripts/run_spar2.R --counts FILE.rds --metadata FILE.csv --output DIR [--alpha 0.7 --spatial-k 5]")
}
script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1L]
script_path <- sub("^--file=", "", script_arg)
if (!file.exists(script_path)) {
  decoded_path <- gsub("~\\+~", " ", script_path)
  if (file.exists(decoded_path)) script_path <- decoded_path
}
repo_dir <- normalizePath(file.path(dirname(normalizePath(script_path, mustWork = TRUE)), ".."),
                          mustWork = TRUE)
source(file.path(repo_dir, "src", "R", "spar2.R"))
load_spar2(repo_dir)

params <- SPAR2_DEFAULTS
if (!is.null(args$alpha)) params$alpha <- as.numeric(args$alpha)
if (!is.null(args[["spatial-k"]])) params$spatial_k <- as.integer(args[["spatial-k"]])
if (!is.null(args$seed)) params$seed <- as.integer(args$seed)

counts <- readRDS(args$counts)
metadata <- read_spar2_metadata(args$metadata)
dataset <- if (is.null(args$dataset)) tools::file_path_sans_ext(basename(args$counts)) else args$dataset
prepared <- prepare_spar2_object(counts, metadata, dataset, params)
result <- run_spar2(prepared$object, prepared$coordinates, params)
labels <- if ("class" %in% names(prepared$metadata)) prepared$metadata$class else NULL
output <- write_spar2_result(result, args$output, labels)

if (!is.null(labels)) {
  evaluation <- evaluate_rare_cells(labels, result$clusters, threshold = params$rare_threshold)
  utils::write.csv(as.data.frame(evaluation$metrics), file.path(args$output, "spar2_metrics.csv"), row.names = FALSE)
}
cat("SpaR2 completed:", nrow(output), "spots; output:", normalizePath(args$output), "\n")
