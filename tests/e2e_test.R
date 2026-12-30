#!/usr/bin/env Rscript

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1L]
script_path <- sub("^--file=", "", script_arg)
if (!file.exists(script_path)) {
  decoded_path <- gsub("~\\+~", " ", script_path)
  if (file.exists(decoded_path)) script_path <- decoded_path
}
script_path <- normalizePath(script_path, mustWork = TRUE)
repo <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
rscript <- file.path(R.home("bin"), "Rscript")
source(file.path(repo, "src", "R", "spar2.R"))

run_checked <- function(script, args) {
  # system2 constructs a command line on this platform; quote each argument so
  # paths containing spaces remain one argument, without changing their value.
  status <- system2(
    rscript,
    args = shQuote(c(normalizePath(script, mustWork = TRUE), as.character(args)))
  )
  stopifnot(status == 0L)
}

run_case <- function(rare_spots) {
  work <- file.path(tempdir(), paste0("spar2_e2e_case_", rare_spots, "_with spaces"))
  dir.create(work, recursive = TRUE, showWarnings = FALSE)
  counts_path <- file.path(work, "counts.rds")
  metadata_path <- file.path(work, "metadata.csv")
  with_class <- file.path(work, "with_class")
  without_class <- file.path(work, "without_class")
  shuffled <- file.path(work, "shuffled")

  run_checked(file.path(repo, "examples", "make_example.R"),
              c(counts_path, metadata_path, rare_spots))
  counts <- readRDS(counts_path)
  metadata <- read_spar2_metadata(metadata_path)
  stopifnot(identical(dim(counts), c(3000L, 200L)))
  stopifnot(is.character(metadata$cid), is.character(metadata$class))
  stopifnot(identical(colnames(counts), metadata$cid))
  stopifnot(mean(metadata$class == "low_abundance") == rare_spots / 200)
  stopifnot(mean(metadata$class == "low_abundance") < 0.05)
  stopifnot(all(metadata$x[metadata$class == "low_abundance"] == 20L))
  stopifnot(all(metadata$y[metadata$class == "low_abundance"] <= rare_spots))

  run_checked(file.path(repo, "scripts", "run_spar2.R"), c(
    "--counts", counts_path, "--metadata", metadata_path,
    "--dataset", paste0("synthetic_", rare_spots), "--output", with_class
  ))
  metadata_no_class <- metadata[, setdiff(names(metadata), "class"), drop = FALSE]
  no_class_path <- file.path(work, "metadata_no_class.csv")
  utils::write.csv(metadata_no_class, no_class_path, row.names = FALSE)
  run_checked(file.path(repo, "scripts", "run_spar2.R"), c(
    "--counts", counts_path, "--metadata", no_class_path,
    "--dataset", paste0("synthetic_", rare_spots, "_no_class"), "--output", without_class
  ))
  shuffled_metadata <- metadata[seq(nrow(metadata), 1L), , drop = FALSE]
  shuffled_path <- file.path(work, "metadata_shuffled.csv")
  utils::write.csv(shuffled_metadata, shuffled_path, row.names = FALSE)
  run_checked(file.path(repo, "scripts", "run_spar2.R"), c(
    "--counts", counts_path, "--metadata", shuffled_path,
    "--dataset", paste0("synthetic_", rare_spots, "_shuffled"), "--output", shuffled
  ))

  pred_with <- utils::read.csv(file.path(with_class, "spar2_predictions.csv"), stringsAsFactors = FALSE)
  pred_without <- utils::read.csv(file.path(without_class, "spar2_predictions.csv"), stringsAsFactors = FALSE)
  pred_shuffled <- utils::read.csv(file.path(shuffled, "spar2_predictions.csv"), stringsAsFactors = FALSE)
  stopifnot(nrow(pred_with) == 200L, identical(pred_with$cell_id, metadata$cid))
  stopifnot(identical(pred_with$cell_id, pred_without$cell_id),
            identical(pred_with$cell_id, pred_shuffled$cell_id))
  stopifnot(identical(pred_with$predicted_cluster, pred_without$predicted_cluster),
            identical(pred_with$predicted_cluster, pred_shuffled$predicted_cluster))
  stopifnot(all(is.finite(pred_with$Q_value)), all(is.finite(pred_with$Q1_value)))
  stopifnot(!file.exists(file.path(without_class, "spar2_metrics.csv")))

  cluster_summary <- utils::read.csv(file.path(with_class, "spar2_cluster_summary.csv"),
                                     stringsAsFactors = FALSE)
  stopifnot(all(cluster_summary$cluster_fraction == cluster_summary$cluster_size / 200))
  stopifnot(identical(cluster_summary$is_low_abundance,
                      cluster_summary$cluster_fraction < 0.05))
  metrics <- utils::read.csv(file.path(with_class, "spar2_metrics.csv"), stringsAsFactors = FALSE)
  cat("case", rare_spots, "true rare spots; predicted clusters:\n")
  print(cluster_summary)
  cat("case", rare_spots, "metrics:\n")
  print(metrics)
  stopifnot(nrow(metrics) == 1L)
  list(summary = cluster_summary, metrics = metrics)
}

# Numeric-looking and zero-padded IDs remain exact character identifiers.
id_path <- file.path(tempdir(), "spar2_id_metadata_with spaces.csv")
utils::write.csv(data.frame(cid = c("001", "01", "1"), class = c("A", "01", "1"),
                            x = c(1, 2, 3), y = c(3, 4, 5)),
                 id_path, row.names = FALSE, quote = TRUE)
id_metadata <- read_spar2_metadata(id_path)
stopifnot(is.character(id_metadata$cid), is.character(id_metadata$class),
          identical(id_metadata$cid, c("001", "01", "1")),
          identical(id_metadata$class, c("A", "01", "1")))

case_9 <- run_case(9L)
case_8 <- run_case(8L)
# These are performance observations, not execution gates: the 9-spot case is
# intentionally outside protected_max_size=8, while the 8-spot case is inside.
stopifnot(all(case_9$summary$is_low_abundance == (case_9$summary$cluster_fraction < 0.05)))
stopifnot(all(case_8$summary$is_low_abundance == (case_8$summary$cluster_fraction < 0.05)))

boundary <- summarize_spar2_clusters(c(rep("exact", 10), rep("large", 190)))
stopifnot(!boundary$is_low_abundance[boundary$predicted_cluster == "exact"])
boundary <- summarize_spar2_clusters(c(rep("below", 9), rep("large", 191)))
stopifnot(boundary$is_low_abundance[boundary$predicted_cluster == "below"])

cat("SpaR2 end-to-end test passed: generation, Rcpp, clustering, IDs, class independence, metadata order, Q/Q1, protection-size cases, and 5% boundary.\n")
