# Public SpaR2 interface. The numerical operations delegate to the preserved
# formal implementation in this directory.

SPAR2_DEFAULTS <- list(
  seed = 20261021L,
  expression_k = 20L,
  q_k = 6L,
  Q_cut = 0.6,
  ratio = 0.2,
  max_iter = 100L,
  rare_threshold = 0.05,
  variable_features = 2000L,
  pca_dimensions = 50L,
  alpha = 0.7,
  spatial_k = 5L
)

read_spar2_metadata <- function(path) {
  header <- names(utils::read.csv(path, nrows = 0, check.names = FALSE))
  if (!"cid" %in% header) {
    stop("Metadata must contain a `cid` column.")
  }
  col_classes <- rep(NA_character_, length(header))
  character_columns <- intersect(c("cid", "class"), header)
  col_classes[match(character_columns, header)] <- "character"
  metadata <- utils::read.csv(
    path, stringsAsFactors = FALSE, check.names = FALSE,
    colClasses = col_classes
  )
  metadata$cid <- as.character(metadata$cid)
  metadata
}

load_spar2 <- function(repo_dir = NULL, rebuild = FALSE, cache_dir = NULL) {
  if (is.null(repo_dir)) {
    stop("`repo_dir` is required when SpaR2 is used without installing it as a package.")
  }
  repo_dir <- normalizePath(repo_dir, mustWork = TRUE)
  required <- c("Seurat", "Rcpp", "RcppArmadillo")
  missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Missing R packages: ", paste(missing, collapse = ", "))

  cpp <- file.path(repo_dir, "src", "cpp", "knn_vote.cpp")
  sources <- file.path(repo_dir, "src", "R", c(
    "utils.R", "functions.R", "FindRare.R", "spatial_q_strategies.R",
    "public_metrics.R"
  ))
  missing_files <- c(cpp, sources)[!file.exists(c(cpp, sources))]
  if (length(missing_files)) stop("Missing SpaR2 source files: ", paste(missing_files, collapse = ", "))
  if (is.null(cache_dir)) cache_dir <- file.path(tempdir(), "spar2_rcpp_cache")
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  Rcpp::sourceCpp(cpp, rebuild = rebuild, cacheDir = cache_dir, showOutput = FALSE)
  for (path in sources) source(path, local = .GlobalEnv)
  invisible(TRUE)
}

prepare_spar2_object <- function(counts, metadata, dataset = "SpaR2", params = SPAR2_DEFAULTS) {
  required_columns <- c("cid", "x", "y")
  if (!all(required_columns %in% names(metadata))) {
    stop("Metadata must contain columns: cid, x, y.")
  }
  if (is.data.frame(counts)) counts <- as.matrix(counts)
  if (!inherits(counts, "Matrix") && !is.matrix(counts)) counts <- as.matrix(counts)
  if (is.null(colnames(counts))) stop("The count matrix must have spot IDs as column names.")
  count_ids <- as.character(colnames(counts))
  metadata_ids <- as.character(metadata$cid)
  if (anyNA(count_ids) || any(count_ids == "") || anyDuplicated(count_ids)) {
    stop("Count-matrix spot IDs must be non-missing and unique.")
  }
  if (anyNA(metadata_ids) || any(metadata_ids == "") || anyDuplicated(metadata_ids)) {
    stop("Metadata spot IDs must be non-missing and unique.")
  }
  if (!setequal(count_ids, metadata_ids)) stop("Count and metadata spot-ID sets differ.")
  metadata <- metadata[match(count_ids, metadata_ids), , drop = FALSE]
  if (!identical(count_ids, as.character(metadata$cid))) stop("Spot alignment failed.")

  set.seed(params$seed)
  object <- Seurat::CreateSeuratObject(counts = counts, project = dataset, min.cells = 3)
  if (!identical(colnames(object), metadata$cid)) stop("Seurat changed spot IDs or order.")
  if ("class" %in% names(metadata)) object$label <- metadata$class
  object <- Seurat::NormalizeData(object, verbose = FALSE)
  object <- Seurat::FindVariableFeatures(object, nfeatures = params$variable_features, verbose = FALSE)
  object <- Seurat::ScaleData(object, verbose = FALSE)
  object <- Seurat::RunPCA(object, npcs = params$pca_dimensions, verbose = FALSE)
  object <- Seurat::RunUMAP(object, dims = seq_len(params$pca_dimensions), verbose = FALSE)
  object <- Seurat::FindNeighbors(
    object, k.param = params$expression_k, compute.SNN = FALSE, prune.SNN = 0,
    reduction = "pca", dims = seq_len(params$pca_dimensions),
    force.recalc = FALSE, return.neighbor = TRUE, verbose = FALSE
  )
  coordinates <- metadata[, c("x", "y"), drop = FALSE]
  rownames(coordinates) <- metadata$cid
  list(object = object, metadata = metadata, coordinates = coordinates)
}

run_spar2 <- function(object, spatial_coordinates, params = SPAR2_DEFAULTS) {
  bundle <- ComputeSpatialQStrategies(
    sc_object = object, spatial_coords = spatial_coordinates, assay = "RNA",
    q_k = params$q_k, spatial_k = params$spatial_k, alpha = params$alpha
  )
  graph <- bundle$graphs$baseline
  clusters <- .find_rare_from_components(
    knn.matrix = graph$knn.matrix, knn.dist = graph$knn.dist,
    cell.cpt = bundle$scores$Q1_value, k = params$q_k,
    Q_cut = params$Q_cut, ratio = params$ratio, max_iter = params$max_iter
  )
  names(clusters) <- colnames(object)
  list(clusters = clusters, scores = bundle$scores, parameters = params)
}

summarize_spar2_clusters <- function(predicted_clusters, total_spots = length(predicted_clusters)) {
  if (length(predicted_clusters) == 0 || total_spots < 1) {
    stop("At least one predicted cluster and one spot are required.")
  }
  cluster_sizes <- table(as.character(predicted_clusters))
  summary <- data.frame(
    predicted_cluster = names(cluster_sizes),
    cluster_size = as.integer(cluster_sizes),
    stringsAsFactors = FALSE,
    row.names = NULL
  )
  summary$cluster_fraction <- summary$cluster_size / as.numeric(total_spots)
  summary$is_low_abundance <- summary$cluster_fraction < 0.05
  summary
}

write_spar2_result <- function(result, output_dir, labels = NULL) {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  spot_ids <- rownames(result$scores)
  output <- data.frame(
    cell_id = spot_ids,
    predicted_cluster = as.character(result$clusters[spot_ids]),
    Q_value = result$scores[spot_ids, "Q_value"],
    Q1_value = result$scores[spot_ids, "Q1_value"],
    stringsAsFactors = FALSE
  )
  if (!is.null(labels)) output$true_label <- as.character(labels)
  utils::write.csv(output, file.path(output_dir, "spar2_predictions.csv"), row.names = FALSE)
  utils::write.csv(
    data.frame(parameter = names(result$parameters), value = unlist(result$parameters), row.names = NULL),
    file.path(output_dir, "spar2_parameters.csv"), row.names = FALSE
  )
  utils::write.csv(
    summarize_spar2_clusters(output$predicted_cluster, total_spots = nrow(output)),
    file.path(output_dir, "spar2_cluster_summary.csv"), row.names = FALSE
  )
  invisible(output)
}
