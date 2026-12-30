 .rescale01 <- function(x) {
  x <- as.numeric(x)
  keep <- is.finite(x)
  out <- rep(NA_real_, length(x))
  if (!any(keep)) {
    return(out)
  }
  rng <- range(x[keep])
  if (rng[1] == rng[2]) {
    out[keep] <- 0.5
    return(out)
  }
  out[keep] <- (x[keep] - rng[1]) / (rng[2] - rng[1])
  out
}

.map_to_reference_distribution <- function(raw_scores, reference_scores) {
  raw_scores <- as.numeric(raw_scores)
  reference_scores <- as.numeric(reference_scores)
  keep <- is.finite(raw_scores)
  out <- rep(NA_real_, length(raw_scores))
  n_keep <- sum(keep)
  if (n_keep == 0) {
    return(out)
  }
  probs <- (rank(raw_scores[keep], ties.method = "average") - 0.5) / n_keep
  out[keep] <- as.numeric(stats::quantile(reference_scores, probs = probs, names = FALSE, type = 8))
  out
}

.local_signal_rank <- function(signal, neighbor_matrix) {
  signal <- as.numeric(signal)
  vapply(seq_len(nrow(neighbor_matrix)), function(i) {
    idx <- c(i, neighbor_matrix[i, ])
    idx <- idx[!is.na(idx)]
    values <- signal[idx]
    self_value <- signal[i]
    (sum(self_value > values) + 0.5 * sum(self_value == values)) / length(values)
  }, numeric(1))
}

ComputeSpatialQStrategies <- function(
  sc_object,
  spatial_coords,
  assay = "RNA",
  q_k = 6,
  spatial_k = 6,
  alpha = 0.7
) {
  if (!is.numeric(alpha) || length(alpha) != 1 || !is.finite(alpha) || alpha < 0 || alpha > 1) {
    stop("alpha must be one numeric value between 0 and 1.")
  }

  coords <- .prepare_spatial_coords(spatial_coords, cell_names = colnames(sc_object))
  spatial_graph <- .build_spatial_knn(coords, k = spatial_k)
  spatial_knn <- spatial_graph$knn

  base_knn_info <- .get_knn_from_seurat(sc_object, assay = assay)
  base_knn <- base_knn_info$knn
  base_knn_dist <- base_knn_info$dist
  k_param <- ncol(base_knn)

  base_q <- .compute_q_from_knn(base_knn, k = q_k, k.param = k_param)
  base_q_scaled <- .rescale01(base_q)

  q1_local_rank <- .local_signal_rank(base_q, spatial_knn)
  q1_raw <- alpha * base_q_scaled + (1 - alpha) * q1_local_rank

  q1 <- .map_to_reference_distribution(q1_raw, base_q)

  list(
    scores = data.frame(
      Q_value = base_q,
      Q1_value = q1,
      row.names = colnames(sc_object)
    ),
    graphs = list(
      baseline = list(knn.matrix = base_knn, knn.dist = base_knn_dist)
    )
  )
}
