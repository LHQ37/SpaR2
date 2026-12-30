# Specification-driven public evaluation helpers for SpaR2.
# This module is an independent implementation of the documented metrics API.

define_rare_by_frequency <- function(labels, threshold = 0.01) {
  if (!is.numeric(threshold) || length(threshold) != 1L || is.na(threshold) ||
      threshold <= 0 || threshold >= 1) {
    stop("`threshold` must be a single numeric value between 0 and 1.")
  }
  labels <- as.character(labels)
  observed <- !is.na(labels)
  if (!any(observed)) stop("`labels` contains no non-missing values.")

  counts <- table(labels[observed])
  fractions <- as.numeric(counts) / sum(observed)
  rare_names <- names(counts)[fractions < threshold]
  flags <- rep(NA, length(labels))
  flags[observed] <- labels[observed] %in% rare_names

  list(
    is_rare = flags,
    rare_labels = rare_names,
    label_summary = data.frame(
      label = names(counts),
      count = as.integer(counts),
      fraction = fractions,
      is_rare = names(counts) %in% rare_names,
      row.names = NULL,
      stringsAsFactors = FALSE
    )
  )
}

annotate_clusters_by_majority_label <- function(labels, predicted_clusters) {
  if (length(labels) != length(predicted_clusters)) {
    stop("`labels` and `predicted_clusters` must have the same length.")
  }
  labels <- as.character(labels)
  predicted_clusters <- as.character(predicted_clusters)
  usable <- !is.na(labels) & !is.na(predicted_clusters)
  if (!any(usable)) stop("No cells have both non-missing labels and predicted clusters.")

  ids <- sort(unique(predicted_clusters[usable]))
  rows <- lapply(ids, function(id) {
    members <- usable & predicted_clusters == id
    counts <- sort(table(labels[members]), decreasing = TRUE)
    top_count <- max(counts)
    winners <- sort(names(counts)[counts == top_count])
    data.frame(
      predicted_cluster = id,
      cluster_size = sum(members),
      cluster_majority_label = winners[1L],
      majority_label_count = as.integer(top_count),
      majority_label_fraction = as.numeric(top_count / sum(members)),
      majority_tie_count = length(winners),
      row.names = NULL,
      stringsAsFactors = FALSE
    )
  })
  summary <- do.call(rbind, rows)
  majority <- rep(NA_character_, length(labels))
  majority[usable] <- summary$cluster_majority_label[
    match(predicted_clusters[usable], summary$predicted_cluster)
  ]
  list(cluster_majority_label = majority, cluster_summary = summary)
}

compute_binary_metrics <- function(truth, prediction) {
  if (length(truth) != length(prediction)) {
    stop("`truth` and `prediction` must have the same length.")
  }
  keep <- !is.na(truth) & !is.na(prediction)
  truth <- as.logical(truth[keep])
  prediction <- as.logical(prediction[keep])
  tp <- as.numeric(sum(truth & prediction))
  tn <- as.numeric(sum(!truth & !prediction))
  fp <- as.numeric(sum(!truth & prediction))
  fn <- as.numeric(sum(truth & !prediction))
  total <- tp + tn + fp + fn
  quotient <- function(numerator, denominator) {
    if (length(denominator) != 1L || is.na(denominator) ||
        !is.finite(denominator) || denominator == 0) return(NA_real_)
    numerator / denominator
  }
  precision <- quotient(tp, tp + fp)
  recall <- quotient(tp, tp + fn)
  f1 <- quotient(2 * tp, 2 * tp + fp + fn)
  accuracy <- quotient(tp + tn, total)
  mcc_denominator <- sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
  mcc <- quotient(tp * tn - fp * fn, mcc_denominator)
  expected <- quotient(
    (tp + fp) * (tp + fn) + (fn + tn) * (fp + tn), total * total
  )
  kappa <- quotient(accuracy - expected, 1 - expected)
  data.frame(
    F1 = f1, MCC = mcc, Kappa = kappa, Accuracy = accuracy,
    Precision = precision, Recall = recall, TP = tp, FP = fp, TN = tn,
    FN = fn, evaluated_cells = total, row.names = NULL
  )
}

evaluate_rare_cells <- function(labels, predicted_clusters, threshold = 0.01) {
  truth <- define_rare_by_frequency(labels, threshold)
  mapping <- annotate_clusters_by_majority_label(labels, predicted_clusters)
  predicted <- mapping$cluster_majority_label %in% truth$rare_labels
  predicted[is.na(mapping$cluster_majority_label)] <- NA
  metrics <- compute_binary_metrics(truth$is_rare, predicted)
  cluster_summary <- mapping$cluster_summary
  cluster_summary$predicted_is_rare_cluster <-
    cluster_summary$cluster_majority_label %in% truth$rare_labels
  list(
    metrics = metrics,
    true_rare = truth,
    predicted_rare = list(
      is_rare = predicted,
      cluster_majority_label = mapping$cluster_majority_label,
      cluster_summary = cluster_summary
    )
  )
}
