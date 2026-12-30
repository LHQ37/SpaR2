#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L || length(args) > 3L) {
  stop("Usage: Rscript examples/make_example.R COUNTS.rds METADATA.csv [RARE_SPOTS]")
}
rare_spots <- if (length(args) == 3L) as.integer(args[[3L]]) else 9L
if (is.na(rare_spots) || rare_spots < 1L || rare_spots > 9L) {
  stop("RARE_SPOTS must be an integer between 1 and 9.")
}

set.seed(20261021L)
n_genes <- 3000L
n_spots <- 200L
spot_ids <- sprintf("spot_%02d", seq_len(n_spots))
gene_ids <- sprintf("gene_%04d", seq_len(n_genes))
counts <- matrix(rpois(n_genes * n_spots, lambda = 1), nrow = n_genes,
                 dimnames = list(gene_ids, spot_ids))
metadata <- data.frame(
  cid = spot_ids,
  x = rep(seq_len(20L), length.out = n_spots),
  y = rep(seq_len(10L), each = 20L),
  stringsAsFactors = FALSE
)
metadata$class <- with(metadata, ifelse(
  x <= 10L, "group_A",
  ifelse(x <= 16L, "group_B",
         ifelse(x == 20L & y <= rare_spots, "low_abundance", "group_C"))))

# Four spatially contiguous domains match four expression programs. The fourth
# The default domain is a 9-spot spatial column (4.5%), strictly below the 5%
# evaluation threshold. Passing 8 creates a second case within the algorithm's
# protected-size limit. The first 10 spots in group_A are unrelated to either.
group_ids <- split(seq_len(n_spots), metadata$class)
marker_sets <- list(
  group_A = 1:50,
  group_B = 51:100,
  group_C = 101:150,
  low_abundance = 151:200
)
for (group in names(marker_sets)) {
  counts[marker_sets[[group]], group_ids[[group]]] <-
    counts[marker_sets[[group]], group_ids[[group]]] +
    matrix(rpois(length(marker_sets[[group]]) * length(group_ids[[group]]), lambda = 12L),
           nrow = length(marker_sets[[group]]))
}

dir.create(dirname(args[[1L]]), recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(args[[2L]]), recursive = TRUE, showWarnings = FALSE)
saveRDS(counts, args[[1L]])
utils::write.csv(metadata, args[[2L]], row.names = FALSE)
cat("Wrote", args[[1L]], "and", args[[2L]], "\n")
