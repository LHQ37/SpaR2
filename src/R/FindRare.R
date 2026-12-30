#'
#' @title Identify rare cell populations in single cell genomic data and cell-segmented spatial data.
#'
#' @description RareQ identifies rare cell types via mutual connectivity (Q)-based network propagation.
#'
#' @usage FindRare(
#'   sc_object,
#'   assay = "RNA",
#'   k = 6,
#'   Q_cut = 0.6,
#'   ratio = 0.2,
#'   max_iter = 100
#' )
#'
#' @param sc_object A Seurat object containing assays, reductions, metadata, and precomputed neighbors.
#' @param assay Name of the assay used for rare-cell identification. Default is `"RNA"`.
#' @param k Number of nearest neighbors used to compute Q values. Must be at least 2 and no larger than the neighbor graph width from `FindNeighbors`.
#' @param Q_cut Q-value threshold used when evaluating whether low-connectivity groups should be merged. Must be between 0 and 1.
#' @param ratio Threshold for merging clusters based on neighbor-link ratios. Must be between 0 and 1.
#' @param max_iter Maximum number of propagation iterations before stopping when convergence is not reached.
#' @return Cluster assignments of cells including major and rare cell types.
#' @export
#' @examples
#' ## Starts from counts
#' library(RareQ)
#' library(Seurat)
#'
#' ## Data prepocessing
#' sc_object <- CreateSeuratObject(count=counts, project = "sc_object", min.cells = 3)
#' sc_object$percent.mt <- PercentageFeatureSet(sc_object, pattern = "^MT-")
#' sc_object <- subset(sc_object, percent.mt<20)
#' sc_object <- NormalizeData(sc_object)
#' sc_object <- FindVariableFeatures(sc_object, nfeatures=2000)
#' sc_object <- ScaleData(sc_object, do.center = T)
#' sc_object <- RunPCA(sc_object, npcs=50)
#' sc_object <- FindNeighbors(object = sc_object,
#'                            k.param = 20,
#'                            compute.SNN = F,
#'                            prune.SNN = 0,
#'                            reduction = "pca",
#'                            dims = 1:50,
#'                            force.recalc = F, return.neighbor = T)
#' ## Find rare cell types
#' clusters <- FindRare(sc_object)
#'

.find_rare_from_components <- function(knn.matrix, knn.dist, cell.cpt, k = 6, Q_cut = 0.6, ratio = 0.2, max_iter = 100) {
  if(!is.numeric(k) || length(k) != 1 || is.na(k) || k < 2){
    stop("`k` must be a single numeric value >= 2.")
  }
  if(!is.numeric(Q_cut) || length(Q_cut) != 1 || is.na(Q_cut) || Q_cut < 0 || Q_cut > 1){
    stop("`Q_cut` must be a single numeric value between 0 and 1.")
  }
  if(!is.numeric(ratio) || length(ratio) != 1 || is.na(ratio) || ratio < 0 || ratio > 1){
    stop("`ratio` must be a single numeric value between 0 and 1.")
  }
  if(!is.numeric(max_iter) || length(max_iter) != 1 || is.na(max_iter) || max_iter < 1){
    stop("`max_iter` must be a single numeric value >= 1.")
  }

  k <- as.integer(k)
  max_iter <- as.integer(max_iter)
  k.param = dim(knn.matrix)[2]
  if(k > k.param){
    stop(paste0("`k` (", k, ") cannot be larger than the available neighbors from FindNeighbors (", k.param, ")."))
  }
  N = dim(knn.matrix)[1]
  small_cluster_threshold <- N * 0.01
  medium_cluster_threshold <- N * 0.03
  finite.cpt <- cell.cpt[is.finite(cell.cpt)]
  protected_score_cut <- if(length(finite.cpt) > 0) {
    as.numeric(stats::quantile(finite.cpt, 0.75, names = FALSE, type = 8))
  } else {
    Q_cut
  }
  protected_min_size <- 3
  protected_max_size <- max(8, ceiling(medium_cluster_threshold))
  protected_connectivity_cut <- 0.5

  is_protected_cluster <- function(id, connectivity = NULL) {
    id <- id[!is.na(id)]
    len <- length(id)
    if(len < protected_min_size || len > protected_max_size){
      return(FALSE)
    }
    score <- cell.cpt[id]
    score <- score[is.finite(score)]
    if(length(score) == 0){
      return(FALSE)
    }
    if(is.null(connectivity)){
      connectivity <- .get.compact(knn.matrix = knn.matrix, id = id, k.param = k.param)
    }
    if(is.na(connectivity)){
      return(FALSE)
    }
    stats::median(score) >= protected_score_cut &&
      mean(score >= protected_score_cut) >= 0.5 &&
      connectivity >= protected_connectivity_cut
  }

  filter_protected_bad_clusters <- function(bad.cluster, cluster.assign, cluster.connectivity) {
    if(length(bad.cluster) == 0){
      return(bad.cluster)
    }
    keep <- vapply(bad.cluster, function(cl){
      ids <- which(cluster.assign == cl)
      !is_protected_cluster(ids, cluster.connectivity[[as.character(cl)]])
    }, logical(1))
    bad.cluster[keep]
  }

  clu0 <- 1:N
  change = T
  iter = 0
  while(change){
    clu <- apply(knn.matrix[,1:k, drop = FALSE],1,function(x){
      cpt.x <- cell.cpt[x]
      return(clu0[min(x[which(cpt.x == max(cpt.x))])])
    })
    iter = iter + 1
    if(all(clu==clu0) | iter > max_iter){change = F}
    clu0 = clu
  }
  knn.vote <- function(cluster){
    change = T
    cluster0 <- c(cluster)
    iter = 0
    while(change){
      cluster.adj <- knn_vote(V=cluster0, M=knn.matrix[,1:k, drop = FALSE], steps = 1)
      iter = iter + 1
      if(all(cluster0 == cluster.adj) | iter > max_iter){change = F}
      cluster0 = cluster.adj
    }
    return(cluster0)
  }
  cluster0 <- knn.vote(clu0)
  cluster.connectivity <- tapply(1:N, cluster0, function(x){.get.compact(knn.matrix = knn.matrix, x, k.param=k.param)})
  cluster.count <- table(cluster0)
  bad.communities <- names(cluster.connectivity)[cluster.connectivity < 0.5 | (cluster.count < 5)]
  good.cl <- setdiff(names(cluster.connectivity), c(bad.communities))
  good.id <- which(cluster0 %in% good.cl)
  change = T
  iter = 0
  while(change){
    cluster.adj <- knn_vote(V=cluster0, M=knn.matrix[, , drop = FALSE], steps = 1)
    cluster0.old <- cluster0
    cluster0 <- ifelse(1:N %in% good.id, cluster0, cluster.adj)
    iter = iter + 1
    if(all(cluster0 == cluster0.old) | iter > max_iter * 2){change=F}
  }
  cell.count <- table(knn.matrix)
  cluster.edge <- tapply(1:N, cluster0, function(x){
    len <- min(c(k.param, length(x)))
    return(sum(cell.count[(x)])/(length(x) * len))
  })
  cluster.connectivity <- tapply(1:N, cluster0, function(x){.get.compact(knn.matrix = knn.matrix, x, k.param=k.param)})
  cluster.count <- table(cluster0)
  bad.cluster <- as.integer(names(cluster.edge)[cluster.edge >= 2 | cluster.connectivity < 1 | cluster.count < 8])
  bad.cluster <- filter_protected_bad_clusters(bad.cluster, cluster0, cluster.connectivity)
  if(length(bad.cluster)==0){
    cluster.good <- (cluster0)
  }else{
    combine = T
    while(combine){
      bad.cluster.old = bad.cluster
      cluster.id <- tapply(1:N, cluster0, function(x){x})
      new.cluster <- unlist(lapply(bad.cluster, function(x){
        id.x = cluster.id[[as.character(x)]]
        len = length(id.x)
        neib.id <- c(knn.matrix[id.x,1:min(c(len, k.param)), drop = FALSE])
        neib.cell <- unique(neib.id)
        cluster.neib.count = table(cluster0[neib.id])
        cl.oth <- names(cluster.neib.count)[names(cluster.neib.count) != as.character(x)]
        if(length(cl.oth)>0){
          cand.cl <- (cl.oth)[which.max(cluster.neib.count[cl.oth])]
          if (length(cand.cl) == 0 || is.na(cand.cl) || !cand.cl %in% names(cluster.id)) {
            return(x)
          }
          self.edge <- cluster.edge[[as.character(x)]]
          cand.connectivity = cluster.connectivity[[cand.cl]]
          self.connectivity = cluster.connectivity[[as.character(x)]]
          comb.connectivity = .get.compact(knn.matrix = knn.matrix, c(cluster.id[[cand.cl]], id.x), k.param=k.param)
          neib.cluster.id <- cluster.id[[cand.cl]]
          neib.cell.cand <- neib.cell[cluster0[neib.cell] == as.integer(cand.cl)]
          if(is.na(self.connectivity) | is.na(self.edge)){
            return(as.integer(cand.cl))
          }
          if((self.connectivity < 0.6 & mean(cell.cpt[id.x] < Q_cut)) | self.edge >= 2){
            return(as.integer(cand.cl))
          }else if(self.connectivity < 0.65 & (comb.connectivity - cand.connectivity >= 0.01) & (comb.connectivity - self.connectivity >= 0.01) & mean(cell.cpt[id.x] < Q_cut)){
            return(as.integer(cand.cl))
          }else if((comb.connectivity - cand.connectivity >= 0.05) & (comb.connectivity - self.connectivity >= 0.05) & mean(cell.cpt[id.x] < Q_cut)){
            return(as.integer(cand.cl))
          }else{
            if(len < 8){
              delta.dist <- (apply(knn.dist[id.x,,drop=F],1,diff))
              if (is.null(dim(delta.dist))) {
                delta.dist <- matrix(delta.dist, nrow = 1)
              }
              ord.delta.dist <- apply(delta.dist, 2, function(y){order(y, decreasing = T)[min(2, length(y))]})
              if(sum(ord.delta.dist == len) == len & self.edge < 1.1){
                return(x)
              }else{
                return(as.integer(cand.cl))
              }
            }else if(len <= small_cluster_threshold){
              if(comb.connectivity > cand.connectivity &
                 comb.connectivity > self.connectivity &
                 cluster.count[[cand.cl]] <= small_cluster_threshold &
                 cluster.neib.count[cand.cl]/cluster.neib.count[as.character(x)] >= ratio ){
                return(as.integer(cand.cl))
              }else if(comb.connectivity > cand.connectivity &
                       comb.connectivity > self.connectivity &
                       cluster.count[[cand.cl]] > small_cluster_threshold &
                       cluster.neib.count[cand.cl]/cluster.neib.count[as.character(x)] >= min(c(ratio + 0.1, 1)) & mean(cell.cpt[id.x]) < Q_cut){
                return(as.integer(cand.cl))
              }else{
                return(x)
              }
            }else if(len > small_cluster_threshold & len <= medium_cluster_threshold){
              if(self.connectivity < 0.8 &
                 comb.connectivity > cand.connectivity &
                 comb.connectivity > self.connectivity &
                 mean(cell.cpt[id.x]) < Q_cut){
                return(as.integer(cand.cl))
              }else if(comb.connectivity > cand.connectivity &
                       comb.connectivity > self.connectivity &
                       cluster.count[[cand.cl]] > small_cluster_threshold &
                       cluster.neib.count[cand.cl]/cluster.neib.count[as.character(x)] >= ratio &
                       mean(cell.cpt[id.x]) < Q_cut){
                return(as.integer(cand.cl))
              }else{
                return(x)
              }
            }else{
              if(self.connectivity < 0.85 &
                 comb.connectivity > cand.connectivity &
                 comb.connectivity > self.connectivity &
                 cluster.neib.count[cand.cl]/cluster.neib.count[as.character(x)] >= ratio){
                return(as.integer(cand.cl))
              }else if(comb.connectivity > cand.connectivity &
                       comb.connectivity > self.connectivity &
                       cluster.count[[cand.cl]] > small_cluster_threshold &
                       cluster.neib.count[cand.cl]/cluster.neib.count[as.character(x)] >= ratio){
                return(as.integer(cand.cl))
              } else{
                return(x)
              }
            }
          }
        }else{
          if(len < 8){
            delta.dist <- (apply(knn.dist[id.x,,drop=F],1,diff))
            if (is.null(dim(delta.dist))) {
              delta.dist <- matrix(delta.dist, nrow = 1)
            }
            cluster.neib.count = table(cluster0[c(knn.matrix[id.x,1:(len + 1), drop = FALSE])])
            cl.oth <- names(cluster.neib.count)[names(cluster.neib.count) != as.character(x)]
            cand.cl <- (cl.oth)[which.max(cluster.neib.count[cl.oth])]
            if (length(cand.cl) == 0 || is.na(cand.cl) || !cand.cl %in% names(cluster.id)) {
              return(x)
            }
            ord.delta.dist <- apply(delta.dist, 2, function(y){order(y, decreasing = T)[min(2, length(y))]})
            if(sum(ord.delta.dist == len) == len &
               .get.compact(knn.matrix = knn.matrix, cluster.id[[cand.cl]], k.param=k.param) >= .get.compact(knn.matrix = knn.matrix, c(cluster.id[[cand.cl]], id.x), k.param=k.param)){
              return(x)
            }else{
              return(as.integer((cl.oth)[which.max(cluster.neib.count[cl.oth])]))
            }
          }else{
            return(x)
          }
        }
      }))
      cluster0.new = cluster0
      for(m in 1:length(bad.cluster)){
        bad.cl = bad.cluster[m]
        new.cl = new.cluster[m]
        if(new.cl %in% bad.cluster){
          paired_idx <- which(bad.cluster == new.cl)
          if(length(paired_idx) > 0 && length(new.cluster[paired_idx]) > 0 && new.cluster[paired_idx][1] == bad.cl){
            cluster0.new[cluster.id[[as.character(bad.cl)]]] = min(c(bad.cl, new.cl))
          }else{
            cluster0.new[cluster.id[[as.character(bad.cl)]]] = new.cl
          }
        }else{
          cluster0.new[cluster.id[[as.character(bad.cl)]]] = new.cl
        }
      }
      cluster0 = cluster0.new
      cluster.edge <- tapply(1:N, cluster0, function(x){
        len <- min(c(k.param, length(x)))
        return(sum(cell.count[(x)])/(length(x) * len))
      })
      cluster.count <- table(cluster0)
      cluster.connectivity <- tapply(1:N, cluster0, function(x){.get.compact(knn.matrix = knn.matrix, x, k.param=k.param)})
      bad.cluster <- as.integer(names(cluster.edge)[cluster.edge >= 2 | cluster.connectivity < 1 | cluster.count < 8])
      bad.cluster <- filter_protected_bad_clusters(bad.cluster, cluster0, cluster.connectivity)
      if(length(bad.cluster)==0 | setequal(bad.cluster, bad.cluster.old)) combine = F
    }
    cluster.good <- (cluster0)
  }
  cluster.id <- tapply(1:N, cluster.good, function(x){x})
  cluster.good.temp <- cluster.good
  cluster.connectivity <- tapply(1:N, cluster.good, function(x){.get.compact(knn.matrix = knn.matrix, x, k.param=k.param)})
  refined.cl <- (sapply(cluster.id, function(x){
    len <- length(x)
    x.cl = cluster.good[x[1]]
    if(len >= small_cluster_threshold){
      return(x.cl)
    }else{
      self.connectivity = cluster.connectivity[[as.character(x.cl)]]
      if(is_protected_cluster(x, self.connectivity)){
        return(x.cl)
      }
      neib.id <- c(knn.matrix[x,1:min(c(len, k.param)), drop = FALSE])
      neib.cell <- unique(neib.id)
      cluster.neib.count = table(cluster.good[neib.id])
      cluster.cell.count = table(cluster.good[neib.cell])
      ratio <- cluster.neib.count/cluster.cell.count
      cl.oth <- names(ratio)[names(ratio) != as.character(x.cl)]
      if(length(cl.oth) > 0){
        cand.cl <- (cl.oth)[which.max(ratio[cl.oth])]
        if (length(cand.cl) == 0 || is.na(cand.cl) || !cand.cl %in% names(cluster.id)) {
          return(x.cl)
        }
        cand.connectivity = cluster.connectivity[[cand.cl]]
        comb.connectivity = .get.compact(knn.matrix = knn.matrix, c(cluster.id[[cand.cl]], x), k.param=k.param)
        neib.cell.cand <- neib.cell[cluster.good[neib.cell] == as.integer(cand.cl)]
        neib.cluster.id <- cluster.id[[cand.cl]]
        if(ratio[as.character(x.cl)] * 0.4 <= ratio[cand.cl] &
           comb.connectivity > self.connectivity & comb.connectivity > cand.connectivity & mean(cell.cpt[neib.cell.cand])>=0.5){
          if(.get.compact(knn.matrix = knn.matrix, union(x, neib.cell.cand), k.param=k.param) > .get.compact(knn.matrix = knn.matrix, c(x), k.param=k.param) &
             .get.compact(knn.matrix = knn.matrix, setdiff(neib.cluster.id, neib.cell.cand), k.param=k.param) > .get.compact(knn.matrix = knn.matrix, neib.cluster.id, k.param=k.param)){
            return(c(x.cl, neib.cell.cand))
          }else{
            return(as.integer(cand.cl))
          }
        }else{
          return(x.cl)
        }
      }else{
        return(x.cl)
      }
    }
  }))
  cluster.good.new = cluster.good.temp
  cluster.id <- tapply(1:N, cluster.good.temp, function(x){x})
  for(cl in names(cluster.id)){
    init.cl = as.integer(cl)
    new.cl = refined.cl[[cl]]
    if(length(new.cl)==1){
      if(init.cl!=new.cl){
        cluster.good.new[cluster.id[[as.character(init.cl)]]] = new.cl
      }
    }else{
      cluster.good.new[new.cl[2:length(new.cl)]] <- new.cl[1]
    }
  }
  return(cluster.good.new)
}

FindRare <- function(sc_object, assay='RNA', k=6, Q_cut=0.6, ratio=0.2, max_iter=100){
  knn_info <- .get_knn_from_seurat(sc_object, assay = assay)
  knn.matrix <- knn_info$knn
  knn.dist <- knn_info$dist
  cell.cpt <- .compute_q_from_knn(knn.matrix = knn.matrix, k = k, k.param = ncol(knn.matrix))
  .find_rare_from_components(
    knn.matrix = knn.matrix,
    knn.dist = knn.dist,
    cell.cpt = cell.cpt,
    k = k,
    Q_cut = Q_cut,
    ratio = ratio,
    max_iter = max_iter
  )
}
