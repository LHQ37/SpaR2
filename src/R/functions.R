#'
#' @title Create a pseudo-Seurat object to accommodate emerging data modalities in rare cell identification.
#'
#' @description Use provided low-dimensional embeddings processed from any single cell data.
#'
#' @usage CreateObject(
#'   embed.matrix,
#'   assay.name='RNA',
#'   dims = NULL
#' )
#'
#' @param embed.matrix Low-dimensional cell embeddings like PCA, SVD ....
#' @param assay.name The default assay name used when creating the pseudo-Seurat object.
#' @param dims Dimensions used in finding nearest neighbors. Such as 1:50, 2:30,...
#' @param k.param The number of neighbors to be identified.
#' @return pseudo-Seurat object that can be used by FindRare to infer rare cell populations.
#' @export
#' @examples
#'
CreateObject <- function(embed.matrix, assay.name='RNA', dims=NULL, k.param=20){
  shape = dim(embed.matrix)

  N = max(shape)  # Assume the cells are much larger than the reduced-dimension
  p = min(shape)

  if(shape[1] > shape[2]){
    embeddings = embed.matrix
  }else{
    embeddings = t(embed.matrix)
  }
  if(is.null(dimnames(embeddings)[[1]])){
    cell.id <- paste0('cell', 1:N)
  }else{
    cell.id <- dimnames(embeddings)[[1]]
  }
  count <- matrix(rbinom(N * p, size=50, prob=0.1), ncol=N, nrow=p)
  dimnames(count) <- list(paste0('feature', 1:p), cell.id)

  reduction.key <- "PC_"
  rownames(x = embeddings) <- dimnames(embeddings)[[1]]
  colnames(x = embeddings) <- paste0(reduction.key, 1:dim(embeddings)[2])
  reduction.data <- SeuratObject::CreateDimReducObject(
    embeddings = embeddings,
    #loadings = NULL,
    assay = assay.name,
    stdev = 0,
    key = 'PC_',
    #misc = 0
  )

  sc_object <- CreateSeuratObject(count=count, project = "sc_object", min.cells = 1)
  sc_object[['pca']] <- reduction.data
  if(is.null(dims)){
    sc_object <- FindNeighbors(sc_object, reduction = 'pca', dims=1:p, k.param = k.param, return.neighbor = T)
  }else{
    sc_object <- FindNeighbors(sc_object, reduction = 'pca', dims=dims, k.param = k.param, return.neighbor = T)
  }
  return(sc_object)
}


.prepare_spatial_coords <- function(spatial_coords, cell_names = NULL) {
  coords <- as.matrix(spatial_coords)
  if (!is.numeric(coords)) {
    stop("`spatial_coords` must be numeric.")
  }
  if (ncol(coords) < 2) {
    stop("`spatial_coords` must contain at least two coordinate columns.")
  }
  if (nrow(coords) < 2) {
    stop("`spatial_coords` must contain at least two spots.")
  }

  if (!is.null(cell_names)) {
    if (nrow(coords) != length(cell_names)) {
      stop("`spatial_coords` must contain the same number of rows as spots in `sc_object`.")
    }
    if (is.null(rownames(coords))) {
      stop("`spatial_coords` must have row names matching spot barcodes.")
    }
    if (!setequal(rownames(coords), cell_names)) {
      stop("Row names of `spatial_coords` must match spot barcodes in `sc_object`.")
    }
    coords <- coords[cell_names, , drop = FALSE]
  }

  coords
}

.build_spatial_knn <- function(coords, k) {
  if (!is.numeric(k) || length(k) != 1 || is.na(k) || k < 2) {
    stop("`k` must be a single numeric value >= 2.")
  }

  n <- nrow(coords)
  k <- as.integer(min(k, n - 1))
  dist_matrix <- as.matrix(stats::dist(coords, method = "euclidean"))
  diag(dist_matrix) <- Inf
  spatial_knn <- t(apply(dist_matrix, 1, function(x) order(x)[1:k]))
  storage.mode(spatial_knn) <- "integer"

  list(
    dist_matrix = dist_matrix,
    knn = spatial_knn,
    k = k
  )
}


.get_knn_from_seurat <- function(sc_object, assay = 'RNA') {
  assay.all <- Seurat::Assays(sc_object)
  if(!assay %in% assay.all){
    stop(paste0("The ", assay," assay does not exist. Please choose from ", assay.all))
  }
  nn.slot <- paste0(assay,'.nn')
  if(!nn.slot %in% names(sc_object@neighbors)){
    stop(paste0("The ", nn.slot," slot does not exist. Please run FindNeighbors with return.neighbor = TRUE"))
  }
  list(
    knn = sc_object@neighbors[[nn.slot]]@nn.idx,
    dist = sc_object@neighbors[[nn.slot]]@nn.dist
  )
}

.compute_q_from_knn <- function(knn.matrix, k = 6, k.param = ncol(knn.matrix)) {
  if(!is.numeric(k) || length(k) != 1 || is.na(k) || k < 2){
    stop("`k` must be a single numeric value >= 2.")
  }
  k <- as.integer(min(k, ncol(knn.matrix)))
  apply(knn.matrix[, 1:k, drop = FALSE], 1, function(x) {
    .get.compact(knn.matrix = knn.matrix, id = x, k.param = k.param)
  })
}







#'
#' @title Compute the Q values for each cell.
#'
#' @description Compute the Q values for each cell.
#'
#' @usage ComputeQ(
#'   sc_object,
#'   assay='RNA',
#'   k=6,
#' )
#'
#' @param sc_object A seurat object containing assays, reduction, meta data etc.
#' @param assay The default assay name used when creating the pseudo-Seurat object.
#' @param k The size of neighborhood. Default is 6.
#' @return A vector of Q values of all cells.
#' @export
#' @examples
#'
ComputeQ <- function(sc_object, assay='RNA', k=6){
  assay.all <- Seurat::Assays(sc_object)
  if(!assay %in% assay.all){
    stop(paste0("The ", assay," assay does not exist. Please choose from ", assay.all))
  }
  nn.slot <- paste0(assay,'.nn')
  if(!nn.slot %in% names(sc_object@neighbors)){
    stop(paste0("The ", nn.slot," slot does not exist. Please run FindNeighbors with return.neighbor = TRUE"))
  }
  knn.matrix <- sc_object@neighbors[[nn.slot]]@nn.idx
  k.param = dim(knn.matrix)[2]
  cell.cpt <- apply(knn.matrix[,1:k],1,function(x){.get.compact(knn.matrix = knn.matrix, x, k.param=k.param)})
  return(cell.cpt)
}


#' @title Compute the spatial S values for each spot.
#'
#' @description Compute an S value for each spot using a spatial kNN graph built from x/y coordinates.
#'
#' @usage ComputeS(
#'   spatial_coords,
#'   k = 6
#' )
#'
#' @param spatial_coords A numeric matrix or data frame with spots in rows and spatial coordinates in columns.
#' @param k The size of the spatial neighborhood. Default is 6.
#' @return A vector of spatial S values for all spots.
#' @export
#' @examples
#'
ComputeS <- function(spatial_coords, k = 6){
  coords <- .prepare_spatial_coords(spatial_coords)
  spatial_graph <- .build_spatial_knn(coords, k = k)
  spatial_knn <- spatial_graph$knn
  k <- spatial_graph$k

  s_values <- apply(
    spatial_knn,
    1,
    function(x){.get.compact(knn.matrix = spatial_knn, id = x, k.param = k)}
  )
  names(s_values) <- rownames(coords)
  return(s_values)
}


#'
