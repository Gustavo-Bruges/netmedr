#' Number of threads netmedr uses
#'
#' Returns the value of the `netmedr.threads` option. The default is 2, the most
#' the CRAN checks allow. On your own machine it is worth raising it with
#' `options(netmedr.threads = parallel::detectCores())`.
#'
#' @return An integer: the number of threads.
#' @examples
#' nm_threads()
#' @export
nm_threads <- function() {
  as.integer(getOption("netmedr.threads", 2L))
}

#' Check whether netmedr was compiled with OpenMP
#'
#' Without OpenMP the package still works, but always on a single thread.
#'
#' @return `TRUE` when OpenMP support is present.
#' @examples
#' nm_has_openmp()
#' @export
nm_has_openmp <- function() .nm_has_openmp()

# Converts an igraph graph to CSR format with 0-based indices. Built from the
# edge list, so as not to depend on sparse matrix classes.
.nm_csr <- function(graph, weighted = FALSE) {
  if (!inherits(graph, "igraph")) stop("`graph` must be an igraph object.", call. = FALSE)
  n <- igraph::vcount(graph)
  if (n == 0L) stop("The graph has no nodes.", call. = FALSE)
  w <- NULL
  if (weighted) {
    if (!"weight" %in% igraph::edge_attr_names(graph))
      stop("`weighted = TRUE` requires an edge attribute named 'weight'.", call. = FALSE)
    w <- igraph::E(graph)$weight
    if (anyNA(w) || any(w <= 0))
      stop("Weights must be positive and free of NA. They are read as distances: the smaller the weight, the closer the nodes.", call. = FALSE)
  }
  el <- igraph::as_edgelist(graph, names = FALSE)
  if (nrow(el) == 0L) {
    return(list(p = integer(n + 1L), i = integer(0), x = numeric(0),
                n = as.integer(n), names = .nm_names(graph)))
  }
  if (igraph::is_directed(graph)) {
    from <- el[, 1L]; to <- el[, 2L]
  } else {
    from <- c(el[, 1L], el[, 2L]); to <- c(el[, 2L], el[, 1L])
    if (weighted) w <- c(w, w)
  }
  ord <- order(from)
  from <- from[ord]; to <- to[ord]
  if (weighted) w <- w[ord]
  list(p = as.integer(c(0L, cumsum(tabulate(from, nbins = n)))),
       i = as.integer(to - 1L),
       x = if (weighted) as.numeric(w) else numeric(0),
       n = as.integer(n), names = .nm_names(graph))
}

.nm_names <- function(graph) {
  nm <- igraph::vertex_attr(graph, "name")
  if (is.null(nm)) as.character(seq_len(igraph::vcount(graph))) else as.character(nm)
}

#' All-pairs distance matrix
#'
#' Computes the distances between every pair of nodes in one pass and holds them
#' in memory as 4-byte `float`s. The proximity, separation and screening
#' functions reuse that matrix in every null-model iteration, which is what
#' makes large-scale screening feasible.
#'
#' The object returned is a pointer into C++ memory: **it does not survive the
#' end of the R session, nor `save()`**. To keep it across sessions use
#' [nm_write_distances()] and [nm_read_distances()].
#'
#' Memory use is `4 * n^2` bytes: about 1.4 GB for 18,600 nodes.
#'
#' @section Metrics:
#' \describe{
#'   \item{`shortest_path`}{Number of hops, or sum of weights when
#'     `weighted = TRUE`. The classical network medicine metric.}
#'   \item{`random_walk`}{Random walk with restart: the row of each node is the
#'     probability mass the others receive when the walk always restarts there.
#'     It accounts for there being many paths, not just the shortest one.}
#'   \item{`biased_random_walk`}{As above, but divided by the degree of the
#'     destination node, which penalises highly connected nodes.}
#'   \item{`communicability`}{`exp(A)`, after Estrada and Hatano (2008), which
#'     weighs paths of length k by `1/k!`. **It degenerates on large
#'     networks**: see the next section.}
#'   \item{`communicability_normalized`}{`exp(D^-1/2 A D^-1/2)`. Its spectral
#'     radius is 1, so every eigenvalue contributes and the measure keeps
#'     information about the pairs of nodes.}
#' }
#' The last three produce a closeness, turned into a distance by
#' `1 - (log C - min log C) / (max log C - min log C)`, the same transformation
#' NetMedPy uses, so that the result always falls in `[0, 1]`.
#'
#' @section Degeneracy of communicability:
#' `exp(A)` grows as `exp(lambda_1)`, and the following terms weigh
#' `exp(lambda_k - lambda_1)`. In an interactome with highly connected nodes
#' that difference is enormous: in the 18,642-node one from the NetMedPy paper,
#' `lambda_1 = 131.3` and `lambda_2 = 92.7`, so the second term weighs `2e-17`,
#' below the precision of a `double`. The matrix is then of rank 1 and the
#' measure reduces to a product of eigenvector centralities: two nodes come out
#' close because both are central, even with no short path between them. The
#' function warns when this happens.
#'
#' @param graph An igraph graph.
#' @param metric Distance metric; see the Metrics section.
#' @param weighted If `TRUE`, uses the `weight` edge attribute. In
#'   `shortest_path` the weight is a distance, so a smaller value means closer;
#'   in the diffusion metrics it is an affinity, so it means the opposite.
#'   Check which of the two your weights measure before turning this on.
#' @param restart Restart probability of the random walk, between 0 and 1.
#' @param tol Stopping tolerance of the iterative methods.
#' @param max_iter Maximum iterations of the random walk.
#' @param max_terms Maximum terms of the normalized communicability series.
#' @param n_eigen Eigenvalues computed for the spectral expansion of
#'   communicability, when the network is larger than `dense_max` nodes.
#' @param dense_max Up to this number of nodes, communicability is obtained by
#'   diagonalising the whole matrix, which keeps it exact even when the
#'   eigenvalues lie close together. Above it, only the `n_eigen` largest ones
#'   are computed.
#' @param threads Number of threads. See [nm_threads()].
#'
#' @return An object of class `nm_dist`.
#' @references
#' Estrada E, Hatano N (2008). Communicability in complex networks.
#'   \emph{Physical Review E} 77:036111. \doi{10.1103/PhysRevE.77.036111}
#'
#' Erten S, Bebek G, Ewing RM, Koyuturk M (2011). DADA: degree-aware algorithms
#'   for network-based disease gene prioritization. \emph{BioData Mining} 4:19.
#'   \doi{10.1186/1756-0381-4-19}
#' @examples
#' g <- igraph::make_ring(10)
#' igraph::V(g)$name <- LETTERS[1:10]
#' nm_distances(g, threads = 1)
#' nm_distances(g, "random_walk", threads = 1)
#' @seealso [nm_distances_from_matrix()] for metrics of your own.
#' @export
nm_distances <- function(graph,
                         metric = c("shortest_path", "random_walk",
                                    "biased_random_walk", "communicability",
                                    "communicability_normalized"),
                         weighted = FALSE, restart = 0.2, tol = 1e-8,
                         max_iter = 500L, max_terms = 100L, n_eigen = 8L,
                         dense_max = 1500L, threads = nm_threads()) {
  metric <- match.arg(metric)
  threads <- as.integer(threads)
  csr <- .nm_csr(graph, weighted)
  directed <- igraph::is_directed(graph)
  info <- list()

  if (metric == "shortest_path") {
    label <- if (weighted) "shortest_path_weighted" else "shortest_path"
    ptr <- .nm_apsp(csr$p, csr$i, csr$x, csr$n, weighted, directed, label, threads)
    return(structure(list(ptr = ptr, nodes = csr$names, n = csr$n,
                          metric = label, directed = directed, info = info),
                     class = "nm_dist"))
  }

  if (directed)
    stop("The diffusion metrics only accept undirected networks.", call. = FALSE)
  if (weighted)
    warning("In the diffusion metrics the weight is read as an affinity: a ",
            "larger value brings nodes closer, the opposite of `shortest_path`.",
            call. = FALSE)

  if (metric %in% c("random_walk", "biased_random_walk")) {
    r <- .nm_rwr(csr$p, csr$i, csr$x, csr$n, weighted, restart, tol,
                 as.integer(max_iter), threads)
    ptr <- r$ptr
    info$iterations <- r$iterations
    if (r$unconverged > 0)
      warning(r$unconverged, " of ", csr$n, " starting nodes did not reach the ",
              "tolerance in ", max_iter, " iterations. Raise `max_iter` or ",
              "loosen `tol`.", call. = FALSE)
    if (metric == "biased_random_walk")
      .nm_bias_rows(ptr, .nm_strength(graph, weighted), threads)
  } else if (metric == "communicability") {
    cm <- .nm_communicability(csr, weighted, n_eigen, dense_max, threads)
    ptr <- cm$ptr
    info$n_eigen_used <- cm$n_eigen_used
    info$n_eigen_available <- cm$n_eigen_available
    info$eigenvalues <- cm$eigenvalues
  } else {
    r <- .nm_comm_norm(csr$p, csr$i, csr$x, csr$n, weighted, tol,
                       as.integer(max_terms), threads)
    ptr <- r$ptr
    info$terms <- r$terms
  }

  norm <- .nm_log_minmax(ptr, threads)
  info$unreachable <- norm$unreachable
  if (norm$unreachable > 0)
    warning(format(norm$unreachable, big.mark = ","), " pairs received a ",
            "closeness of 0, either from lying in another component or from ",
            "underflow, and are assigned the maximum distance of 1.",
            call. = FALSE)
  .nm_set_metric(ptr, metric)
  structure(list(ptr = ptr, nodes = csr$names, n = csr$n, metric = metric,
                 directed = FALSE, info = info), class = "nm_dist")
}

#' Distance matrix from an arbitrary matrix
#'
#' Lets you use any metric computed outside the package (random walk,
#' communicability, diffusion, similarity of expression profiles). The matrix
#' must be square and carry row and column names that are equal and in the same
#' order; it is read as a distance, so a smaller value means closer.
#'
#' @param m Square matrix with `dimnames`.
#' @param metric Descriptive label stored in the object.
#'
#' @return An object of class `nm_dist`.
#' @examples
#' g <- igraph::make_ring(6)
#' igraph::V(g)$name <- LETTERS[1:6]
#' m <- igraph::distances(g)
#' d <- nm_distances_from_matrix(m, metric = "hops")
#' d
#' @export
nm_distances_from_matrix <- function(m, metric = "custom") {
  m <- as.matrix(m)
  if (nrow(m) != ncol(m)) stop("`m` must be square.", call. = FALSE)
  nm <- rownames(m)
  if (is.null(nm) || is.null(colnames(m)) || !identical(nm, colnames(m)))
    stop("`m` needs row and column names that are equal and in the same order.", call. = FALSE)
  if (any(m < 0, na.rm = TRUE)) stop("Distances cannot be negative.", call. = FALSE)
  m[is.na(m)] <- Inf
  n <- nrow(m)
  # Reuses the binary reader, so the building code is not duplicated.
  tmp <- tempfile(fileext = ".nmdist")
  on.exit(unlink(tmp), add = TRUE)
  con <- file(tmp, "wb")
  writeBin(charToRaw("NMDIST01"), con)
  writeBin(c(as.integer(n), 0L, nchar(metric, type = "bytes")), con, size = 4L)
  writeBin(charToRaw(metric), con)
  # Row i of the file = distances from node i, as in C++.
  writeBin(as.numeric(t(m)), con, size = 4L)
  close(con)
  ptr <- .nm_read(tmp)
  structure(list(ptr = ptr, nodes = nm, n = n, metric = metric,
                 directed = !isTRUE(all.equal(m, t(m), check.attributes = FALSE))),
            class = "nm_dist")
}

#' Save and restore a distance matrix
#'
#' An `nm_dist` object lives in C++ memory and is lost when R closes. These
#' functions write it to a binary file and read it back, so that the distances
#' are computed only once.
#'
#' @param dist An `nm_dist` object.
#' @param path File path.
#'
#' @return `nm_write_distances` returns `path` invisibly.
#'   `nm_read_distances` returns an `nm_dist` object.
#' @examples
#' g <- igraph::make_ring(8)
#' igraph::V(g)$name <- LETTERS[1:8]
#' d <- nm_distances(g, threads = 1)
#' f <- tempfile(fileext = ".nmdist")
#' nm_write_distances(d, f)
#' d2 <- nm_read_distances(f)
#' identical(as.matrix(d), as.matrix(d2))
#' unlink(f)
#' @export
nm_write_distances <- function(dist, path) {
  .nm_check_dist(dist)
  .nm_write(dist$ptr, path.expand(path))
  saveRDS(list(nodes = dist$nodes, metric = dist$metric, directed = dist$directed),
          paste0(path.expand(path), ".meta"))
  invisible(path)
}

#' @rdname nm_write_distances
#' @export
nm_read_distances <- function(path) {
  path <- path.expand(path)
  meta_file <- paste0(path, ".meta")
  if (!file.exists(meta_file))
    stop("The metadata file '", meta_file, "' is missing.", call. = FALSE)
  meta <- readRDS(meta_file)
  ptr <- .nm_read(path)
  info <- .nm_info(ptr)
  if (info$n != length(meta$nodes))
    stop("The file and its metadata do not agree.", call. = FALSE)
  structure(list(ptr = ptr, nodes = meta$nodes, n = info$n,
                 metric = meta$metric, directed = meta$directed),
            class = "nm_dist")
}

.nm_check_dist <- function(dist) {
  if (!inherits(dist, "nm_dist")) stop("`dist` must come from nm_distances().", call. = FALSE)
  if (!.nm_valid(dist$ptr))
    stop("The distance matrix is no longer valid: it is lost when R closes. ",
         "Recompute it with nm_distances() or load it with nm_read_distances().",
         call. = FALSE)
  invisible(TRUE)
}

#' @exportS3Method base::print
print.nm_dist <- function(x, ...) {
  cat("<nm_dist>", x$n, "nodes | metric:", x$metric,
      "|", if (x$directed) "directed" else "undirected", "\n")
  cat("memory:", format(structure(4 * x$n^2, class = "object_size"), units = "auto"), "\n")
  i <- x$info
  if (!is.null(i$iterations))
    cat("random walk iterations (worst node):", i$iterations, "\n")
  if (!is.null(i$terms)) cat("series terms (worst node):", i$terms, "\n")
  if (!is.null(i$n_eigen_used))
    cat("eigenvalues used:", i$n_eigen_used, "of",
        i$n_eigen_available, "computed\n")
  if (!is.null(i$unreachable) && i$unreachable > 0)
    cat("pairs at maximum distance:", format(i$unreachable, big.mark = ","), "\n")
  if (!.nm_valid(x$ptr)) cat("WARNING: invalid pointer (R session restarted).\n")
  invisible(x)
}

#' @exportS3Method base::dim
dim.nm_dist <- function(x) c(x$n, x$n)

#' Extract the distance matrix, whole or in parts
#'
#' @param x An `nm_dist` object.
#' @param ... Unused.
#' @param rows,cols Node names, to extract a submatrix only. With `NULL` the
#'   whole matrix is returned, which on a large network may exhaust memory: an R
#'   matrix is of type double, twice the size of the internal copy.
#' @return A numeric matrix with `dimnames`.
#' @examples
#' g <- igraph::make_ring(6)
#' igraph::V(g)$name <- LETTERS[1:6]
#' d <- nm_distances(g, threads = 1)
#' as.matrix(d, rows = c("A", "B"), cols = c("D", "E"))
#' @exportS3Method base::as.matrix
as.matrix.nm_dist <- function(x, ..., rows = NULL, cols = NULL) {
  .nm_check_dist(x)
  ri <- if (is.null(rows)) seq_len(x$n) else .nm_index(rows, x$nodes, "rows")
  ci <- if (is.null(cols)) seq_len(x$n) else .nm_index(cols, x$nodes, "cols")
  if (length(ri) * length(ci) > 5e7)
    stop("The requested submatrix has ", length(ri) * length(ci),
         " cells. Pass `rows` and `cols` to extract only a part.", call. = FALSE)
  m <- .nm_submatrix(x$ptr, as.integer(ri - 1L), as.integer(ci - 1L))
  dimnames(m) <- list(x$nodes[ri], x$nodes[ci])
  m
}

# Translates node names into 1-based indices, warning about the missing ones.
.nm_index <- function(nodes, universe, label = "nodes", warn = TRUE) {
  nodes <- unique(as.character(nodes))
  idx <- match(nodes, universe)
  missing <- nodes[is.na(idx)]
  if (length(missing) && warn)
    warning(length(missing), " of ", length(nodes), " nodes in `", label,
            "` are not in the network and are dropped: ",
            paste(utils::head(missing, 5), collapse = ", "),
            if (length(missing) > 5) ", ..." else "", call. = FALSE)
  idx <- idx[!is.na(idx)]
  if (!length(idx)) stop("No node of `", label, "` is in the network.", call. = FALSE)
  idx
}
