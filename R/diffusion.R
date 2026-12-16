# Diffusion metrics. All of them return a closeness matrix, which
# .nm_log_minmax then turns into a distance.

.nm_strength <- function(graph, weighted) {
  if (weighted) igraph::strength(graph) else igraph::degree(graph)
}

# Largest eigenvalues and eigenvectors, by Lanczos iteration on the sparse
# matrix. Uses the ARPACK that igraph already ships, so no new dependency.
.nm_top_eigen <- function(csr, weighted, n_eigen) {
  n <- csr$n
  nev <- min(as.integer(n_eigen), n - 2L)
  if (nev < 1L)
    stop("The network is too small for the spectral expansion: use ",
         "`metric = \"communicability_normalized\"`.", call. = FALSE)
  ncv <- min(n, max(2L * nev + 2L, 20L))
  mult <- function(x, extra) .nm_spmv(csr$p, csr$i, csr$x, x, weighted)
  r <- igraph::arpack(mult, sym = TRUE,
                      options = list(n = n, nev = nev, ncv = ncv,
                                     which = "LA", maxiter = 5000L))
  vecs <- r$vectors
  if (is.null(dim(vecs))) vecs <- matrix(vecs, ncol = 1L)
  ord <- order(r$values, decreasing = TRUE)
  list(values = as.numeric(r$values)[ord], vectors = vecs[, ord, drop = FALSE])
}

# Communicability of Estrada and Hatano (2008): exp(A).
#
# NetMedPy obtains it through a dense matrix exponential, which for 18,600
# nodes would need 2.6 GB and some 6e12 operations. Here the spectral expansion
# is used instead, exact to machine tolerance, because exp(lambda_k - lambda_1)
# decays very fast.
#
# A small network is diagonalised in full, because with little separation
# between eigenvalues all of them are needed and ARPACK cannot return them all.
# Above `dense_max` only the largest ones are computed.
.nm_dense <- function(csr, weighted) {
  n <- csr$n
  a <- matrix(0, n, n)
  from <- rep(seq_len(n), diff(csr$p))
  a[cbind(from, csr$i + 1L)] <- if (weighted) csr$x else 1
  a
}

.nm_communicability <- function(csr, weighted, n_eigen, dense_max, threads) {
  if (csr$n <= dense_max) {
    e <- eigen(.nm_dense(csr, weighted), symmetric = TRUE)
    e <- list(values = e$values, vectors = e$vectors)
    complete <- TRUE
  } else {
    e <- .nm_top_eigen(csr, weighted, n_eigen)
    complete <- FALSE
  }
  wts <- exp(e$values - e$values[1])
  k <- max(which(wts > .Machine$double.eps), 1L)
  if (k == 1L)
    warning("On this network exp(A) is numerically of rank 1: the second term ",
            "weighs ", format(wts[min(2L, length(wts))], digits = 2),
            " against the first, below the precision of a double. The measure ",
            "then reduces to a product of eigenvector centralities and carries ",
            "no information about the paths between each pair of nodes. ",
            "Consider `metric = \"communicability_normalized\"`.", call. = FALSE)
  if (!complete && k == length(wts))
    warning("All ", k, " computed eigenvalues contribute above machine ",
            "precision, so the expansion is truncated: raise `n_eigen`.",
            call. = FALSE)
  list(ptr = .nm_comm_spectral(e$vectors[, seq_len(k), drop = FALSE],
                               wts[seq_len(k)], threads),
       n_eigen_used = k, n_eigen_available = length(wts),
       exact = complete || k < length(wts), eigenvalues = e$values)
}
