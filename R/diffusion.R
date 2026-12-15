# Metricas de difusion. Todas devuelven una matriz de cercania que
# .nm_log_minmax convierte despues en distancia.

.nm_strength <- function(graph, weighted) {
  if (weighted) igraph::strength(graph) else igraph::degree(graph)
}

# Autovalores y autovectores mayores, por iteracion de Lanczos sobre la matriz
# dispersa. Se usa el ARPACK que ya trae igraph, sin dependencias nuevas.
.nm_top_eigen <- function(csr, weighted, n_eigen) {
  n <- csr$n
  nev <- min(as.integer(n_eigen), n - 2L)
  if (nev < 1L)
    stop("La red es demasiado pequena para el desarrollo espectral: use ",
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

# Comunicabilidad de Estrada y Hatano (2008): exp(A).
#
# NetMedPy la obtiene con una exponencial de matriz densa, que para 18.600
# nodos necesitaria 2,6 GB y del orden de 6e12 operaciones. Aqui se usa el
# desarrollo espectral, exacto hasta la tolerancia de la maquina, porque
# exp(lambda_k - lambda_1) decae muy deprisa.
#
# Cuando la red es pequena se diagonaliza entera, porque con poca separacion
# entre autovalores hacen falta todos y ARPACK no puede devolverlos. Por encima
# de `dense_max` se calculan solo los mayores.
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
    warning("En esta red exp(A) es numericamente de rango 1: el segundo ",
            "termino pesa ", format(wts[min(2L, length(wts))], digits = 2),
            " frente al primero, por debajo de la precision de un double. ",
            "La medida se reduce entonces a un producto de centralidades de ",
            "autovector y no contiene informacion sobre los caminos entre ",
            "cada par de nodos. Considere ",
            "`metric = \"communicability_normalized\"`.", call. = FALSE)
  if (!complete && k == length(wts))
    warning("Los ", k, " autovalores calculados contribuyen todos por encima ",
            "de la precision de la maquina, de modo que el desarrollo queda ",
            "truncado: suba `n_eigen`.", call. = FALSE)
  list(ptr = .nm_comm_spectral(e$vectors[, seq_len(k), drop = FALSE],
                               wts[seq_len(k)], threads),
       n_eigen_used = k, n_eigen_available = length(wts),
       exact = complete || k < length(wts), eigenvalues = e$values)
}
