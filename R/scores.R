# Estadisticos comunes a proximidad, separacion y LCC.
.nm_stats <- function(observed, null, tail = c("lower", "upper"),
                      pseudocount = TRUE) {
  tail <- match.arg(tail)
  null <- as.numeric(null)
  finite <- null[is.finite(null)]
  mu <- mean(finite)
  sigma <- stats::sd(finite)
  z <- if (is.finite(sigma) && sigma > 0) (observed - mu) / sigma else NA_real_
  k <- if (pseudocount) 1L else 0L
  d <- if (pseudocount) 1L else 0L
  n <- length(finite)
  if (tail == "lower") {
    p_one <- (k + sum(finite <= observed)) / (n + d)
  } else {
    p_one <- (k + sum(finite >= observed)) / (n + d)
  }
  p_two <- (k + sum(abs(finite - mu) >= abs(observed - mu))) / (n + d)
  list(observed = observed, mu = mu, sigma = sigma, z = z,
       p_value = p_one, p_value_two_sided = p_two,
       n_iter = length(null), n_finite = n, null = null)
}

.nm_result <- function(stats, score, extra = list()) {
  structure(c(list(score = score), stats, extra), class = "nm_result")
}

#' @exportS3Method base::print
print.nm_result <- function(x, ...) {
  cat("<nm_result>", x$score, "\n")
  cat(sprintf("  observado = %.4f   nulo = %.4f +/- %.4f\n", x$observed, x$mu, x$sigma))
  cat(sprintf("  z = %.3f   p (una cola) = %.4g   p (dos colas) = %.4g   iteraciones = %d\n",
              x$z, x$p_value, x$p_value_two_sided, x$n_iter))
  if (!is.null(x$n_targets))
    cat(sprintf("  nodos: %d frente a %d\n", x$n_targets, x$n_sources))
  if (!is.null(x$n_overlap) && x$n_overlap > 0)
    cat("  AVISO:", x$n_overlap, "nodos estan en ambos conjuntos y aportan",
        "distancia 0. Repita con `exclude_self = TRUE`.\n")
  if (!is.null(x$duplicates) && x$duplicates > 0)
    cat("  AVISO:", x$duplicates, "extracciones repetidas por grupos agotados.",
        "Suba `bin_size`.\n")
  if (x$n_finite < x$n_iter)
    cat("  AVISO:", x$n_iter - x$n_finite, "iteraciones no finitas (red inconexa),",
        "excluidas del calculo.\n")
  invisible(x)
}

#' @exportS3Method base::as.data.frame
as.data.frame.nm_result <- function(x, ...) {
  data.frame(score = x$score, observed = x$observed, mu = x$mu, sigma = x$sigma,
             z = x$z, p_value = x$p_value, p_value_two_sided = x$p_value_two_sided,
             n_iter = x$n_iter, stringsAsFactors = FALSE)
}

.nm_seed <- function(seed) {
  if (is.null(seed)) seed <- sample.int(.Machine$integer.max, 1L)
  as.numeric(seed)
}

.nm_warn_disconnected <- function(graph) {
  if (igraph::count_components(graph) > 1L)
    warning("La red tiene varias componentes conexas, asi que hay pares a distancia infinita. ",
            "Esas iteraciones se excluyen del nulo. Considere nm_largest_component().",
            call. = FALSE)
  invisible(NULL)
}

#' Mayor componente conexa de una red
#'
#' La proximidad y la separacion no estan definidas entre nodos que no se
#' alcanzan. Lo habitual es restringir el analisis a la mayor componente conexa.
#'
#' @param graph Un grafo de igraph.
#' @return Un grafo de igraph con la mayor componente conexa.
#' @examples
#' g <- igraph::disjoint_union(igraph::make_ring(10), igraph::make_ring(3))
#' igraph::vcount(nm_largest_component(g))
#' @export
nm_largest_component <- function(graph) {
  comp <- igraph::components(graph)
  keep <- which(comp$membership == which.max(comp$csize))
  igraph::induced_subgraph(graph, keep)
}

#' Proximidad entre dos conjuntos de nodos
#'
#' Calcula la longitud media del camino minimo (AMSPL) desde cada nodo de
#' `targets` hasta el nodo mas proximo de `sources`, y la contrasta con un
#' modelo nulo que conserva el grado. Un valor de z muy negativo indica que los
#' dos conjuntos estan mas cerca de lo esperado por azar.
#'
#' Sigue a Guney et al. (2016). La version simetrica promedia las dos
#' direcciones, util porque la medida original no es simetrica.
#'
#' @param graph Un grafo de igraph.
#' @param dist Matriz de distancias de [nm_distances()].
#' @param targets Nodos de partida (en farmacologia, las dianas del farmaco).
#' @param sources Nodos de destino (en farmacologia, los genes de la enfermedad).
#' @param null_model Nombre del modelo nulo o un objeto de [nm_null_model()].
#'   Construir el modelo una sola vez y reutilizarlo ahorra tiempo.
#' @param n_iter Numero de conjuntos aleatorios.
#' @param bin_size Nodos minimos por grupo, si `null_model` es un nombre.
#' @param symmetric Si es `TRUE`, promedia las dos direcciones.
#' @param exclude_self Si es `TRUE`, excluye los pares de un nodo consigo mismo.
#'   El valor por defecto `FALSE` reproduce NetMedPy; con conjuntos que se
#'   solapan, esos ceros reducen artificialmente la distancia.
#' @param pseudocount Si es `TRUE`, el valor p lleva la correccion `+1`, de modo
#'   que nunca vale exactamente 0. Con `FALSE` se reproduce NetMedPy.
#' @param seed Semilla entera. Si es `NULL`, se toma del generador de R, de modo
#'   que `set.seed()` basta para reproducir el resultado. El resultado no
#'   depende del numero de hilos.
#' @param threads Numero de hilos. Vea [nm_threads()].
#'
#' @return Un objeto `nm_result`.
#' @references Guney E, Menche J, Vidal M, Barabasi A-L (2016).
#'   Network-based in silico drug efficacy screening.
#'   \emph{Nature Communications} 7:10331. \doi{10.1038/ncomms10331}
#' @examples
#' set.seed(1)
#' g <- igraph::sample_gnp(300, 0.03)
#' igraph::V(g)$name <- paste0("n", 1:300)
#' g <- nm_largest_component(g)
#' d <- nm_distances(g, threads = 1)
#' nm_proximity(g, d, targets = igraph::V(g)$name[1:5],
#'              sources = igraph::V(g)$name[20:40],
#'              n_iter = 100, bin_size = 20, threads = 1)
#' @export
nm_proximity <- function(graph, dist, targets, sources,
                         null_model = "degree_binning", n_iter = 1000,
                         bin_size = 100, symmetric = FALSE,
                         exclude_self = FALSE, pseudocount = TRUE,
                         seed = NULL, threads = nm_threads()) {
  .nm_check_dist(dist)
  if (n_iter < 1) stop("`n_iter` debe ser 1 o mayor.", call. = FALSE)
  if (!identical(.nm_names(graph), dist$nodes))
    stop("`graph` y `dist` no corresponden a la misma red.", call. = FALSE)
  .nm_warn_disconnected(graph)
  ti <- .nm_index(targets, dist$nodes, "targets")
  si <- .nm_index(sources, dist$nodes, "sources")
  n_overlap <- length(intersect(ti, si))
  if (n_overlap > 0 && !exclude_self)
    warning(n_overlap, " de ", length(ti), " nodos de `targets` estan tambien en ",
            "`sources`, y aportan una distancia de 0 que reduce la AMSPL. ",
            "Compruebe el resultado con `exclude_self = TRUE`.", call. = FALSE)
  nm <- .nm_match_null(null_model, dist$nodes, graph, bin_size)
  res <- .nm_null_dist(dist$ptr, as.integer(ti - 1L), as.integer(si - 1L),
                       nm$bucket_of - 1L, .nm_buckets0(nm), as.integer(n_iter),
                       .nm_seed(seed), as.integer(threads),
                       if (symmetric) 1L else 0L, exclude_self)
  stats <- .nm_stats(res$observed, res$null, "lower", pseudocount)
  .nm_result(stats, if (symmetric) "proximity (symmetric)" else "proximity",
             list(n_targets = length(ti), n_sources = length(si),
                  n_overlap = n_overlap, null_model = nm$model,
                  duplicates = res$duplicates, metric = dist$metric))
}

#' Separacion entre dos conjuntos de nodos
#'
#' Compara la distancia media entre los dos conjuntos con la distancia media
#' dentro de cada uno, segun Menche et al. (2015). Un valor negativo indica
#' vecindarios solapados, lo que en dos enfermedades sugiere similitud
#' patobiologica.
#'
#' @inheritParams nm_proximity
#' @param set_a Primer conjunto de nodos.
#' @param set_b Segundo conjunto de nodos.
#' @param significance Si es `FALSE`, devuelve solo el valor observado y no
#'   ejecuta el modelo nulo.
#'
#' @return Un objeto `nm_result`, o un numero si `significance = FALSE`.
#' @references Menche J, Sharma A, Kitsak M, et al. (2015). Uncovering
#'   disease-disease relationships through the incomplete human interactome.
#'   \emph{Science} 347:1257601. \doi{10.1126/science.1257601}
#' @examples
#' set.seed(1)
#' g <- igraph::sample_gnp(300, 0.03)
#' igraph::V(g)$name <- paste0("n", 1:300)
#' g <- nm_largest_component(g)
#' d <- nm_distances(g, threads = 1)
#' nm_separation(g, d, igraph::V(g)$name[1:20], igraph::V(g)$name[30:60],
#'               n_iter = 100, bin_size = 20, threads = 1)
#' @export
nm_separation <- function(graph, dist, set_a, set_b, significance = TRUE,
                          null_model = "degree_binning", n_iter = 1000,
                          bin_size = 100, pseudocount = TRUE, seed = NULL,
                          threads = nm_threads()) {
  .nm_check_dist(dist)
  if (!identical(.nm_names(graph), dist$nodes))
    stop("`graph` y `dist` no corresponden a la misma red.", call. = FALSE)
  .nm_warn_disconnected(graph)
  ai <- .nm_index(set_a, dist$nodes, "set_a")
  bi <- .nm_index(set_b, dist$nodes, "set_b")
  if (length(ai) < 2 || length(bi) < 2)
    stop("La separacion necesita al menos 2 nodos en cada conjunto.", call. = FALSE)
  if (!significance)
    return(.nm_separation(dist$ptr, as.integer(ai - 1L), as.integer(bi - 1L)))
  if (n_iter < 1) stop("`n_iter` debe ser 1 o mayor.", call. = FALSE)
  nm <- .nm_match_null(null_model, dist$nodes, graph, bin_size)
  res <- .nm_null_dist(dist$ptr, as.integer(ai - 1L), as.integer(bi - 1L),
                       nm$bucket_of - 1L, .nm_buckets0(nm), as.integer(n_iter),
                       .nm_seed(seed), as.integer(threads), 2L, FALSE)
  stats <- .nm_stats(res$observed, res$null, "lower", pseudocount)
  .nm_result(stats, "separation",
             list(n_targets = length(ai), n_sources = length(bi),
                  null_model = nm$model, duplicates = res$duplicates,
                  metric = dist$metric))
}

#' Longitud media del camino minimo entre dos conjuntos
#'
#' Devuelve el valor crudo de AMSPL, sin modelo nulo. Es la cantidad que
#' [nm_proximity()] contrasta.
#'
#' @inheritParams nm_proximity
#' @return Un numero.
#' @examples
#' g <- igraph::make_ring(10)
#' igraph::V(g)$name <- LETTERS[1:10]
#' d <- nm_distances(g, threads = 1)
#' nm_amspl(d, c("A", "B"), c("E", "F"))
#' @export
nm_amspl <- function(dist, targets, sources, exclude_self = FALSE) {
  .nm_check_dist(dist)
  ti <- .nm_index(targets, dist$nodes, "targets")
  si <- .nm_index(sources, dist$nodes, "sources")
  .nm_amspl(dist$ptr, as.integer(ti - 1L), as.integer(si - 1L), exclude_self)
}
