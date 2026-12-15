#' netmedr: medicina de redes rapida y reproducible
#'
#' Flujo de trabajo habitual:
#'
#' 1. `g <- nm_largest_component(graph)` para quedarse con la parte conexa.
#' 2. `d <- nm_distances(g)` calcula una vez todas las distancias.
#' 3. [nm_lcc_significance()] comprueba que el conjunto de genes se agrupa.
#' 4. [nm_proximity()] o [nm_separation()] miden y contrastan.
#' 5. [nm_screening()] repite lo anterior sobre miles de pares.
#'
#' Suba el numero de hilos con `options(netmedr.threads = parallel::detectCores())`.
#'
#' @keywords internal
#' @useDynLib netmedr, .registration = TRUE
#' @importFrom Rcpp sourceCpp
#' @importFrom stats sd median p.adjust
#' @importFrom utils head
"_PACKAGE"
