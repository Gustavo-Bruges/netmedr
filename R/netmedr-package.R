#' netmedr: fast and reproducible network medicine
#'
#' The usual workflow:
#'
#' 1. `g <- nm_largest_component(graph)` to keep the connected part.
#' 2. `d <- nm_distances(g)` computes every distance once.
#' 3. [nm_lcc_significance()] checks that the gene set clusters.
#' 4. [nm_proximity()] or [nm_separation()] measure and test.
#' 5. [nm_screening()] repeats the above over thousands of pairs.
#'
#' Raise the thread count with
#' `options(netmedr.threads = parallel::detectCores())`.
#'
#' @keywords internal
#' @useDynLib netmedr, .registration = TRUE
#' @importFrom Rcpp sourceCpp
#' @importFrom stats sd median p.adjust
#' @importFrom utils head
"_PACKAGE"
