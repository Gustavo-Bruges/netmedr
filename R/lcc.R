#' Largest connected component induced by a node set
#'
#' Extracts the subgraph spanned by the given nodes and returns its largest
#' connected component, that is the disease module in the sense of
#' Menche et al. (2015).
#'
#' @param graph An igraph graph.
#' @param nodes Names of the nodes in the set.
#'
#' @return An igraph graph.
#' @examples
#' g <- igraph::make_ring(10)
#' igraph::V(g)$name <- LETTERS[1:10]
#' igraph::V(nm_lcc(g, c("A", "B", "C", "G")))$name
#' @export
nm_lcc <- function(graph, nodes) {
  idx <- .nm_index(nodes, .nm_names(graph), "nodes")
  sub <- igraph::induced_subgraph(graph, idx)
  nm_largest_component(sub)
}

#' Significance of the largest connected component size
#'
#' Compares the observed size of the largest connected component induced by a
#' node set against random sets of the same size and the same degree
#' distribution. A high z score means the nodes cluster in one region of the
#' network, a condition usually required before proximity is interpreted.
#'
#' @inheritParams nm_lcc
#' @param null_model Name of the null model, or an object from
#'   [nm_null_model()].
#' @param n_iter Number of random sets.
#' @param bin_size Minimum nodes per bin, when `null_model` is a name.
#' @param pseudocount If `TRUE`, the p-value carries the `+1` correction.
#' @param seed Integer seed; if `NULL` it is drawn from R's generator.
#' @param threads Number of threads. See [nm_threads()].
#'
#' @return An `nm_result` object. The p-value is upper-tailed.
#' @examples
#' set.seed(1)
#' g <- igraph::sample_gnp(300, 0.03)
#' igraph::V(g)$name <- paste0("n", 1:300)
#' nm_lcc_significance(g, igraph::V(g)$name[1:30], n_iter = 100,
#'                     bin_size = 20, threads = 1)
#' @export
nm_lcc_significance <- function(graph, nodes, null_model = "degree_binning",
                                n_iter = 1000, bin_size = 100,
                                pseudocount = TRUE, seed = NULL,
                                threads = nm_threads()) {
  if (n_iter < 1) stop("`n_iter` must be 1 or greater.", call. = FALSE)
  all_nodes <- .nm_names(graph)
  idx <- .nm_index(nodes, all_nodes, "nodes")
  csr <- .nm_csr(graph, weighted = FALSE)
  nm <- .nm_match_null(null_model, all_nodes, graph, bin_size)
  res <- .nm_lcc_null(csr$p, csr$i, csr$n, as.integer(idx - 1L),
                      nm$bucket_of - 1L, .nm_buckets0(nm), as.integer(n_iter),
                      .nm_seed(seed), as.integer(threads))
  stats <- .nm_stats(res$observed, res$null, "upper", pseudocount)
  .nm_result(stats, "lcc_size",
             list(n_nodes = length(idx),
                  relative_lcc = res$observed / length(idx),
                  null_model = nm$model, duplicates = res$duplicates))
}
