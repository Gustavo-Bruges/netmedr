# Statistics shared by proximity, separation and LCC.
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
  cat(sprintf("  observed = %.4f   null = %.4f +/- %.4f\n", x$observed, x$mu, x$sigma))
  cat(sprintf("  z = %.3f   p (one-sided) = %.4g   p (two-sided) = %.4g   iterations = %d\n",
              x$z, x$p_value, x$p_value_two_sided, x$n_iter))
  if (!is.null(x$n_targets))
    cat(sprintf("  nodes: %d against %d\n", x$n_targets, x$n_sources))
  if (!is.null(x$n_overlap) && x$n_overlap > 0)
    cat("  WARNING:", x$n_overlap, "nodes are in both sets and contribute a",
        "distance of 0. Repeat with `exclude_self = TRUE`.\n")
  if (!is.null(x$duplicates) && x$duplicates > 0)
    cat("  WARNING:", x$duplicates, "repeated draws from exhausted groups.",
        "Raise `bin_size`.\n")
  if (x$n_finite < x$n_iter)
    cat("  WARNING:", x$n_iter - x$n_finite, "non-finite iterations (disconnected",
        "network), excluded from the statistics.\n")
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
    warning("The network has several connected components, so some pairs are at ",
            "infinite distance. Those iterations are excluded from the null. ",
            "Consider nm_largest_component().",
            call. = FALSE)
  invisible(NULL)
}

#' Largest connected component of a network
#'
#' Proximity and separation are undefined between nodes that cannot reach each
#' other. The usual practice is to restrict the analysis to the largest
#' connected component.
#'
#' @param graph An igraph graph.
#' @return An igraph graph holding the largest connected component.
#' @examples
#' g <- igraph::disjoint_union(igraph::make_ring(10), igraph::make_ring(3))
#' igraph::vcount(nm_largest_component(g))
#' @export
nm_largest_component <- function(graph) {
  comp <- igraph::components(graph)
  keep <- which(comp$membership == which.max(comp$csize))
  igraph::induced_subgraph(graph, keep)
}

#' Proximity between two node sets
#'
#' Computes the average minimum shortest path length (AMSPL) from each node of
#' `targets` to the closest node of `sources`, and compares it against a
#' degree-preserving null model. A strongly negative z score means the two sets
#' are closer than expected by chance.
#'
#' Follows Guney et al. (2016). The symmetric version averages both directions,
#' which is useful because the original measure is not symmetric.
#'
#' @param graph An igraph graph.
#' @param dist Distance matrix from [nm_distances()].
#' @param targets Starting nodes (in pharmacology, the drug targets).
#' @param sources Destination nodes (in pharmacology, the disease genes).
#' @param null_model Name of the null model, or an object from
#'   [nm_null_model()]. Building the model once and reusing it saves time.
#' @param n_iter Number of random sets.
#' @param bin_size Minimum nodes per group, when `null_model` is a name.
#' @param symmetric If `TRUE`, averages both directions.
#' @param exclude_self If `TRUE`, excludes the pairs of a node with itself. The
#'   default `FALSE` reproduces NetMedPy; with overlapping sets those zeros
#'   lower the distance artificially.
#' @param pseudocount If `TRUE`, the p-value carries the `+1` correction, so
#'   that it is never exactly 0. `FALSE` reproduces NetMedPy.
#' @param seed Integer seed. If `NULL` it is drawn from R's generator, so that
#'   `set.seed()` is enough to reproduce the result. The result does not depend
#'   on the number of threads.
#' @param threads Number of threads. See [nm_threads()].
#'
#' @return An `nm_result` object.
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
  if (n_iter < 1) stop("`n_iter` must be 1 or greater.", call. = FALSE)
  if (!identical(.nm_names(graph), dist$nodes))
    stop("`graph` and `dist` do not belong to the same network.", call. = FALSE)
  .nm_warn_disconnected(graph)
  ti <- .nm_index(targets, dist$nodes, "targets")
  si <- .nm_index(sources, dist$nodes, "sources")
  n_overlap <- length(intersect(ti, si))
  if (n_overlap > 0 && !exclude_self)
    warning(n_overlap, " of ", length(ti), " nodes in `targets` are also in ",
            "`sources`, and contribute a distance of 0 that lowers the AMSPL. ",
            "Check the result with `exclude_self = TRUE`.", call. = FALSE)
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

#' Separation between two node sets
#'
#' Compares the mean distance between the two sets against the mean distance
#' within each of them, after Menche et al. (2015). A negative value means
#' overlapping neighbourhoods, which for two diseases suggests shared
#' pathobiology.
#'
#' @inheritParams nm_proximity
#' @param set_a First node set.
#' @param set_b Second node set.
#' @param significance If `FALSE`, returns only the observed value and does not
#'   run the null model.
#'
#' @return An `nm_result` object, or a number when `significance = FALSE`.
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
    stop("`graph` and `dist` do not belong to the same network.", call. = FALSE)
  .nm_warn_disconnected(graph)
  ai <- .nm_index(set_a, dist$nodes, "set_a")
  bi <- .nm_index(set_b, dist$nodes, "set_b")
  if (length(ai) < 2 || length(bi) < 2)
    stop("Separation needs at least 2 nodes in each set.", call. = FALSE)
  if (!significance)
    return(.nm_separation(dist$ptr, as.integer(ai - 1L), as.integer(bi - 1L)))
  if (n_iter < 1) stop("`n_iter` must be 1 or greater.", call. = FALSE)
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

#' Average minimum shortest path length between two sets
#'
#' Returns the raw AMSPL value, with no null model. It is the quantity that
#' [nm_proximity()] tests.
#'
#' @inheritParams nm_proximity
#' @return A number.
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
