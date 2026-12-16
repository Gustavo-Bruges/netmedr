#' Screening of many set pairs
#'
#' Computes proximity or separation between every pair formed by one element of
#' `targets` and one of `sources`, and corrects the p-values for multiple
#' comparisons. This is the function meant for large-scale screening: thousands
#' of drug-disease pairs over a distance matrix computed once.
#'
#' The multiple-comparison correction is absent from NetMedPy, which returns
#' unadjusted p-values. With hundreds or thousands of pairs, that adjustment
#' changes which results count as significant.
#'
#' @param graph An igraph graph.
#' @param dist Distance matrix from [nm_distances()].
#' @param targets Named list of node sets (for instance, the targets of each
#'   drug).
#' @param sources Named list of node sets (for instance, the genes of each
#'   disease).
#' @param score `"proximity"` or `"separation"`.
#' @param null_model Name of the null model, or an object from
#'   [nm_null_model()]. It is built once and reused across every pair.
#' @param n_iter Number of random sets per pair.
#' @param bin_size Minimum nodes per group, when `null_model` is a name.
#' @param symmetric If `TRUE`, averages both directions of proximity.
#' @param exclude_self If `TRUE`, excludes the pairs of a node with itself.
#' @param pseudocount If `TRUE`, the p-value carries the `+1` correction.
#' @param p_adjust Method from [stats::p.adjust()]; `"none"` disables it.
#' @param seed Integer seed; if `NULL` it is drawn from R's generator. Each pair
#'   gets a seed derived from it, so the result depends on neither the order nor
#'   the number of threads.
#' @param threads Number of threads. See [nm_threads()].
#' @param verbose If `TRUE`, reports progress.
#'
#' @return A `data.frame` with one row per pair: names, set sizes, how many
#'   nodes the two sets share (`n_overlap`), the observed value, the mean and
#'   standard deviation of the null, z, the p-values and the adjusted p-value. A
#'   high `n_overlap` with `exclude_self = FALSE` means the score is dominated
#'   by pairs at distance 0.
#' @examples
#' set.seed(1)
#' g <- igraph::sample_gnp(300, 0.03)
#' igraph::V(g)$name <- paste0("n", 1:300)
#' g <- nm_largest_component(g)
#' d <- nm_distances(g, threads = 1)
#' nm_screening(g, d,
#'              targets = list(d1 = igraph::V(g)$name[1:5],
#'                             d2 = igraph::V(g)$name[6:10]),
#'              sources = list(s1 = igraph::V(g)$name[20:40],
#'                             s2 = igraph::V(g)$name[50:70]),
#'              n_iter = 100, bin_size = 20, threads = 1)
#' @export
nm_screening <- function(graph, dist, targets, sources,
                         score = c("proximity", "separation"),
                         null_model = "degree_binning", n_iter = 1000,
                         bin_size = 100, symmetric = FALSE,
                         exclude_self = FALSE, pseudocount = TRUE,
                         p_adjust = "BH", seed = NULL,
                         threads = nm_threads(), verbose = FALSE) {
  score <- match.arg(score)
  .nm_check_dist(dist)
  if (!identical(.nm_names(graph), dist$nodes))
    stop("`graph` and `dist` do not belong to the same network.", call. = FALSE)
  if (!is.list(targets) || is.null(names(targets)))
    stop("`targets` must be a named list.", call. = FALSE)
  if (!is.list(sources) || is.null(names(sources)))
    stop("`sources` must be a named list.", call. = FALSE)
  .nm_warn_disconnected(graph)

  nm <- .nm_match_null(null_model, dist$nodes, graph, bin_size)
  seed0 <- .nm_seed(seed)
  mode <- if (score == "separation") 2L else if (symmetric) 1L else 0L

  ti <- lapply(targets, function(s) suppressWarnings(.nm_index(s, dist$nodes, "targets")))
  si <- lapply(sources, function(s) suppressWarnings(.nm_index(s, dist$nodes, "sources")))

  grid <- expand.grid(target = names(targets), source = names(sources),
                      stringsAsFactors = FALSE)
  out <- vector("list", nrow(grid))
  for (k in seq_len(nrow(grid))) {
    a <- ti[[grid$target[k]]]
    b <- si[[grid$source[k]]]
    if (verbose) message(sprintf("[%d/%d] %s - %s", k, nrow(grid),
                                 grid$target[k], grid$source[k]))
    if (score == "separation" && (length(a) < 2 || length(b) < 2)) {
      out[[k]] <- data.frame(n_overlap = length(intersect(a, b)),
                             observed = NA_real_, mu = NA_real_, sigma = NA_real_,
                             z = NA_real_, p_value = NA_real_,
                             p_value_two_sided = NA_real_)
      next
    }
    # Each pair gets its own seed, stable against ordering and thread count.
    pair_seed <- (seed0 + k * 2654435761) %% 2^52
    res <- .nm_null_dist(dist$ptr, as.integer(a - 1L), as.integer(b - 1L),
                         nm$bucket_of - 1L, .nm_buckets0(nm), as.integer(n_iter),
                         pair_seed, as.integer(threads), mode, exclude_self)
    st <- .nm_stats(res$observed, res$null, "lower", pseudocount)
    out[[k]] <- data.frame(n_overlap = length(intersect(a, b)),
                           observed = st$observed, mu = st$mu, sigma = st$sigma,
                           z = st$z, p_value = st$p_value,
                           p_value_two_sided = st$p_value_two_sided)
  }
  res <- cbind(grid,
               n_target = lengths(ti)[grid$target],
               n_source = lengths(si)[grid$source],
               do.call(rbind, out), row.names = NULL)
  res$p_adjusted <- if (identical(p_adjust, "none")) NA_real_
                    else stats::p.adjust(res$p_value, method = p_adjust)
  attr(res, "score") <- score
  attr(res, "null_model") <- nm$model
  attr(res, "n_iter") <- n_iter
  res[order(res$z), ]
}
