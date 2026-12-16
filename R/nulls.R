#' Degree-preserving null models
#'
#' Builds the groups of interchangeable nodes used by [nm_proximity()],
#' [nm_separation()], [nm_lcc_significance()] and [nm_screening()]. Each node of
#' the observed set is replaced by another node from its own group, so that the
#' random sample keeps the degree distribution.
#'
#' Available models:
#' \describe{
#'   \item{`degree_match`}{Exact degree. The strictest one, but in networks with
#'     highly connected nodes a degree may hold a single node, which is then
#'     replaced by itself.}
#'   \item{`degree_binning`}{Groups consecutive degrees until at least
#'     `bin_size` nodes are gathered. The recommended model for interactomes.}
#'   \item{`strength_binning`}{As above, but on strength (sum of weights)
#'     instead of degree. Requires a `weight` edge attribute.}
#'   \item{`uniform`}{All nodes in a single group, with no degree control.}
#' }
#'
#' Unlike NetMedPy, the groups are built by assigning nodes directly to their
#' group, not through a degree-to-group dictionary. That avoids the off-by-one
#' by which a node whose degree closes an interval is sampled from the next
#' interval up.
#'
#' @param graph An igraph graph.
#' @param model Name of the null model.
#' @param bin_size Minimum number of nodes per group in the binning models.
#'
#' @return An object of class `nm_null`.
#' @examples
#' g <- igraph::sample_gnp(200, 0.05)
#' igraph::V(g)$name <- paste0("n", 1:200)
#' nm_null_model(g, "degree_binning", bin_size = 20)
#' @export
nm_null_model <- function(graph,
                          model = c("degree_binning", "degree_match",
                                    "strength_binning", "uniform"),
                          bin_size = 100) {
  model <- match.arg(model)
  if (!inherits(graph, "igraph")) stop("`graph` must be an igraph object.", call. = FALSE)
  nodes <- .nm_names(graph)
  n <- length(nodes)
  if (bin_size < 1) stop("`bin_size` must be 1 or greater.", call. = FALSE)

  if (model == "uniform") {
    return(.nm_null(rep(1L, n), list(seq_len(n)), nodes, model, bin_size))
  }

  value <- switch(model,
    degree_match = igraph::degree(graph),
    degree_binning = igraph::degree(graph),
    strength_binning = {
      if (!"weight" %in% igraph::edge_attr_names(graph))
        stop("`strength_binning` requires a 'weight' edge attribute.", call. = FALSE)
      igraph::strength(graph)
    })

  if (model == "degree_match") {
    f <- factor(value)
    bucket_of <- as.integer(f)
    buckets <- split(seq_len(n), f)
    names(buckets) <- NULL
  } else {
    # Gather consecutive values until at least bin_size nodes are collected. A
    # trailing incomplete group is merged into the previous one, so that no
    # group falls below bin_size (unless the whole network is smaller).
    ord <- order(value)
    groups <- split(ord, factor(value[ord], levels = unique(value[ord])))
    buckets <- list()
    cur <- integer(0)
    for (g in groups) {
      cur <- c(cur, g)
      if (length(cur) >= bin_size) {
        buckets[[length(buckets) + 1L]] <- cur
        cur <- integer(0)
      }
    }
    if (length(cur)) {
      if (length(buckets))
        buckets[[length(buckets)]] <- c(buckets[[length(buckets)]], cur)
      else
        buckets[[1L]] <- cur
    }
    bucket_of <- integer(n)
    for (b in seq_along(buckets)) bucket_of[buckets[[b]]] <- b
  }
  .nm_null(bucket_of, buckets, nodes, model, bin_size)
}

.nm_null <- function(bucket_of, buckets, nodes, model, bin_size) {
  structure(list(bucket_of = as.integer(bucket_of),
                 buckets = lapply(buckets, as.integer),
                 nodes = nodes, model = model, bin_size = bin_size),
            class = "nm_null")
}

#' User-defined null model
#'
#' For each node, the list of nodes it may be replaced by. Useful, for instance,
#' to restrict sampling to proteins with a comparable number of publications,
#' and so control for study bias.
#'
#' @param candidates Named list: each element is a vector of node names
#'   admissible for the node that names the element.
#' @param graph An igraph graph, used to validate the names.
#'
#' @return An object of class `nm_null`.
#' @examples
#' g <- igraph::make_ring(6)
#' igraph::V(g)$name <- LETTERS[1:6]
#' cand <- list(A = c("A", "B", "C"), B = c("A", "B"), C = c("C", "D"),
#'              D = c("C", "D"), E = c("E", "F"), F = c("E", "F"))
#' nm_null_custom(cand, g)
#' @export
nm_null_custom <- function(candidates, graph) {
  nodes <- .nm_names(graph)
  n <- length(nodes)
  if (is.null(names(candidates))) stop("`candidates` must be a named list.", call. = FALSE)
  missing <- setdiff(nodes, names(candidates))
  if (length(missing))
    stop("Candidates are missing for ", length(missing), " nodes, among them: ",
         paste(utils::head(missing, 5), collapse = ", "), call. = FALSE)
  buckets <- vector("list", n)
  for (k in seq_len(n)) {
    idx <- match(as.character(candidates[[nodes[k]]]), nodes)
    idx <- idx[!is.na(idx)]
    if (!length(idx))
      stop("Node '", nodes[k], "' has no candidate present in the network.", call. = FALSE)
    buckets[[k]] <- idx
  }
  .nm_null(seq_len(n), buckets, nodes, "custom", NA_integer_)
}

#' @exportS3Method base::print
print.nm_null <- function(x, ...) {
  sz <- lengths(x$buckets)
  cat("<nm_null>", x$model, "|", length(x$buckets), "groups for",
      length(x$nodes), "nodes\n")
  cat("group size: min", min(sz), "| median", stats::median(sz),
      "| max", max(sz), "\n")
  if (min(sz) == 1L)
    cat("WARNING:", sum(sz == 1L), "groups hold a single node, which can only",
        "be replaced by itself.\n")
  invisible(x)
}

# Groups are stored with 1-based indices in R and converted to 0-based right
# before they enter C++.
.nm_buckets0 <- function(null_model) {
  lapply(null_model$buckets, function(b) as.integer(b - 1L))
}

# Checks that the null model belongs to the same network.
.nm_match_null <- function(null_model, nodes, graph, bin_size) {
  if (is.null(null_model)) return(NULL)
  if (is.character(null_model)) {
    return(nm_null_model(graph, null_model, bin_size = bin_size))
  }
  if (!inherits(null_model, "nm_null"))
    stop("`null_model` must be a model name or an object from nm_null_model().", call. = FALSE)
  if (!identical(null_model$nodes, nodes))
    stop("The null model was built on a different network (nodes do not match).", call. = FALSE)
  null_model
}
