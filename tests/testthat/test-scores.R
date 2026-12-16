# Reference implementations written in plain R, to check the C++ core against
# the published formulas.
ref_amspl <- function(m, tset, sset, exclude_self = FALSE) {
  mean(vapply(tset, function(t) {
    s <- if (exclude_self) setdiff(sset, t) else sset
    if (!length(s)) return(NA_real_)
    min(m[t, s])
  }, numeric(1)))
}

ref_separation <- function(m, a, b) {
  within <- function(x) mean(vapply(x, function(i) min(m[i, setdiff(x, i)]), numeric(1)))
  between <- function(x, y) sum(vapply(x, function(i) min(m[i, y]), numeric(1)))
  (between(a, b) + between(b, a)) / (length(a) + length(b)) -
    (within(a) + within(b)) / 2
}

make_graph <- function(n = 200, p = 0.04, seed = 11) {
  set.seed(seed)
  g <- igraph::sample_gnp(n, p)
  igraph::V(g)$name <- paste0("n", seq_len(n))
  nm_largest_component(g)
}

test_that("AMSPL agrees with the published formula", {
  g <- make_graph()
  d <- nm_distances(g, threads = 1)
  m <- as.matrix(d)
  nodes <- igraph::V(g)$name
  tset <- nodes[1:7]
  sset <- nodes[30:60]
  expect_equal(nm_amspl(d, tset, sset), ref_amspl(m, tset, sset))
})

test_that("exclude_self changes the result only when the sets overlap", {
  g <- make_graph()
  d <- nm_distances(g, threads = 1)
  m <- as.matrix(d)
  nodes <- igraph::V(g)$name
  both <- nodes[1:20]
  expect_equal(nm_amspl(d, both, both), 0)
  expect_equal(nm_amspl(d, both, both, exclude_self = TRUE),
               ref_amspl(m, both, both, exclude_self = TRUE))
  disjoint_t <- nodes[1:10]; disjoint_s <- nodes[50:70]
  expect_equal(nm_amspl(d, disjoint_t, disjoint_s),
               nm_amspl(d, disjoint_t, disjoint_s, exclude_self = TRUE))
})

test_that("separation agrees with the Menche formula", {
  g <- make_graph()
  d <- nm_distances(g, threads = 1)
  m <- as.matrix(d)
  nodes <- igraph::V(g)$name
  a <- nodes[1:15]; b <- nodes[40:70]
  expect_equal(nm_separation(g, d, a, b, significance = FALSE),
               ref_separation(m, a, b))
})

test_that("the separation of a set from itself is negative", {
  g <- make_graph()
  d <- nm_distances(g, threads = 1)
  a <- igraph::V(g)$name[1:20]
  expect_lt(nm_separation(g, d, a, a, significance = FALSE), 1e-8)
})

test_that("the result does not depend on the number of threads", {
  g <- make_graph()
  d <- nm_distances(g, threads = 1)
  nodes <- igraph::V(g)$name
  nm <- nm_null_model(g, "degree_binning", bin_size = 20)
  r1 <- nm_proximity(g, d, nodes[1:5], nodes[20:50], null_model = nm,
                     n_iter = 300, seed = 99, threads = 1)
  r2 <- nm_proximity(g, d, nodes[1:5], nodes[20:50], null_model = nm,
                     n_iter = 300, seed = 99, threads = 2)
  expect_identical(r1$null, r2$null)
  expect_identical(r1$z, r2$z)
})

test_that("set.seed reproduces the result and different seeds change it", {
  g <- make_graph()
  d <- nm_distances(g, threads = 1)
  nodes <- igraph::V(g)$name
  set.seed(5)
  a <- nm_proximity(g, d, nodes[1:5], nodes[20:50], n_iter = 200, bin_size = 20,
                    threads = 1)
  set.seed(5)
  b <- nm_proximity(g, d, nodes[1:5], nodes[20:50], n_iter = 200, bin_size = 20,
                    threads = 1)
  expect_identical(a$null, b$null)
  c2 <- nm_proximity(g, d, nodes[1:5], nodes[20:50], n_iter = 200, bin_size = 20,
                     seed = 12345, threads = 1)
  expect_false(identical(a$null, c2$null))
})

test_that("symmetric proximity averages both directions", {
  m <- matrix(c(0, 1, 4, 3,
                1, 0, 2, 5,
                4, 2, 0, 1,
                3, 5, 1, 0), 4, 4, byrow = TRUE,
              dimnames = list(LETTERS[1:4], LETTERS[1:4]))
  d <- nm_distances_from_matrix(m)
  expect_equal(nm_amspl(d, c("A", "B"), c("C", "D")), mean(c(3, 2)))
  expect_equal(nm_amspl(d, c("C", "D"), c("A", "B")), mean(c(2, 3)))
})

test_that("the p-value is never zero with the plus-one correction", {
  g <- make_graph()
  d <- nm_distances(g, threads = 1)
  nodes <- igraph::V(g)$name
  r <- suppressWarnings(
    nm_proximity(g, d, nodes[1:5], nodes[1:30], n_iter = 50, bin_size = 20,
                 seed = 1, threads = 1))
  expect_gt(r$p_value, 0)
  expect_equal(r$p_value, 1 / 51, tolerance = 1e-12)
  r0 <- suppressWarnings(
    nm_proximity(g, d, nodes[1:5], nodes[1:30], n_iter = 50, bin_size = 20,
                 seed = 1, pseudocount = FALSE, threads = 1))
  expect_equal(r0$p_value, 0)
})

test_that("a warning is raised when the two sets overlap", {
  # The vitamin D case: many targets are disease genes as well, so the AMSPL
  # mostly counts pairs at distance 0.
  g <- make_graph()
  d <- nm_distances(g, threads = 1)
  nodes <- igraph::V(g)$name
  expect_warning(
    r <- nm_proximity(g, d, nodes[1:5], nodes[1:30], n_iter = 50, bin_size = 20,
                      seed = 1, threads = 1),
    "are also in")
  expect_equal(r$n_overlap, 5L)
  expect_silent(
    nm_proximity(g, d, nodes[1:5], nodes[40:70], n_iter = 50, bin_size = 20,
                 seed = 1, threads = 1))
  # With no overlap there is no warning and nothing to correct.
  r2 <- nm_proximity(g, d, nodes[1:5], nodes[40:70], n_iter = 50,
                     bin_size = 20, seed = 1, threads = 1)
  expect_equal(r2$n_overlap, 0L)
})

test_that("two contiguous sets are closer than random ones", {
  # On a long ring, two contiguous stretches lie a few hops apart, while random
  # sets of the same size and degree spread around the whole ring. The z score
  # should be strongly negative.
  g <- igraph::make_ring(400)
  igraph::V(g)$name <- paste0("n", seq_len(400))
  d <- nm_distances(g, threads = 1)
  r <- nm_proximity(g, d, paste0("n", 1:5), paste0("n", 6:15),
                    n_iter = 300, bin_size = 50, seed = 2, threads = 1)
  expect_equal(r$observed, 3)
  expect_gt(r$mu, 10)
  expect_lt(r$z, -1.5)
  expect_equal(r$p_value, 1 / 301)
})

test_that("two dispersed sets are indistinguishable from chance", {
  # Negative control: nodes drawn at random from the ring should give a high
  # p-value, because the observed set is just one more draw from the null.
  g <- igraph::make_ring(400)
  igraph::V(g)$name <- paste0("n", seq_len(400))
  d <- nm_distances(g, threads = 1)
  set.seed(4)
  tset <- sample(igraph::V(g)$name, 5)
  sset <- sample(setdiff(igraph::V(g)$name, tset), 10)
  r <- nm_proximity(g, d, tset, sset, n_iter = 300, bin_size = 50, seed = 3,
                    threads = 1)
  expect_gt(r$p_value, 0.05)
  expect_lt(abs(r$z), 2.5)
})

test_that("the null values fall within the range of real distances", {
  # Regression test: the null-model groups are passed to C++ 0-based. Were they
  # passed 1-based, the kernel would read past the matrix and return impossible
  # values, such as negative distances.
  g <- make_graph(250, 0.04, seed = 31)
  d <- nm_distances(g, threads = 1)
  nodes <- igraph::V(g)$name
  max_d <- max(as.matrix(d))
  for (model in c("degree_match", "degree_binning", "uniform")) {
    r <- nm_proximity(g, d, nodes[1:8], nodes[40:80], null_model = model,
                      n_iter = 200, bin_size = 25, seed = 5, threads = 1)
    expect_true(all(r$null >= 0), info = model)
    expect_true(all(r$null <= max_d), info = model)
    expect_true(all(is.finite(r$null)), info = model)
  }
  s <- nm_separation(g, d, nodes[1:20], nodes[40:80], n_iter = 200,
                     bin_size = 25, seed = 5, threads = 1)
  expect_true(all(is.finite(s$null)))
  expect_true(all(abs(s$null) <= max_d))
})

test_that("the null samples the nodes the model specifies", {
  # With a model that maps each node to itself, the null must reproduce the
  # observed value exactly.
  g <- make_graph(120, 0.06, seed = 32)
  d <- nm_distances(g, threads = 1)
  nodes <- igraph::V(g)$name
  self <- stats::setNames(as.list(nodes), nodes)
  nm <- nm_null_custom(self, g)
  r <- nm_proximity(g, d, nodes[1:5], nodes[20:40], null_model = nm,
                    n_iter = 20, seed = 1, threads = 1)
  expect_true(all(r$null == r$observed))
  expect_true(is.na(r$z))
})

test_that("disconnected networks raise a warning", {
  g <- igraph::disjoint_union(igraph::sample_gnp(40, 0.2), igraph::sample_gnp(40, 0.2))
  igraph::V(g)$name <- paste0("n", seq_len(80))
  d <- nm_distances(g, threads = 1)
  expect_warning(
    nm_proximity(g, d, paste0("n", 1:5), paste0("n", 10:20), n_iter = 20,
                 bin_size = 10, threads = 1),
    "connected components")
})

test_that("invalid arguments are rejected", {
  g <- make_graph()
  d <- nm_distances(g, threads = 1)
  nodes <- igraph::V(g)$name
  expect_error(nm_proximity(g, d, nodes[1:5], nodes[10:20], n_iter = 0, threads = 1),
               "n_iter")
  expect_error(nm_proximity(g, "not a dist", nodes[1:5], nodes[10:20]), "nm_distances")
  expect_error(nm_separation(g, d, nodes[1], nodes[2], significance = FALSE),
               "at least 2 nodes")
})
