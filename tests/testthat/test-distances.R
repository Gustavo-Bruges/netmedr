test_that("distances agree with igraph", {
  set.seed(42)
  g <- igraph::sample_gnp(120, 0.05)
  igraph::V(g)$name <- paste0("n", seq_len(120))
  g <- nm_largest_component(g)
  d <- nm_distances(g, threads = 1)
  expect_equal(as.matrix(d), igraph::distances(g), tolerance = 1e-6)
  expect_equal(dim(d), c(igraph::vcount(g), igraph::vcount(g)))
})

test_that("weighted distances agree with igraph", {
  set.seed(7)
  g <- igraph::sample_gnp(80, 0.08)
  igraph::V(g)$name <- paste0("n", seq_len(80))
  g <- nm_largest_component(g)
  igraph::E(g)$weight <- runif(igraph::ecount(g), 0.5, 3)
  d <- nm_distances(g, weighted = TRUE, threads = 1)
  expect_equal(as.matrix(d), igraph::distances(g), tolerance = 1e-5)
})

test_that("a disconnected graph gives infinite distances", {
  g <- igraph::disjoint_union(igraph::make_ring(5), igraph::make_ring(4))
  igraph::V(g)$name <- LETTERS[seq_len(9)]
  d <- nm_distances(g, threads = 1)
  m <- as.matrix(d)
  expect_true(is.infinite(m["A", "F"]))
  expect_equal(m["A", "B"], 1)
})

test_that("saving and reloading preserves the matrix", {
  g <- igraph::make_ring(20)
  igraph::V(g)$name <- paste0("v", seq_len(20))
  d <- nm_distances(g, threads = 1)
  f <- tempfile(fileext = ".nmdist")
  on.exit(unlink(c(f, paste0(f, ".meta"))), add = TRUE)
  nm_write_distances(d, f)
  d2 <- nm_read_distances(f)
  expect_equal(as.matrix(d), as.matrix(d2))
  expect_identical(d2$nodes, d$nodes)
  expect_identical(d2$metric, d$metric)
})

test_that("an external matrix is imported as is", {
  g <- igraph::make_ring(10)
  igraph::V(g)$name <- LETTERS[seq_len(10)]
  m <- igraph::distances(g)
  d <- nm_distances_from_matrix(m, metric = "saltos")
  expect_equal(as.matrix(d), m)
  expect_identical(d$metric, "saltos")
})

test_that("nm_distances_from_matrix preserves asymmetry", {
  m <- matrix(c(0, 1,
                5, 0), 2, 2, byrow = TRUE,
              dimnames = list(c("a", "b"), c("a", "b")))
  d <- nm_distances_from_matrix(m)
  expect_equal(as.matrix(d), m)
  expect_equal(as.matrix(d)["a", "b"], 1)
  expect_equal(as.matrix(d)["b", "a"], 5)
  expect_equal(nm_amspl(d, "a", "b"), 1)
  expect_equal(nm_amspl(d, "b", "a"), 5)
})

test_that("invalid input is rejected", {
  g <- igraph::make_ring(5)
  expect_error(nm_distances("not a graph"), "igraph")
  expect_error(nm_distances(g, weighted = TRUE), "weight")
  m <- matrix(1:6, 2, 3)
  expect_error(nm_distances_from_matrix(m), "square")
})

test_that("as.matrix accepts subsets and warns about missing nodes", {
  g <- igraph::make_ring(10)
  igraph::V(g)$name <- LETTERS[seq_len(10)]
  d <- nm_distances(g, threads = 1)
  sub <- as.matrix(d, rows = c("A", "B"), cols = c("C", "D"))
  expect_equal(dim(sub), c(2L, 2L))
  expect_equal(sub["A", "C"], 2)
  expect_warning(.nm_index(c("A", "ZZZ"), d$nodes, "x"), "are not in the network")
})
