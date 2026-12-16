test_that("degree_match groups nodes of identical degree", {
  set.seed(3)
  g <- igraph::sample_gnp(150, 0.06)
  igraph::V(g)$name <- paste0("n", seq_len(150))
  nm <- nm_null_model(g, "degree_match")
  deg <- igraph::degree(g)
  for (b in nm$buckets) expect_equal(length(unique(deg[b])), 1L)
  # cada nodo pertenece a su propio grupo
  for (k in seq_along(nm$bucket_of))
    expect_true(k %in% nm$buckets[[nm$bucket_of[k]]])
})

test_that("degree_binning respects the minimum size and is consistent", {
  set.seed(4)
  g <- igraph::sample_pa(500, m = 2, directed = FALSE)
  igraph::V(g)$name <- paste0("n", seq_len(500))
  nm <- nm_null_model(g, "degree_binning", bin_size = 50)
  expect_true(all(lengths(nm$buckets) >= 50))
  # The NetMedPy defect fixed here: every node must sit in the group bucket_of
  # points it to, including when its degree closes an interval.
  for (k in seq_along(nm$bucket_of))
    expect_true(k %in% nm$buckets[[nm$bucket_of[k]]])
  # The degrees of a group are consecutive and are not split across groups.
  deg <- igraph::degree(g)
  assign <- tapply(nm$bucket_of, deg, function(x) length(unique(x)))
  expect_true(all(assign == 1L))
})

test_that("uniform puts every node in one group", {
  g <- igraph::make_ring(20)
  igraph::V(g)$name <- paste0("v", seq_len(20))
  nm <- nm_null_model(g, "uniform")
  expect_length(nm$buckets, 1L)
  expect_length(nm$buckets[[1]], 20L)
})

test_that("strength_binning needs weights", {
  g <- igraph::make_ring(20)
  igraph::V(g)$name <- paste0("v", seq_len(20))
  expect_error(nm_null_model(g, "strength_binning"), "weight")
  igraph::E(g)$weight <- 1
  expect_s3_class(nm_null_model(g, "strength_binning", bin_size = 5), "nm_null")
})

test_that("the custom model validates its candidates", {
  g <- igraph::make_ring(4)
  igraph::V(g)$name <- LETTERS[seq_len(4)]
  cand <- list(A = c("A", "B"), B = c("A", "B"), C = c("C", "D"), D = c("C", "D"))
  nm <- nm_null_custom(cand, g)
  expect_s3_class(nm, "nm_null")
  expect_error(nm_null_custom(cand[1:2], g), "Candidates are missing")
})

test_that("a null model from another network is rejected", {
  g1 <- igraph::make_ring(10)
  igraph::V(g1)$name <- LETTERS[seq_len(10)]
  g2 <- igraph::make_ring(10)
  igraph::V(g2)$name <- letters[seq_len(10)]
  nm <- nm_null_model(g1, "uniform")
  d2 <- nm_distances(g2, threads = 1)
  expect_error(
    nm_proximity(g2, d2, c("a", "b"), c("e", "f"), null_model = nm, n_iter = 10,
                 threads = 1),
    "different network")
})
