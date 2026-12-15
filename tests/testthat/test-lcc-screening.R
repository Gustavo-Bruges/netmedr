test_that("el tamano del LCC coincide con igraph", {
  set.seed(21)
  g <- igraph::sample_gnp(200, 0.05)
  igraph::V(g)$name <- paste0("n", seq_len(200))
  nodes <- igraph::V(g)$name[1:40]
  sub <- igraph::induced_subgraph(g, nodes)
  expect_equal(igraph::vcount(nm_lcc(g, nodes)), max(igraph::components(sub)$csize))
})

test_that("un modulo conexo da un LCC significativo", {
  set.seed(22)
  dense <- igraph::sample_gnp(30, 0.5)
  rest <- igraph::sample_gnp(270, 0.02)
  g <- igraph::disjoint_union(dense, rest)
  g <- igraph::add_edges(g, c(1, 31, 2, 45, 3, 60))
  igraph::V(g)$name <- paste0("n", seq_len(300))
  mod <- paste0("n", 1:30)
  r <- nm_lcc_significance(g, mod, n_iter = 200, bin_size = 30, seed = 1,
                           threads = 1)
  expect_gt(r$z, 2)
  expect_lt(r$p_value, 0.05)
  expect_equal(r$observed, 30)
  expect_equal(r$relative_lcc, 1)
})

test_that("el valor p del LCC es de cola superior", {
  set.seed(23)
  g <- igraph::sample_gnp(200, 0.05)
  igraph::V(g)$name <- paste0("n", seq_len(200))
  r <- nm_lcc_significance(g, paste0("n", 1:20), n_iter = 100, bin_size = 20,
                           seed = 3, threads = 1)
  expect_equal(r$p_value, (1 + sum(r$null >= r$observed)) / 101)
})

test_that("el cribado devuelve una fila por par y ajusta los valores p", {
  set.seed(24)
  g <- igraph::sample_gnp(250, 0.04)
  igraph::V(g)$name <- paste0("n", seq_len(250))
  g <- nm_largest_component(g)
  d <- nm_distances(g, threads = 1)
  nodes <- igraph::V(g)$name
  res <- nm_screening(g, d,
                      targets = list(f1 = nodes[1:5], f2 = nodes[6:10],
                                     f3 = nodes[11:15]),
                      sources = list(e1 = nodes[30:60], e2 = nodes[70:100]),
                      n_iter = 100, bin_size = 20, seed = 4, threads = 1)
  expect_equal(nrow(res), 6L)
  expect_true(all(c("target", "source", "n_overlap", "z", "p_value",
                    "p_adjusted") %in% names(res)))
  expect_equal(res$p_adjusted, p.adjust(res$p_value, "BH")[order(order(res$z))],
               tolerance = 1e-12)
  expect_true(all(diff(res$z) >= 0))
})

test_that("el cribado reproduce los valores de nm_proximity par a par", {
  set.seed(25)
  g <- igraph::sample_gnp(200, 0.05)
  igraph::V(g)$name <- paste0("n", seq_len(200))
  g <- nm_largest_component(g)
  d <- nm_distances(g, threads = 1)
  nodes <- igraph::V(g)$name
  nm <- nm_null_model(g, "degree_binning", bin_size = 20)
  res <- nm_screening(g, d, targets = list(f1 = nodes[1:5]),
                      sources = list(e1 = nodes[20:50]),
                      null_model = nm, n_iter = 100, seed = 6, threads = 1)
  # Misma semilla derivada que usa el cribado para el primer par.
  pair_seed <- (6 + 1 * 2654435761) %% 2^52
  direct <- nm_proximity(g, d, nodes[1:5], nodes[20:50], null_model = nm,
                         n_iter = 100, seed = pair_seed, threads = 1)
  expect_equal(res$observed[1], direct$observed)
  expect_equal(res$z[1], direct$z)
})

test_that("el cribado por separacion omite los conjuntos demasiado pequenos", {
  set.seed(26)
  g <- igraph::sample_gnp(200, 0.05)
  igraph::V(g)$name <- paste0("n", seq_len(200))
  g <- nm_largest_component(g)
  d <- nm_distances(g, threads = 1)
  nodes <- igraph::V(g)$name
  res <- nm_screening(g, d, targets = list(uno = nodes[1], varios = nodes[2:20]),
                      sources = list(e1 = nodes[30:60]), score = "separation",
                      n_iter = 50, bin_size = 20, seed = 7, threads = 1)
  expect_equal(nrow(res), 2L)
  expect_true(any(is.na(res$z)))
  expect_true(any(!is.na(res$z)))
})

test_that("el cribado valida sus entradas", {
  g <- igraph::make_ring(20)
  igraph::V(g)$name <- paste0("n", seq_len(20))
  d <- nm_distances(g, threads = 1)
  expect_error(nm_screening(g, d, targets = list(paste0("n", 1:3)),
                            sources = list(a = paste0("n", 5:8))),
               "lista con nombres")
})
