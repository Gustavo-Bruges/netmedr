# Implementaciones densas de referencia, escritas solo con R y algebra lineal
# directa, para contrastar los nucleos iterativos y espectrales de C++.
# Reproducen las formulas de NetMedPy: inversa densa para el paseo aleatorio y
# exponencial de matriz para la comunicabilidad.

dense_adj <- function(g, weighted = FALSE) {
  n <- igraph::vcount(g)
  a <- matrix(0, n, n)
  el <- igraph::as_edgelist(g, names = FALSE)
  w <- if (weighted) igraph::E(g)$weight else rep(1, nrow(el))
  a[el] <- w
  a[el[, 2:1, drop = FALSE]] <- w
  dimnames(a) <- list(igraph::V(g)$name, igraph::V(g)$name)
  a
}

to_distance <- function(m) {
  l <- log(m)
  1 - (l - min(l)) / (max(l) - min(l))
}

ref_rwr <- function(a, restart = 0.2) {
  cs <- colSums(a); cs[cs == 0] <- 1
  tm <- sweep(a, 2, cs, "/")
  m <- restart * solve(diag(nrow(a)) - (1 - restart) * tm)
  out <- t(m)
  dimnames(out) <- dimnames(a)
  out
}

ref_expm <- function(m) {
  e <- eigen(m, symmetric = TRUE)
  out <- e$vectors %*% diag(exp(e$values)) %*% t(e$vectors)
  dimnames(out) <- dimnames(m)
  out
}

diffusion_graph <- function(n = 60, p = 0.12, seed = 77) {
  set.seed(seed)
  g <- igraph::sample_gnp(n, p)
  igraph::V(g)$name <- paste0("n", seq_len(n))
  nm_largest_component(g)
}

test_that("el paseo aleatorio coincide con la inversa densa", {
  g <- diffusion_graph()
  a <- dense_adj(g)
  d <- nm_distances(g, "random_walk", tol = 1e-12, threads = 1)
  expect_equal(as.matrix(d), to_distance(ref_rwr(a)), tolerance = 1e-4)
  expect_identical(d$metric, "random_walk")
})

test_that("la probabilidad de reinicio cambia el resultado y se respeta", {
  g <- diffusion_graph()
  a <- dense_adj(g)
  for (cc in c(0.1, 0.5)) {
    d <- nm_distances(g, "random_walk", restart = cc, tol = 1e-12, threads = 1)
    expect_equal(as.matrix(d), to_distance(ref_rwr(a, cc)), tolerance = 1e-4)
  }
  d1 <- nm_distances(g, "random_walk", restart = 0.1, tol = 1e-12, threads = 1)
  d2 <- nm_distances(g, "random_walk", restart = 0.5, tol = 1e-12, threads = 1)
  expect_false(isTRUE(all.equal(as.matrix(d1), as.matrix(d2), tolerance = 1e-3)))
  expect_error(nm_distances(g, "random_walk", restart = 0, threads = 1), "entre 0 y 1")
  expect_error(nm_distances(g, "random_walk", restart = 1, threads = 1), "entre 0 y 1")
})

test_that("el paseo aleatorio sesgado coincide con la referencia densa", {
  g <- diffusion_graph()
  a <- dense_adj(g)
  m <- ref_rwr(a)
  b <- sweep(m, 2, igraph::degree(g), "/")
  b <- b / rowSums(b)
  d <- nm_distances(g, "biased_random_walk", tol = 1e-12, threads = 1)
  expect_equal(as.matrix(d), to_distance(b), tolerance = 1e-4)
  expect_identical(d$metric, "biased_random_walk")
})

test_that("la comunicabilidad coincide con la exponencial de matriz", {
  g <- diffusion_graph()
  a <- dense_adj(g)
  d <- nm_distances(g, "communicability", threads = 1)
  expect_equal(as.matrix(d), to_distance(ref_expm(a)), tolerance = 1e-4)
  # Con 60 nodos se diagonaliza entera, asi que el desarrollo no se trunca.
  expect_equal(d$info$n_eigen_available, igraph::vcount(g))
})

test_that("la comunicabilidad normalizada coincide con su referencia", {
  g <- diffusion_graph()
  a <- dense_adj(g)
  s <- 1 / sqrt(igraph::degree(g))
  norm_a <- diag(s) %*% a %*% diag(s)
  dimnames(norm_a) <- dimnames(a)
  d <- nm_distances(g, "communicability_normalized", tol = 1e-14, threads = 1)
  expect_equal(as.matrix(d), to_distance(ref_expm(norm_a)), tolerance = 1e-4)
})

test_that("la via espectral y la densa concuerdan en la misma red", {
  # Con separacion espectral amplia bastan unos pocos autovalores, de modo que
  # truncar el desarrollo da el mismo resultado que diagonalizar entero.
  set.seed(91)
  hub <- igraph::make_star(150, mode = "undirected")
  extra <- igraph::sample_gnp(150, 0.03)
  g <- igraph::simplify(igraph::union(hub, extra))
  igraph::V(g)$name <- paste0("n", seq_len(150))
  g <- nm_largest_component(g)
  densa <- as.matrix(nm_distances(g, "communicability", dense_max = 1000,
                                  threads = 1))
  espectral <- as.matrix(suppressWarnings(
    nm_distances(g, "communicability", dense_max = 10, n_eigen = 12,
                 threads = 1)))
  expect_equal(densa, espectral, tolerance = 1e-4)
})

test_that("se avisa de que la comunicabilidad degenera a rango 1", {
  # Una estrella grande tiene una separacion espectral enorme, igual que un
  # interactoma dominado por nodos muy conectados.
  g <- igraph::make_star(4000, mode = "undirected")
  igraph::V(g)$name <- paste0("n", seq_len(4000))
  expect_warning(d <- nm_distances(g, "communicability", threads = 1),
                 "rango 1")
  expect_equal(d$info$n_eigen_used, 1L)
})

test_that("todas las metricas dan distancias en el intervalo cero a uno", {
  g <- diffusion_graph()
  for (mt in c("random_walk", "biased_random_walk", "communicability",
               "communicability_normalized")) {
    m <- as.matrix(nm_distances(g, mt, threads = 1))
    expect_true(all(m >= 0 & m <= 1), info = mt)
    expect_true(all(is.finite(m)), info = mt)
    expect_equal(min(m), 0, info = mt)
    expect_equal(max(m), 1, info = mt)
  }
})

test_that("las metricas de difusion funcionan con proximidad y cribado", {
  g <- diffusion_graph()
  nodes <- igraph::V(g)$name
  for (mt in c("random_walk", "communicability_normalized")) {
    d <- nm_distances(g, mt, threads = 1)
    r <- nm_proximity(g, d, nodes[1:4], nodes[20:40], n_iter = 100,
                      bin_size = 15, seed = 1, threads = 1)
    expect_true(is.finite(r$z))
    expect_identical(r$metric, mt)
  }
})

test_that("el resultado no depende del numero de hilos", {
  g <- diffusion_graph(120, 0.08, seed = 5)
  for (mt in c("random_walk", "communicability_normalized")) {
    a <- as.matrix(nm_distances(g, mt, tol = 1e-12, threads = 1))
    b <- as.matrix(nm_distances(g, mt, tol = 1e-12, threads = 2))
    expect_equal(a, b, info = mt)
  }
})

test_that("se rechazan las redes dirigidas y se avisa de los pesos", {
  g <- igraph::make_ring(10, directed = TRUE)
  igraph::V(g)$name <- LETTERS[1:10]
  expect_error(nm_distances(g, "random_walk", threads = 1), "no dirigidas")
  gw <- igraph::make_ring(10)
  igraph::V(gw)$name <- LETTERS[1:10]
  igraph::E(gw)$weight <- 2
  expect_warning(nm_distances(gw, "random_walk", weighted = TRUE, threads = 1),
                 "afinidad")
})

test_that("se avisa cuando el paseo aleatorio no converge", {
  g <- diffusion_graph()
  w <- testthat::capture_warnings(
    nm_distances(g, "random_walk", tol = 1e-30, max_iter = 3, threads = 1))
  expect_match(w, "no alcanzaron la tolerancia", all = FALSE)
})

test_that("una red inconexa manda los pares inalcanzables a la distancia maxima", {
  g <- igraph::disjoint_union(igraph::sample_gnp(30, 0.2),
                              igraph::sample_gnp(30, 0.2))
  igraph::V(g)$name <- paste0("n", seq_len(60))
  d <- suppressWarnings(nm_distances(g, "random_walk", threads = 1))
  m <- as.matrix(d)
  expect_equal(m["n1", "n40"], 1)
  expect_lt(m["n1", "n2"], 1)
})
