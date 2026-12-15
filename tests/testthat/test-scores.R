# Implementaciones de referencia escritas solo con R, para contrastar el
# nucleo en C++ con las formulas publicadas.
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

test_that("AMSPL coincide con la formula publicada", {
  g <- make_graph()
  d <- nm_distances(g, threads = 1)
  m <- as.matrix(d)
  nodes <- igraph::V(g)$name
  tset <- nodes[1:7]
  sset <- nodes[30:60]
  expect_equal(nm_amspl(d, tset, sset), ref_amspl(m, tset, sset))
})

test_that("exclude_self cambia el resultado solo si los conjuntos se solapan", {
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

test_that("la separacion coincide con la formula de Menche", {
  g <- make_graph()
  d <- nm_distances(g, threads = 1)
  m <- as.matrix(d)
  nodes <- igraph::V(g)$name
  a <- nodes[1:15]; b <- nodes[40:70]
  expect_equal(nm_separation(g, d, a, b, significance = FALSE),
               ref_separation(m, a, b))
})

test_that("la separacion de un conjunto consigo mismo es negativa", {
  g <- make_graph()
  d <- nm_distances(g, threads = 1)
  a <- igraph::V(g)$name[1:20]
  expect_lt(nm_separation(g, d, a, a, significance = FALSE), 1e-8)
})

test_that("el resultado no depende del numero de hilos", {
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

test_that("set.seed reproduce el resultado y semillas distintas lo cambian", {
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

test_that("la proximidad simetrica promedia las dos direcciones", {
  m <- matrix(c(0, 1, 4, 3,
                1, 0, 2, 5,
                4, 2, 0, 1,
                3, 5, 1, 0), 4, 4, byrow = TRUE,
              dimnames = list(LETTERS[1:4], LETTERS[1:4]))
  d <- nm_distances_from_matrix(m)
  expect_equal(nm_amspl(d, c("A", "B"), c("C", "D")), mean(c(3, 2)))
  expect_equal(nm_amspl(d, c("C", "D"), c("A", "B")), mean(c(2, 3)))
})

test_that("el valor p nunca es cero con la correccion mas uno", {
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

test_that("se avisa cuando los dos conjuntos se solapan", {
  # El caso de la vitamina D: muchas dianas son a la vez genes de la
  # enfermedad, asi que la AMSPL cuenta sobre todo pares a distancia 0.
  g <- make_graph()
  d <- nm_distances(g, threads = 1)
  nodes <- igraph::V(g)$name
  expect_warning(
    r <- nm_proximity(g, d, nodes[1:5], nodes[1:30], n_iter = 50, bin_size = 20,
                      seed = 1, threads = 1),
    "estan tambien en")
  expect_equal(r$n_overlap, 5L)
  expect_silent(
    nm_proximity(g, d, nodes[1:5], nodes[40:70], n_iter = 50, bin_size = 20,
                 seed = 1, threads = 1))
  # Sin solapamiento no hay aviso ni correccion que aplicar.
  r2 <- nm_proximity(g, d, nodes[1:5], nodes[40:70], n_iter = 50,
                     bin_size = 20, seed = 1, threads = 1)
  expect_equal(r2$n_overlap, 0L)
})

test_that("dos conjuntos contiguos estan mas cerca que los aleatorios", {
  # En un anillo largo, dos tramos contiguos distan unos pocos saltos, mientras
  # que conjuntos aleatorios del mismo tamano y grado se reparten por todo el
  # anillo. El valor de z debe ser muy negativo.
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

test_that("dos conjuntos dispersos no se distinguen del azar", {
  # Control negativo: nodos tomados al azar del anillo deben dar un valor p
  # alto, porque el conjunto observado es uno mas de la distribucion nula.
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

test_that("los valores del nulo caen dentro del rango de distancias reales", {
  # Prueba de regresion: los grupos del modelo nulo se pasan a C++ en base 0.
  # Si se pasaran en base 1, el nucleo leeria fuera de la matriz y devolveria
  # valores imposibles, como distancias negativas.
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

test_that("el nulo muestrea los nodos que indica el modelo", {
  # Con un modelo que fija cada nodo a si mismo, el nulo debe reproducir
  # exactamente el valor observado.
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

test_that("se avisa de las redes inconexas", {
  g <- igraph::disjoint_union(igraph::sample_gnp(40, 0.2), igraph::sample_gnp(40, 0.2))
  igraph::V(g)$name <- paste0("n", seq_len(80))
  d <- nm_distances(g, threads = 1)
  expect_warning(
    nm_proximity(g, d, paste0("n", 1:5), paste0("n", 10:20), n_iter = 20,
                 bin_size = 10, threads = 1),
    "componentes conexas")
})

test_that("se rechazan los argumentos invalidos", {
  g <- make_graph()
  d <- nm_distances(g, threads = 1)
  nodes <- igraph::V(g)$name
  expect_error(nm_proximity(g, d, nodes[1:5], nodes[10:20], n_iter = 0, threads = 1),
               "n_iter")
  expect_error(nm_proximity(g, "no es dist", nodes[1:5], nodes[10:20]), "nm_distances")
  expect_error(nm_separation(g, d, nodes[1], nodes[2], significance = FALSE),
               "al menos 2 nodos")
})
