#' Mayor componente conexa inducida por un conjunto de nodos
#'
#' Extrae el subgrafo que forman los nodos indicados y devuelve su mayor
#' componente conexa, es decir el modulo de enfermedad en el sentido de
#' Menche et al. (2015).
#'
#' @param graph Un grafo de igraph.
#' @param nodes Nombres de los nodos del conjunto.
#'
#' @return Un grafo de igraph.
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

#' Significancia del tamano de la mayor componente conexa
#'
#' Contrasta el tamano observado de la mayor componente conexa inducida por un
#' conjunto de nodos con el de conjuntos aleatorios del mismo tamano y la misma
#' distribucion de grados. Un valor de z alto indica que los nodos se agrupan en
#' una region concreta de la red, condicion que suele exigirse antes de
#' interpretar la proximidad.
#'
#' @inheritParams nm_lcc
#' @param null_model Nombre del modelo nulo o un objeto de [nm_null_model()].
#' @param n_iter Numero de conjuntos aleatorios.
#' @param bin_size Nodos minimos por grupo, si `null_model` es un nombre.
#' @param pseudocount Si es `TRUE`, el valor p lleva la correccion `+1`.
#' @param seed Semilla entera; si es `NULL` se toma del generador de R.
#' @param threads Numero de hilos. Vea [nm_threads()].
#'
#' @return Un objeto `nm_result`. El valor p es de cola superior.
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
  if (n_iter < 1) stop("`n_iter` debe ser 1 o mayor.", call. = FALSE)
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
