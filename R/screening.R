#' Cribado de muchos pares de conjuntos
#'
#' Calcula la proximidad o la separacion entre cada par formado por un elemento
#' de `targets` y uno de `sources`, y corrige los valores p por comparaciones
#' multiples. Es la funcion pensada para el cribado masivo: miles de pares de
#' farmaco y enfermedad sobre una matriz de distancias calculada una sola vez.
#'
#' La correccion por comparaciones multiples no aparece en NetMedPy, que
#' devuelve los valores p sin ajustar. Con cientos o miles de pares, ese ajuste
#' cambia que resultados se consideran significativos.
#'
#' @param graph Un grafo de igraph.
#' @param dist Matriz de distancias de [nm_distances()].
#' @param targets Lista con nombre de conjuntos de nodos (por ejemplo, dianas de
#'   cada farmaco).
#' @param sources Lista con nombre de conjuntos de nodos (por ejemplo, genes de
#'   cada enfermedad).
#' @param score `"proximity"` o `"separation"`.
#' @param null_model Nombre del modelo nulo o un objeto de [nm_null_model()]. Se
#'   construye una sola vez y se reutiliza en todos los pares.
#' @param n_iter Numero de conjuntos aleatorios por par.
#' @param bin_size Nodos minimos por grupo, si `null_model` es un nombre.
#' @param symmetric Si es `TRUE`, promedia las dos direcciones de la proximidad.
#' @param exclude_self Si es `TRUE`, excluye los pares de un nodo consigo mismo.
#' @param pseudocount Si es `TRUE`, el valor p lleva la correccion `+1`.
#' @param p_adjust Metodo de [stats::p.adjust()]; `"none"` lo desactiva.
#' @param seed Semilla entera; si es `NULL` se toma del generador de R. Cada par
#'   recibe una semilla derivada de ella, de modo que el resultado no depende
#'   del orden ni del numero de hilos.
#' @param threads Numero de hilos. Vea [nm_threads()].
#' @param verbose Si es `TRUE`, muestra el avance.
#'
#' @return Un `data.frame` con una fila por par: nombres, tamanos de conjunto,
#'   cuantos nodos comparten los dos conjuntos (`n_overlap`), el valor
#'   observado, la media y la desviacion del nulo, z, los valores p y el valor p
#'   ajustado. Un `n_overlap` alto con `exclude_self = FALSE` indica que la
#'   puntuacion la dominan pares a distancia 0.
#' @examples
#' set.seed(1)
#' g <- igraph::sample_gnp(300, 0.03)
#' igraph::V(g)$name <- paste0("n", 1:300)
#' g <- nm_largest_component(g)
#' d <- nm_distances(g, threads = 1)
#' nm_screening(g, d,
#'              targets = list(f1 = igraph::V(g)$name[1:5],
#'                             f2 = igraph::V(g)$name[6:10]),
#'              sources = list(e1 = igraph::V(g)$name[20:40],
#'                             e2 = igraph::V(g)$name[50:70]),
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
    stop("`graph` y `dist` no corresponden a la misma red.", call. = FALSE)
  if (!is.list(targets) || is.null(names(targets)))
    stop("`targets` debe ser una lista con nombres.", call. = FALSE)
  if (!is.list(sources) || is.null(names(sources)))
    stop("`sources` debe ser una lista con nombres.", call. = FALSE)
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
    # Semilla propia por par, estable frente al orden y al numero de hilos.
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
