#' Modelos nulos por grado
#'
#' Construye los grupos de nodos intercambiables que usan [nm_proximity()],
#' [nm_separation()], [nm_lcc_significance()] y [nm_screening()]. Cada nodo del
#' conjunto observado se sustituye por otro de su mismo grupo, de modo que la
#' muestra aleatoria conserva la distribucion de grados.
#'
#' Modelos disponibles:
#' \describe{
#'   \item{`degree_match`}{Grado exacto. Es el mas estricto, pero en redes con
#'     nodos muy conectados un grado puede tener un solo nodo, que entonces se
#'     sustituye por si mismo.}
#'   \item{`degree_binning`}{Agrupa grados contiguos hasta reunir al menos
#'     `bin_size` nodos. Es el modelo recomendado para interactomas.}
#'   \item{`strength_binning`}{Como el anterior, pero sobre la fuerza (suma de
#'     pesos) en vez del grado. Requiere un atributo de arista `weight`.}
#'   \item{`uniform`}{Todos los nodos en un solo grupo, sin control de grado.}
#' }
#'
#' A diferencia de NetMedPy, los grupos se construyen asignando nodos
#' directamente a su grupo, no mediante un diccionario de grado a grupo. Eso
#' evita el desajuste por el que un nodo cuyo grado cierra un intervalo se
#' muestrea del intervalo siguiente.
#'
#' @param graph Un grafo de igraph.
#' @param model Nombre del modelo nulo.
#' @param bin_size Numero minimo de nodos por grupo en los modelos con
#'   agrupamiento.
#'
#' @return Un objeto de clase `nm_null`.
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
  if (!inherits(graph, "igraph")) stop("`graph` debe ser un objeto de igraph.", call. = FALSE)
  nodes <- .nm_names(graph)
  n <- length(nodes)
  if (bin_size < 1) stop("`bin_size` debe ser 1 o mayor.", call. = FALSE)

  if (model == "uniform") {
    return(.nm_null(rep(1L, n), list(seq_len(n)), nodes, model, bin_size))
  }

  value <- switch(model,
    degree_match = igraph::degree(graph),
    degree_binning = igraph::degree(graph),
    strength_binning = {
      if (!"weight" %in% igraph::edge_attr_names(graph))
        stop("`strength_binning` requiere un atributo de arista 'weight'.", call. = FALSE)
      igraph::strength(graph)
    })

  if (model == "degree_match") {
    f <- factor(value)
    bucket_of <- as.integer(f)
    buckets <- split(seq_len(n), f)
    names(buckets) <- NULL
  } else {
    # Agrupa valores contiguos hasta reunir al menos bin_size nodos. El ultimo
    # grupo incompleto se fusiona con el anterior, de modo que ningun grupo
    # queda por debajo de bin_size (salvo si la red entera es mas pequena).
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

#' Modelo nulo definido por el usuario
#'
#' Para cada nodo se indica la lista de nodos por los que puede sustituirse.
#' Sirve, por ejemplo, para restringir el muestreo a proteinas con un numero
#' comparable de publicaciones, y asi controlar el sesgo de estudio.
#'
#' @param candidates Lista con nombre: cada elemento es un vector de nombres de
#'   nodo admisibles para el nodo que da nombre al elemento.
#' @param graph Un grafo de igraph, para validar los nombres.
#'
#' @return Un objeto de clase `nm_null`.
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
  if (is.null(names(candidates))) stop("`candidates` debe ser una lista con nombres.", call. = FALSE)
  missing <- setdiff(nodes, names(candidates))
  if (length(missing))
    stop("Faltan candidatos para ", length(missing), " nodos, entre ellos: ",
         paste(utils::head(missing, 5), collapse = ", "), call. = FALSE)
  buckets <- vector("list", n)
  for (k in seq_len(n)) {
    idx <- match(as.character(candidates[[nodes[k]]]), nodes)
    idx <- idx[!is.na(idx)]
    if (!length(idx))
      stop("El nodo '", nodes[k], "' no tiene ningun candidato presente en la red.", call. = FALSE)
    buckets[[k]] <- idx
  }
  .nm_null(seq_len(n), buckets, nodes, "custom", NA_integer_)
}

#' @exportS3Method base::print
print.nm_null <- function(x, ...) {
  sz <- lengths(x$buckets)
  cat("<nm_null>", x$model, "|", length(x$buckets), "grupos para",
      length(x$nodes), "nodos\n")
  cat("tamano de grupo: minimo", min(sz), "| mediana", stats::median(sz),
      "| maximo", max(sz), "\n")
  if (min(sz) == 1L)
    cat("AVISO:", sum(sz == 1L), "grupos tienen un solo nodo, que solo puede",
        "sustituirse por si mismo.\n")
  invisible(x)
}

# Los grupos se guardan con indices de base 1 en R y se convierten a base 0
# justo antes de entrar en C++.
.nm_buckets0 <- function(null_model) {
  lapply(null_model$buckets, function(b) as.integer(b - 1L))
}

# Comprueba que el modelo nulo corresponde a la misma red.
.nm_match_null <- function(null_model, nodes, graph, bin_size) {
  if (is.null(null_model)) return(NULL)
  if (is.character(null_model)) {
    return(nm_null_model(graph, null_model, bin_size = bin_size))
  }
  if (!inherits(null_model, "nm_null"))
    stop("`null_model` debe ser el nombre de un modelo o un objeto de nm_null_model().", call. = FALSE)
  if (!identical(null_model$nodes, nodes))
    stop("El modelo nulo se construyo sobre otra red (los nodos no coinciden).", call. = FALSE)
  null_model
}
