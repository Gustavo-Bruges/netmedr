#' Numero de hilos que usa netmedr
#'
#' Devuelve el valor de la opcion `netmedr.threads`. El valor por defecto es 2,
#' el maximo que permiten las comprobaciones de CRAN. En una maquina propia
#' conviene subirlo con `options(netmedr.threads = parallel::detectCores())`.
#'
#' @return Un entero: el numero de hilos.
#' @examples
#' nm_threads()
#' @export
nm_threads <- function() {
  as.integer(getOption("netmedr.threads", 2L))
}

#' Comprueba si netmedr se compilo con OpenMP
#'
#' Sin OpenMP el paquete funciona, pero siempre con un solo hilo.
#'
#' @return `TRUE` si hay soporte de OpenMP.
#' @examples
#' nm_has_openmp()
#' @export
nm_has_openmp <- function() .nm_has_openmp()

# Convierte un grafo de igraph a formato CSR con indices de base 0. Se
# construye desde la lista de aristas para no depender de clases de matriz
# dispersa.
.nm_csr <- function(graph, weighted = FALSE) {
  if (!inherits(graph, "igraph")) stop("`graph` debe ser un objeto de igraph.", call. = FALSE)
  n <- igraph::vcount(graph)
  if (n == 0L) stop("El grafo no tiene nodos.", call. = FALSE)
  w <- NULL
  if (weighted) {
    if (!"weight" %in% igraph::edge_attr_names(graph))
      stop("`weighted = TRUE` requiere un atributo de arista llamado 'weight'.", call. = FALSE)
    w <- igraph::E(graph)$weight
    if (anyNA(w) || any(w <= 0))
      stop("Los pesos deben ser positivos y sin NA. Se interpretan como distancias: a menor peso, mayor cercania.", call. = FALSE)
  }
  el <- igraph::as_edgelist(graph, names = FALSE)
  if (nrow(el) == 0L) {
    return(list(p = integer(n + 1L), i = integer(0), x = numeric(0),
                n = as.integer(n), names = .nm_names(graph)))
  }
  if (igraph::is_directed(graph)) {
    from <- el[, 1L]; to <- el[, 2L]
  } else {
    from <- c(el[, 1L], el[, 2L]); to <- c(el[, 2L], el[, 1L])
    if (weighted) w <- c(w, w)
  }
  ord <- order(from)
  from <- from[ord]; to <- to[ord]
  if (weighted) w <- w[ord]
  list(p = as.integer(c(0L, cumsum(tabulate(from, nbins = n)))),
       i = as.integer(to - 1L),
       x = if (weighted) as.numeric(w) else numeric(0),
       n = as.integer(n), names = .nm_names(graph))
}

.nm_names <- function(graph) {
  nm <- igraph::vertex_attr(graph, "name")
  if (is.null(nm)) as.character(seq_len(igraph::vcount(graph))) else as.character(nm)
}

#' Matriz de distancias entre todos los pares de nodos
#'
#' Calcula de una vez las distancias entre todos los pares de nodos y las
#' guarda en memoria como `float` de 4 bytes. Las funciones de proximidad,
#' separacion y cribado la reutilizan en cada iteracion del modelo nulo, que es
#' lo que hace viable el cribado a gran escala.
#'
#' El objeto que devuelve es un puntero a memoria de C++: **no sobrevive al
#' cierre de la sesion de R ni a `save()`**. Para conservarlo entre sesiones use
#' [nm_write_distances()] y [nm_read_distances()].
#'
#' La memoria que ocupa es `4 * n^2` bytes: unos 1,4 GB para 18.600 nodos.
#'
#' @section Metricas:
#' \describe{
#'   \item{`shortest_path`}{Numero de saltos, o suma de pesos si
#'     `weighted = TRUE`. Es la metrica clasica de la medicina de redes.}
#'   \item{`random_walk`}{Paseo aleatorio con reinicio: la fila de cada nodo es
#'     la masa de probabilidad que recibe el resto cuando el paseo reinicia
#'     siempre en el. Recoge que haya muchos caminos, no solo el mas corto.}
#'   \item{`biased_random_walk`}{Como el anterior, pero dividiendo por el grado
#'     del nodo de destino, lo que penaliza a los nodos muy conectados.}
#'   \item{`communicability`}{`exp(A)`, segun Estrada y Hatano (2008), que pesa
#'     los caminos de longitud k por `1/k!`. **Degenera en redes grandes**: vea
#'     la seccion siguiente.}
#'   \item{`communicability_normalized`}{`exp(D^-1/2 A D^-1/2)`. Su radio
#'     espectral es 1, de modo que todos los autovalores contribuyen y la
#'     medida conserva informacion sobre los pares de nodos.}
#' }
#' Las tres ultimas producen una cercania que se convierte en distancia con
#' `1 - (log C - min log C) / (max log C - min log C)`, la misma transformacion
#' que usa NetMedPy, de modo que el resultado cae siempre en `[0, 1]`.
#'
#' @section Degeneracion de la comunicabilidad:
#' `exp(A)` crece como `exp(lambda_1)`, y los terminos siguientes pesan
#' `exp(lambda_k - lambda_1)`. En un interactoma con nodos muy conectados esa
#' diferencia es enorme: en el de 18.642 nodos del articulo de NetMedPy,
#' `lambda_1 = 131,3` y `lambda_2 = 92,7`, de modo que el segundo termino pesa
#' `2e-17`, por debajo de la precision de un `double`. La matriz es entonces de
#' rango 1 y la medida se reduce a un producto de centralidades de autovector:
#' dos nodos resultan proximos por ser ambos centrales, aunque no haya ningun
#' camino corto entre ellos. La funcion avisa cuando esto ocurre.
#'
#' @param graph Un grafo de igraph.
#' @param metric Metrica de distancia; vea la seccion Metricas.
#' @param weighted Si es `TRUE`, usa el atributo de arista `weight`. En
#'   `shortest_path` el peso es una distancia, de modo que un valor menor
#'   significa mayor cercania; en las metricas de difusion es una afinidad, de
#'   modo que significa lo contrario. Compruebe cual de las dos cosas miden sus
#'   pesos antes de activarlo.
#' @param restart Probabilidad de reinicio del paseo aleatorio, entre 0 y 1.
#' @param tol Tolerancia de parada de los metodos iterativos.
#' @param max_iter Iteraciones maximas del paseo aleatorio.
#' @param max_terms Terminos maximos de la serie de la comunicabilidad
#'   normalizada.
#' @param n_eigen Autovalores que se calculan para el desarrollo espectral de
#'   la comunicabilidad, cuando la red pasa de `dense_max` nodos.
#' @param dense_max Hasta este numero de nodos la comunicabilidad se obtiene
#'   diagonalizando la matriz entera, lo que la hace exacta tambien cuando los
#'   autovalores estan juntos. Por encima se calculan solo los `n_eigen`
#'   mayores.
#' @param threads Numero de hilos. Vea [nm_threads()].
#'
#' @return Un objeto de clase `nm_dist`.
#' @references
#' Estrada E, Hatano N (2008). Communicability in complex networks.
#'   \emph{Physical Review E} 77:036111. \doi{10.1103/PhysRevE.77.036111}
#'
#' Erten S, Bebek G, Ewing RM, Koyuturk M (2011). DADA: degree-aware algorithms
#'   for network-based disease gene prioritization. \emph{BioData Mining} 4:19.
#'   \doi{10.1186/1756-0381-4-19}
#' @examples
#' g <- igraph::make_ring(10)
#' igraph::V(g)$name <- LETTERS[1:10]
#' nm_distances(g, threads = 1)
#' nm_distances(g, "random_walk", threads = 1)
#' @seealso [nm_distances_from_matrix()] para metricas propias.
#' @export
nm_distances <- function(graph,
                         metric = c("shortest_path", "random_walk",
                                    "biased_random_walk", "communicability",
                                    "communicability_normalized"),
                         weighted = FALSE, restart = 0.2, tol = 1e-8,
                         max_iter = 500L, max_terms = 100L, n_eigen = 8L,
                         dense_max = 1500L, threads = nm_threads()) {
  metric <- match.arg(metric)
  threads <- as.integer(threads)
  csr <- .nm_csr(graph, weighted)
  directed <- igraph::is_directed(graph)
  info <- list()

  if (metric == "shortest_path") {
    label <- if (weighted) "shortest_path_weighted" else "shortest_path"
    ptr <- .nm_apsp(csr$p, csr$i, csr$x, csr$n, weighted, directed, label, threads)
    return(structure(list(ptr = ptr, nodes = csr$names, n = csr$n,
                          metric = label, directed = directed, info = info),
                     class = "nm_dist"))
  }

  if (directed)
    stop("Las metricas de difusion solo admiten redes no dirigidas.", call. = FALSE)
  if (weighted)
    warning("En las metricas de difusion el peso se interpreta como afinidad: ",
            "un valor mayor acerca los nodos, al reves que en `shortest_path`.",
            call. = FALSE)

  if (metric %in% c("random_walk", "biased_random_walk")) {
    r <- .nm_rwr(csr$p, csr$i, csr$x, csr$n, weighted, restart, tol,
                 as.integer(max_iter), threads)
    ptr <- r$ptr
    info$iterations <- r$iterations
    if (r$unconverged > 0)
      warning(r$unconverged, " de ", csr$n, " nodos de partida no alcanzaron la ",
              "tolerancia en ", max_iter, " iteraciones. Suba `max_iter` o ",
              "relaje `tol`.", call. = FALSE)
    if (metric == "biased_random_walk")
      .nm_bias_rows(ptr, .nm_strength(graph, weighted), threads)
  } else if (metric == "communicability") {
    cm <- .nm_communicability(csr, weighted, n_eigen, dense_max, threads)
    ptr <- cm$ptr
    info$n_eigen_used <- cm$n_eigen_used
    info$n_eigen_available <- cm$n_eigen_available
    info$eigenvalues <- cm$eigenvalues
  } else {
    r <- .nm_comm_norm(csr$p, csr$i, csr$x, csr$n, weighted, tol,
                       as.integer(max_terms), threads)
    ptr <- r$ptr
    info$terms <- r$terms
  }

  norm <- .nm_log_minmax(ptr, threads)
  info$unreachable <- norm$unreachable
  if (norm$unreachable > 0)
    warning(format(norm$unreachable, big.mark = ","), " pares recibieron una ",
            "cercania de 0, por estar en otra componente o por desbordamiento ",
            "a la baja, y se les asigna la distancia maxima de 1.", call. = FALSE)
  .nm_set_metric(ptr, metric)
  structure(list(ptr = ptr, nodes = csr$names, n = csr$n, metric = metric,
                 directed = FALSE, info = info), class = "nm_dist")
}

#' Matriz de distancias a partir de una matriz cualquiera
#'
#' Permite usar cualquier metrica calculada fuera del paquete (paseo aleatorio,
#' comunicabilidad, difusion, similitud de perfiles de expresion). La matriz
#' debe ser cuadrada y tener nombres de fila y columna iguales y en el mismo
#' orden; se interpreta como distancia, de modo que un valor menor significa
#' mayor cercania.
#'
#' @param m Matriz cuadrada con `dimnames`.
#' @param metric Etiqueta descriptiva que se guarda en el objeto.
#'
#' @return Un objeto de clase `nm_dist`.
#' @examples
#' g <- igraph::make_ring(6)
#' igraph::V(g)$name <- LETTERS[1:6]
#' m <- igraph::distances(g)
#' d <- nm_distances_from_matrix(m, metric = "saltos")
#' d
#' @export
nm_distances_from_matrix <- function(m, metric = "custom") {
  m <- as.matrix(m)
  if (nrow(m) != ncol(m)) stop("`m` debe ser cuadrada.", call. = FALSE)
  nm <- rownames(m)
  if (is.null(nm) || is.null(colnames(m)) || !identical(nm, colnames(m)))
    stop("`m` necesita nombres de fila y columna iguales y en el mismo orden.", call. = FALSE)
  if (any(m < 0, na.rm = TRUE)) stop("Las distancias no pueden ser negativas.", call. = FALSE)
  m[is.na(m)] <- Inf
  n <- nrow(m)
  # Se reutiliza el lector binario para no duplicar el codigo de construccion.
  tmp <- tempfile(fileext = ".nmdist")
  on.exit(unlink(tmp), add = TRUE)
  con <- file(tmp, "wb")
  writeBin(charToRaw("NMDIST01"), con)
  writeBin(c(as.integer(n), 0L, nchar(metric, type = "bytes")), con, size = 4L)
  writeBin(charToRaw(metric), con)
  # Fila i del archivo = distancias desde el nodo i, igual que en C++.
  writeBin(as.numeric(t(m)), con, size = 4L)
  close(con)
  ptr <- .nm_read(tmp)
  structure(list(ptr = ptr, nodes = nm, n = n, metric = metric,
                 directed = !isTRUE(all.equal(m, t(m), check.attributes = FALSE))),
            class = "nm_dist")
}

#' Guarda y recupera una matriz de distancias
#'
#' El objeto `nm_dist` vive en memoria de C++ y se pierde al cerrar R. Estas
#' funciones lo escriben en un archivo binario y lo recuperan, de modo que el
#' calculo de distancias se hace una sola vez.
#'
#' @param dist Un objeto `nm_dist`.
#' @param path Ruta del archivo.
#'
#' @return `nm_write_distances` devuelve `path` de forma invisible.
#'   `nm_read_distances` devuelve un objeto `nm_dist`.
#' @examples
#' g <- igraph::make_ring(8)
#' igraph::V(g)$name <- LETTERS[1:8]
#' d <- nm_distances(g, threads = 1)
#' f <- tempfile(fileext = ".nmdist")
#' nm_write_distances(d, f)
#' d2 <- nm_read_distances(f)
#' identical(as.matrix(d), as.matrix(d2))
#' unlink(f)
#' @export
nm_write_distances <- function(dist, path) {
  .nm_check_dist(dist)
  .nm_write(dist$ptr, path.expand(path))
  saveRDS(list(nodes = dist$nodes, metric = dist$metric, directed = dist$directed),
          paste0(path.expand(path), ".meta"))
  invisible(path)
}

#' @rdname nm_write_distances
#' @export
nm_read_distances <- function(path) {
  path <- path.expand(path)
  meta_file <- paste0(path, ".meta")
  if (!file.exists(meta_file))
    stop("Falta el archivo de metadatos '", meta_file, "'.", call. = FALSE)
  meta <- readRDS(meta_file)
  ptr <- .nm_read(path)
  info <- .nm_info(ptr)
  if (info$n != length(meta$nodes))
    stop("El archivo y sus metadatos no concuerdan.", call. = FALSE)
  structure(list(ptr = ptr, nodes = meta$nodes, n = info$n,
                 metric = meta$metric, directed = meta$directed),
            class = "nm_dist")
}

.nm_check_dist <- function(dist) {
  if (!inherits(dist, "nm_dist")) stop("`dist` debe venir de nm_distances().", call. = FALSE)
  if (!.nm_valid(dist$ptr))
    stop("La matriz de distancias ya no es valida: se pierde al cerrar R. ",
         "Vuelva a calcularla con nm_distances() o lealo con nm_read_distances().",
         call. = FALSE)
  invisible(TRUE)
}

#' @exportS3Method base::print
print.nm_dist <- function(x, ...) {
  cat("<nm_dist>", x$n, "nodos | metrica:", x$metric,
      "|", if (x$directed) "dirigida" else "no dirigida", "\n")
  cat("memoria:", format(structure(4 * x$n^2, class = "object_size"), units = "auto"), "\n")
  i <- x$info
  if (!is.null(i$iterations))
    cat("iteraciones del paseo aleatorio (el peor nodo):", i$iterations, "\n")
  if (!is.null(i$terms)) cat("terminos de la serie (el peor nodo):", i$terms, "\n")
  if (!is.null(i$n_eigen_used))
    cat("autovalores empleados:", i$n_eigen_used, "de",
        i$n_eigen_available, "calculados\n")
  if (!is.null(i$unreachable) && i$unreachable > 0)
    cat("pares a distancia maxima:", format(i$unreachable, big.mark = ","), "\n")
  if (!.nm_valid(x$ptr)) cat("AVISO: puntero no valido (sesion de R reiniciada).\n")
  invisible(x)
}

#' @exportS3Method base::dim
dim.nm_dist <- function(x) c(x$n, x$n)

#' Extrae la matriz de distancias, entera o por partes
#'
#' @param x Un objeto `nm_dist`.
#' @param ... Sin uso.
#' @param rows,cols Nombres de nodo para extraer solo una submatriz. Con
#'   `NULL` se devuelve la matriz entera, lo que para una red grande puede
#'   agotar la memoria: la matriz de R es de tipo double, el doble de grande
#'   que la copia interna.
#' @return Una matriz numerica con `dimnames`.
#' @examples
#' g <- igraph::make_ring(6)
#' igraph::V(g)$name <- LETTERS[1:6]
#' d <- nm_distances(g, threads = 1)
#' as.matrix(d, rows = c("A", "B"), cols = c("D", "E"))
#' @exportS3Method base::as.matrix
as.matrix.nm_dist <- function(x, ..., rows = NULL, cols = NULL) {
  .nm_check_dist(x)
  ri <- if (is.null(rows)) seq_len(x$n) else .nm_index(rows, x$nodes, "rows")
  ci <- if (is.null(cols)) seq_len(x$n) else .nm_index(cols, x$nodes, "cols")
  if (length(ri) * length(ci) > 5e7)
    stop("La submatriz pedida tiene ", length(ri) * length(ci),
         " celdas. Pase `rows` y `cols` para extraer solo una parte.", call. = FALSE)
  m <- .nm_submatrix(x$ptr, as.integer(ri - 1L), as.integer(ci - 1L))
  dimnames(m) <- list(x$nodes[ri], x$nodes[ci])
  m
}

# Traduce nombres de nodo a indices de base 1, avisando de los ausentes.
.nm_index <- function(nodes, universe, label = "nodes", warn = TRUE) {
  nodes <- unique(as.character(nodes))
  idx <- match(nodes, universe)
  missing <- nodes[is.na(idx)]
  if (length(missing) && warn)
    warning(length(missing), " de ", length(nodes), " nodos de `", label,
            "` no estan en la red y se descartan: ",
            paste(utils::head(missing, 5), collapse = ", "),
            if (length(missing) > 5) ", ..." else "", call. = FALSE)
  idx <- idx[!is.na(idx)]
  if (!length(idx)) stop("Ningun nodo de `", label, "` esta en la red.", call. = FALSE)
  idx
}
