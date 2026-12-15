# Validacion de netmedr contra el caso de vitamina D de NetMedPy
# (Aldana et al., Bioinformatics 2025, 41(9):btaf338).
#
# Reproduce la figura 1B y 1C del articulo: la proximidad entre las dianas de
# la vitamina D y los genes de 13 enfermedades, sobre el mismo interactoma y
# los mismos conjuntos de genes que distribuyen los autores.
#
# Uso:
#   Rscript vitamin_d.R <carpeta_de_datos> [n_iter] [hilos]
#
# La carpeta de datos debe contener ppi_edges.tsv, vitd_targets.txt y
# disease_genes.tsv, exportados de examples/VitaminD/data del repositorio de
# NetMedPy.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("Indique la carpeta de datos.")
data_dir <- args[1]
n_iter <- if (length(args) > 1) as.integer(args[2]) else 1000L
threads <- if (length(args) > 2) as.integer(args[3]) else 2L

suppressPackageStartupMessages({
  library(netmedr)
  library(igraph)
})

options(netmedr.threads = threads)
cat("netmedr con", threads, "hilos | OpenMP:", nm_has_openmp(), "| iteraciones:",
    n_iter, "\n\n")

tick <- function(label, expr) {
  t <- system.time(res <- force(expr))[["elapsed"]]
  cat(sprintf("%-42s %7.2f s\n", label, t))
  attr(res, "elapsed") <- t
  res
}

# --------------------------------------------------------------- 1. datos
edges <- read.delim(file.path(data_dir, "ppi_edges.tsv"),
                    colClasses = c("character", "character"))
targets <- readLines(file.path(data_dir, "vitd_targets.txt"))
dg <- read.delim(file.path(data_dir, "disease_genes.tsv"),
                 colClasses = c("character", "character"))
disease_genes <- split(dg$gene, dg$disease)

ppi <- graph_from_data_frame(edges, directed = FALSE)
ppi <- simplify(ppi)
cat("interactoma:", vcount(ppi), "nodos |", ecount(ppi), "aristas |",
    count_components(ppi), "componentes\n")

ppi <- nm_largest_component(ppi)
nodes <- V(ppi)$name
cat("mayor componente:", vcount(ppi), "nodos |", ecount(ppi), "aristas\n")

targets <- intersect(targets, nodes)
disease_genes <- lapply(disease_genes, intersect, nodes)
cat("dianas de vitamina D en la red:", length(targets), "\n\n")

# ------------------------------------------------------- 2. distancias
dist <- tick("distancias entre todos los pares", nm_distances(ppi, threads = threads))
t_dist <- attr(dist, "elapsed")
print(dist)
cat("\n")

# -------------------------------------- 3. modelo nulo, una sola vez
null_model <- tick("modelo nulo por grado agrupado",
                   nm_null_model(ppi, "degree_binning", bin_size = 100))
cat("\n")

# ------------------------------------------- 4. localizacion de cada modulo
set.seed(1)
lcc <- do.call(rbind, lapply(names(disease_genes), function(d) {
  r <- nm_lcc_significance(ppi, disease_genes[[d]], null_model = null_model,
                           n_iter = n_iter, seed = 101, threads = threads)
  data.frame(disease = d, n_genes = length(disease_genes[[d]]),
             lcc_size = r$observed, lcc_z = r$z, lcc_p = r$p_value)
}))
cat("\n--- Tamano del modulo (LCC) ---\n")
print(lcc[order(-lcc$lcc_z), ], row.names = FALSE, digits = 3)

# ------------------------------------------------------- 5. proximidad
t_prox <- system.time({
  prox <- nm_screening(ppi, dist,
                       targets = list(`Vitamin D` = targets),
                       sources = disease_genes,
                       null_model = null_model, n_iter = n_iter,
                       seed = 202, threads = threads)
})[["elapsed"]]

prox$amspl <- prox$observed
res <- merge(prox[, c("source", "n_source", "amspl", "mu", "sigma", "z",
                      "p_value", "p_adjusted")],
             lcc, by.x = "source", by.y = "disease")
res <- res[order(res$z), ]

cat("\n--- Proximidad entre la vitamina D y cada enfermedad ---\n")
print(res[, c("source", "n_source", "amspl", "z", "p_value", "p_adjusted")],
      row.names = FALSE, digits = 3)

# --------------------------------------- 6. contraste con el articulo
paper <- c(Inflammation = -7.64, `Factor IX Def` = 1.34)
cat("\n--- Contraste con los valores publicados ---\n")
for (d in names(paper)) {
  k <- which(res$source == d)
  if (!length(k)) { cat(" falta la enfermedad", d, "\n"); next }
  cat(sprintf(" %-16s publicado z = %6.2f | netmedr z = %6.2f | diferencia = %5.2f\n",
              d, paper[d], res$z[k], res$z[k] - paper[d]))
}

# ------------------- 7. de donde viene la senal: solapamiento de conjuntos
cat("\n--- Cuantas dianas son a la vez genes de la enfermedad ---\n")
ov <- data.frame(
  disease = names(disease_genes),
  overlap = vapply(disease_genes, function(g) length(intersect(targets, g)), 1L),
  amspl = vapply(disease_genes, function(g) nm_amspl(dist, targets, g), 1.0),
  amspl_sin_ceros = vapply(disease_genes,
                           function(g) nm_amspl(dist, targets, g, exclude_self = TRUE), 1.0))
print(ov[order(-ov$overlap), ], row.names = FALSE, digits = 3)

cat("\n--- z excluyendo los pares de un nodo consigo mismo ---\n")
excl <- do.call(rbind, lapply(names(disease_genes), function(d) {
  r <- nm_proximity(ppi, dist, targets, disease_genes[[d]],
                    null_model = null_model, n_iter = n_iter, seed = 202,
                    exclude_self = TRUE, threads = threads)
  data.frame(disease = d, z_sin_ceros = r$z, p_sin_ceros = r$p_value)
}))
comp <- merge(res[, c("source", "z", "p_value")], excl,
              by.x = "source", by.y = "disease")
names(comp) <- c("disease", "z", "p_value", "z_sin_ceros", "p_sin_ceros")
print(comp[order(comp$z), ], row.names = FALSE, digits = 3)

# --------------------------- 8. sensibilidad al modelo nulo
cat("\n--- z segun el modelo nulo ---\n")
cfgs <- list(list("degree_match", 100L), list("degree_binning", 100L),
             list("degree_binning", 500L), list("uniform", 100L))
labels <- c("grado exacto", "bin=100", "bin=500", "uniforme")
sens <- do.call(rbind, lapply(c("Inflammation", "CAD", "Rickets", "Factor IX Def"),
  function(d) {
    z <- vapply(cfgs, function(cfg) suppressWarnings(
      nm_proximity(ppi, dist, targets, disease_genes[[d]], null_model = cfg[[1]],
                   bin_size = cfg[[2]], n_iter = n_iter, seed = 202,
                   threads = threads)$z), 1.0)
    stats::setNames(data.frame(d, t(z)), c("disease", labels))
  }))
print(sens, row.names = FALSE, digits = 3)

cat("\n--- Tiempos ---\n")
cat(sprintf(" distancias (una sola vez): %.2f s\n", t_dist))
cat(sprintf(" proximidad de 13 enfermedades x %d iteraciones: %.2f s\n", n_iter, t_prox))
cat(sprintf(" total: %.2f s\n", t_dist + t_prox))

out <- file.path(data_dir, "netmedr_vitamin_d_results.tsv")
write.table(res, out, sep = "\t", row.names = FALSE, quote = FALSE)
cat("\nresultados guardados en", out, "\n")
