# Validation of netmedr against the vitamin D case of NetMedPy
# (Aldana et al., Bioinformatics 2025, 41(9):btaf338).
#
# Reproduces figures 1B and 1C of the paper: the proximity between the vitamin D
# targets and the genes of 13 diseases, on the same interactome and the same
# gene sets the authors distribute.
#
# Usage:
#   Rscript vitamin_d.R <data_dir> [n_iter] [threads]
#
# The data directory must hold ppi_edges.tsv, vitd_targets.txt and
# disease_genes.tsv, exported from examples/VitaminD/data of the NetMedPy
# repository.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("Give the data directory.")
data_dir <- args[1]
n_iter <- if (length(args) > 1) as.integer(args[2]) else 1000L
threads <- if (length(args) > 2) as.integer(args[3]) else 2L

suppressPackageStartupMessages({
  library(netmedr)
  library(igraph)
})

options(netmedr.threads = threads)
cat("netmedr on", threads, "threads | OpenMP:", nm_has_openmp(), "| iterations:",
    n_iter, "\n\n")

tick <- function(label, expr) {
  t <- system.time(res <- force(expr))[["elapsed"]]
  cat(sprintf("%-42s %7.2f s\n", label, t))
  attr(res, "elapsed") <- t
  res
}

# ----------------------------------------------------------------- 1. data
edges <- read.delim(file.path(data_dir, "ppi_edges.tsv"),
                    colClasses = c("character", "character"))
targets <- readLines(file.path(data_dir, "vitd_targets.txt"))
dg <- read.delim(file.path(data_dir, "disease_genes.tsv"),
                 colClasses = c("character", "character"))
disease_genes <- split(dg$gene, dg$disease)

ppi <- graph_from_data_frame(edges, directed = FALSE)
ppi <- simplify(ppi)
cat("interactome:", vcount(ppi), "nodes |", ecount(ppi), "edges |",
    count_components(ppi), "components\n")

ppi <- nm_largest_component(ppi)
nodes <- V(ppi)$name
cat("largest component:", vcount(ppi), "nodes |", ecount(ppi), "edges\n")

targets <- intersect(targets, nodes)
disease_genes <- lapply(disease_genes, intersect, nodes)
cat("vitamin D targets present in the network:", length(targets), "\n\n")

# ------------------------------------------------------------ 2. distances
dist <- tick("all-pairs distances", nm_distances(ppi, threads = threads))
t_dist <- attr(dist, "elapsed")
print(dist)
cat("\n")

# --------------------------------------------- 3. null model, built once
null_model <- tick("degree-binning null model",
                   nm_null_model(ppi, "degree_binning", bin_size = 100))
cat("\n")

# --------------------------------------- 4. localization of each module
set.seed(1)
lcc <- do.call(rbind, lapply(names(disease_genes), function(d) {
  r <- nm_lcc_significance(ppi, disease_genes[[d]], null_model = null_model,
                           n_iter = n_iter, seed = 101, threads = threads)
  data.frame(disease = d, n_genes = length(disease_genes[[d]]),
             lcc_size = r$observed, lcc_z = r$z, lcc_p = r$p_value)
}))
cat("\n--- Module size (LCC) ---\n")
print(lcc[order(-lcc$lcc_z), ], row.names = FALSE, digits = 3)

# ----------------------------------------------------------- 5. proximity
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

cat("\n--- Proximity between vitamin D and each disease ---\n")
print(res[, c("source", "n_source", "amspl", "z", "p_value", "p_adjusted")],
      row.names = FALSE, digits = 3)

# -------------------------------------- 6. comparison with the paper
paper <- c(Inflammation = -7.64, `Factor IX Def` = 1.34)
cat("\n--- Comparison with the published values ---\n")
for (d in names(paper)) {
  k <- which(res$source == d)
  if (!length(k)) { cat(" disease missing:", d, "\n"); next }
  cat(sprintf(" %-16s published z = %6.2f | netmedr z = %6.2f | difference = %5.2f\n",
              d, paper[d], res$z[k], res$z[k] - paper[d]))
}

# ------------------------ 7. where the signal comes from: set overlap
cat("\n--- How many targets are disease genes as well ---\n")
ov <- data.frame(
  disease = names(disease_genes),
  overlap = vapply(disease_genes, function(g) length(intersect(targets, g)), 1L),
  amspl = vapply(disease_genes, function(g) nm_amspl(dist, targets, g), 1.0),
  amspl_no_zeros = vapply(disease_genes,
                           function(g) nm_amspl(dist, targets, g, exclude_self = TRUE), 1.0))
print(ov[order(-ov$overlap), ], row.names = FALSE, digits = 3)

cat("\n--- z excluding the pairs of a node with itself ---\n")
excl <- do.call(rbind, lapply(names(disease_genes), function(d) {
  r <- nm_proximity(ppi, dist, targets, disease_genes[[d]],
                    null_model = null_model, n_iter = n_iter, seed = 202,
                    exclude_self = TRUE, threads = threads)
  data.frame(disease = d, z_no_zeros = r$z, p_no_zeros = r$p_value)
}))
comp <- merge(res[, c("source", "z", "p_value")], excl,
              by.x = "source", by.y = "disease")
names(comp) <- c("disease", "z", "p_value", "z_no_zeros", "p_no_zeros")
print(comp[order(comp$z), ], row.names = FALSE, digits = 3)

# ------------------------------- 8. sensitivity to the null model
cat("\n--- z by null model ---\n")
cfgs <- list(list("degree_match", 100L), list("degree_binning", 100L),
             list("degree_binning", 500L), list("uniform", 100L))
labels <- c("exact degree", "bin=100", "bin=500", "uniform")
sens <- do.call(rbind, lapply(c("Inflammation", "CAD", "Rickets", "Factor IX Def"),
  function(d) {
    z <- vapply(cfgs, function(cfg) suppressWarnings(
      nm_proximity(ppi, dist, targets, disease_genes[[d]], null_model = cfg[[1]],
                   bin_size = cfg[[2]], n_iter = n_iter, seed = 202,
                   threads = threads)$z), 1.0)
    stats::setNames(data.frame(d, t(z)), c("disease", labels))
  }))
print(sens, row.names = FALSE, digits = 3)

cat("\n--- Timings ---\n")
cat(sprintf(" distances (once only): %.2f s\n", t_dist))
cat(sprintf(" proximity of 13 diseases x %d iterations: %.2f s\n", n_iter, t_prox))
cat(sprintf(" total: %.2f s\n", t_dist + t_prox))

out <- file.path(data_dir, "netmedr_vitamin_d_results.tsv")
write.table(res, out, sep = "\t", row.names = FALSE, quote = FALSE)
cat("\nresults written to", out, "\n")
