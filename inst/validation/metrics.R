# Comparison of the five metrics on the interactome of the NetMedPy paper,
# equivalent to its figure 1D.
#
# Usage: Rscript metrics.R <data_dir> [n_iter] [threads]

args <- commandArgs(trailingOnly = TRUE)
dir <- args[1]
n_iter <- if (length(args) > 1) as.integer(args[2]) else 1000L
threads <- if (length(args) > 2) as.integer(args[3]) else 2L
suppressPackageStartupMessages({library(netmedr); library(igraph)})
options(netmedr.threads = threads)

edges <- read.delim(file.path(dir, "ppi_edges.tsv"), colClasses = "character")
targets <- readLines(file.path(dir, "vitd_targets.txt"))
dg <- read.delim(file.path(dir, "disease_genes.tsv"), colClasses = "character")
disease <- split(dg$gene, dg$disease)
ppi <- nm_largest_component(simplify(graph_from_data_frame(edges, directed = FALSE)))
nodes <- V(ppi)$name
targets <- intersect(targets, nodes)
disease <- lapply(disease, intersect, nodes)
cat("network:", vcount(ppi), "nodes |", ecount(ppi), "edges |", threads, "threads\n\n")

null_model <- nm_null_model(ppi, "degree_binning", bin_size = 100)
metrics <- c("shortest_path", "random_walk", "biased_random_walk",
             "communicability", "communicability_normalized")

z <- list(); amspl <- list(); times <- numeric(0); notes <- character(0)
for (mt in metrics) {
  msg <- character(0)
  t0 <- system.time(
    d <- withCallingHandlers(nm_distances(ppi, mt, threads = threads),
           warning = function(w) { msg <<- c(msg, conditionMessage(w))
                                   invokeRestart("muffleWarning") })
  )[["elapsed"]]
  times[mt] <- t0
  notes[mt] <- if (length(msg)) substr(msg[1], 1, 90) else ""
  cat(sprintf("%-28s %7.2f s", mt, t0))
  if (!is.null(d$info$iterations)) cat("  iterations:", d$info$iterations)
  if (!is.null(d$info$terms)) cat("  terms:", d$info$terms)
  if (!is.null(d$info$n_eigen_used))
    cat("  eigenvalues:", d$info$n_eigen_used, "of", d$info$n_eigen_available)
  cat("\n")
  r <- suppressWarnings(nm_screening(ppi, d, list(VitD = targets), disease,
         null_model = null_model, n_iter = n_iter, seed = 202, threads = threads))
  z[[mt]] <- stats::setNames(r$z, r$source)
  amspl[[mt]] <- stats::setNames(r$observed, r$source)
  rm(d); invisible(gc())
}

ord <- names(sort(z[[1]]))
tab <- do.call(cbind, lapply(z, function(v) v[ord]))
cat("\n--- Proximity z by metric ---\n")
print(round(tab, 2))

cat("\n--- Spearman correlation between the orderings ---\n")
print(round(cor(tab, method = "spearman"), 3))

cat("\n--- AMSPL scaled to each metric's maximum (figure 1D) ---\n")
nrm <- do.call(cbind, lapply(amspl, function(v) v[ord] / max(v)))
print(round(nrm, 3))

cat("\n--- Warnings ---\n")
for (mt in metrics) if (nzchar(notes[mt])) cat(" ", mt, ":", notes[mt], "\n")
cat("\n--- Timings ---\n"); print(round(times, 2))
