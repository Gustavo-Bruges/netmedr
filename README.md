# netmedr

Network medicine in R: localization of a gene set, proximity and separation
between sets, and large-scale screening of drug-disease pairs, with statistical
significance against degree-preserving null models.

The core is written in C++. The distances between every pair of nodes are
computed once and reused across every null-model iteration, which is what makes
large-scale screening feasible on a desktop computer.

## Installation

```r
# install.packages("remotes")
remotes::install_github("Gustavo-Bruges/netmedr")
```

To install it with the vignette included:

```r
remotes::install_github("Gustavo-Bruges/netmedr", build_vignettes = TRUE)
```

From a local copy of the source:

```sh
R CMD INSTALL netmedr
```

It needs a C++ compiler with OpenMP. Without OpenMP the package still works, but
on a single thread: check with `nm_has_openmp()`.

## Usage

```r
library(netmedr)
options(netmedr.threads = parallel::detectCores())

ppi  <- nm_largest_component(ppi)   # proximity requires a connected network
d    <- nm_distances(ppi)           # once only, 4 bytes per pair
null <- nm_null_model(ppi, "degree_binning", bin_size = 100)

# Other metrics: random_walk, biased_random_walk, communicability,
# communicability_normalized
d_rw <- nm_distances(ppi, "random_walk")

# Does the gene set cluster in one region of the network?
nm_lcc_significance(ppi, disease_genes, null_model = null)

# Are the drug targets closer to the disease than expected?
nm_proximity(ppi, d, targets = drug_targets, sources = disease_genes,
             null_model = null)

# Thousands of pairs at once, corrected for multiple comparisons
nm_screening(ppi, d, targets = drug_list, sources = disease_list,
             null_model = null)
```

`nm_distances()` returns a pointer into C++ memory that does not survive the end
of the session. To keep it, use `nm_write_distances()` and
`nm_read_distances()`.

### Metrics

| Metric | What it measures | Cost on 18,642 nodes |
|---|---|---|
| `shortest_path` | Hops, or sum of weights | 1.9 s |
| `random_walk` | Random walk with restart | 45 s |
| `biased_random_walk` | The same, penalising highly connected nodes | 48 s |
| `communicability` | `exp(A)`, by spectral expansion | 1.2 s |
| `communicability_normalized` | `exp(D^-1/2 A D^-1/2)` | 16 s |

For anything else, compute it elsewhere and pass it through
`nm_distances_from_matrix()`.

**Beware of `communicability`.** On an interactome dominated by highly connected
nodes, `exp(A)` is numerically of rank 1 and the measure degenerates into a
product of eigenvector centralities. The package warns when this happens; the
normalized variant does not have the problem.

## Relation to other packages

[NetSci](https://cran.r-project.org/package=NetSci) (CRAN, GPL-2) already
computes LCC, proximity and separation in R. `netmedr` differs in its compiled
core, the reuse of the distance matrix, symmetric proximity, strength-based and
user-defined null models, reproducibility from a single seed, and the
multiple-comparison correction in screening.

The method comes from
[NetMedPy](https://github.com/menicgiulia/NetMedPy) (Python), which in turn
implements Guney et al. (2016) and Menche et al. (2015). `netmedr` is a
reimplementation from the published formulas, not a translation of the code, and
departs from NetMedPy on four deliberate points:

| Point | NetMedPy | netmedr |
|---|---|---|
| Degree binning | A node whose degree closes an interval is sampled from the next interval up | Each node is assigned directly to its group |
| p-value | Uncorrected, can be exactly 0 | Carries the `+1` correction; `pseudocount = FALSE` reproduces the original |
| Seed | No parameter; parallel screening is not reproducible | Explicit seed; the result does not depend on the number of threads |
| Multiple comparisons | Not corrected | `p_adjusted` in `nm_screening()` |

The first two differences change the values: always compare with
`pseudocount = FALSE` before putting a discrepancy down to a bug.

## Validation

`inst/validation/vitamin_d.R` reproduces the vitamin D case of the NetMedPy
paper, on the 18,642-node, 354,650-edge interactome the authors publish. The
full report is at
[`inst/validation/RESULTS.md`](inst/validation/RESULTS.md).

In short: the ordering of the 13 diseases reproduces the paper's conclusion, and
the whole computation takes 2.1 s on 20 cores (1.9 s of distances plus 0.3 s for
13,000 null-model iterations).

Two results worth knowing before using the measure:

- The z score depends on the null model. For inflammation it ranges from -6.7
  (no degree control) to -9.2 (bins of 500 nodes); with exact degree it comes out
  at -7.8, against the published -7.64.
- Eleven of the fifteen vitamin D targets are annotated as inflammation genes as
  well. Since the AMSPL includes the pairs of a node with itself, those pairs
  contribute a distance of 0. Excluding them with `exclude_self = TRUE`, only
  vitamin D deficiency remains significant out of the thirteen diseases.

## A warning about interpretation

Proximity measures topology, not biology. In a network built by literature
mining, a node with thousands of neighbours shortens nearly every route, and if
the disease is itself a node of the network, measuring a drug's closeness to it
partly reflects what that literature already says. To control for study bias,
`nm_null_custom()` allows sampling to be restricted to nodes with a comparable
number of publications.

## License

MIT.

## References

- Guney E, Menche J, Vidal M, Barabasi A-L (2016). Network-based in silico drug
  efficacy screening. *Nature Communications* 7:10331.
- Menche J, Sharma A, Kitsak M, et al. (2015). Uncovering disease-disease
  relationships through the incomplete human interactome. *Science* 347:1257601.
- Aldana A, Sebek M, Ispirova G, et al. (2025). NetMedPy: a Python package for
  large-scale network medicine screening. *Bioinformatics* 41(9):btaf338.
