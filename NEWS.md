# netmedr 0.2.0

* New distance metrics in `nm_distances()`: `random_walk`,
  `biased_random_walk`, `communicability` and `communicability_normalized`.
  They are computed by fixed-point iteration and by spectral expansion over the
  sparse matrix, rather than by inverting or exponentiating a dense one, which
  makes them feasible on networks of tens of thousands of nodes.
* `nm_distances()` warns when `exp(A)` is numerically of rank 1 and
  communicability degenerates into a product of eigenvector centralities.
* `nm_proximity()` warns when the two node sets overlap, and `nm_screening()`
  reports the overlap in the `n_overlap` column.
* The metric argument of `nm_distances()` becomes `metric`, in second place;
  `weighted` moves to third.
* New vignette, `vignette("netmedr")`, covering the whole workflow on an example
  network along with the two validation results worth keeping in mind when
  reading an output: overlapping sets, and the degeneracy of raw
  communicability. It is built with `knitr` and the `markdown` package, so it
  needs neither pandoc nor LaTeX.
* Documentation, messages and the vignette are in English. Earlier drafts were
  in Spanish.

# netmedr 0.1.0

* First version: `nm_distances()`, `nm_lcc_significance()`, `nm_proximity()`,
  `nm_separation()`, `nm_screening()` and the null models.
