## Summary

First submission of netmedr 0.2.0.

The package computes all pairwise distances once in compiled code and reuses
them across every null-model iteration, which makes it possible to screen
thousands of gene-set pairs on a desktop computer.

## R CMD check results

0 errors | 0 warnings | 1 note

The note is the usual one for a first submission:

```
* checking CRAN incoming feasibility ... NOTE
Maintainer: 'Gustavo Bruges <gbruges@gmail.com>'
New submission
```

## Test environments

* local: Ubuntu 24.04, R 4.3.3
* GitHub Actions: macOS release, Windows release, Ubuntu devel, release and
  oldrel-1
* win-builder: R-devel and R-release
* R-hub v2

## Notes for the reviewer

**OpenMP.** The package parallelises with OpenMP. It uses two threads by
default, per the CRAN policy; the user can change that with
`options(netmedr.threads = n)` or the `threads` argument. Without OpenMP it
compiles and runs single-threaded, and `nm_has_openmp()` reports which case
applies.

**Reproducibility across thread counts.** Each null-model iteration derives its
own seed from the global one, so a result does not depend on how the work is
split across cores. A test checks this.

**valgrind and the OpenMP thread pool.** Under valgrind the package reports
`definitely lost: 0 bytes in 0 blocks`, and the only entry is 384 bytes
"possibly lost" in one block, allocated by `allocate_dtv` through
`pthread_create` from `GOMP_parallel`. That is libgomp's thread-local storage
for its thread pool, which the library keeps alive for the lifetime of the
process; it is not reachable from the package's own code. The 794 tests pass
under valgrind and the check reports Status: OK. clang-asan and clang-ubsan
report nothing.

**Run time of tests and examples.** Every example and test uses small networks
and a reduced number of iterations. The whole suite takes under ten seconds.

**Validation.** The package was checked against the published case study of
Aldana et al. (2025) on an interactome of 18,642 nodes. The report is in
`inst/validation/RESULTS.md`. The data are not bundled, because of their size,
and the scripts that read them take the path as an argument, so they do not run
during the check.

**No new runtime dependencies.** Only Rcpp, igraph and base packages. The
diffusion metrics are solved by fixed-point iteration and by spectral
expansion, without dense linear algebra.
