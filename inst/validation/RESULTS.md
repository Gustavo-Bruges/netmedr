# Validation against the vitamin D case

Reproduction of the NetMedPy case study (Aldana et al., *Bioinformatics* 2025,
41(9):btaf338, figures 1B and 1C) with `netmedr`.

To reproduce it:

```sh
Rscript inst/validation/vitamin_d.R <data_dir> 1000 20
```

## Data

Interactome and gene sets taken from `examples/VitaminD/data` of the NetMedPy
repository: 18,642 nodes and 354,650 edges in a single connected component, 15
vitamin D targets present in the network, and 13 diseases.

**A caveat about the inputs.** The repository's `VitD_pipeline.py` loads
`vitd_targets.pkl` and `disease_genes.pkl`, but those files are not published;
the ones that are published are `vitd_targets_cpie.pkl` and
`disease_genes_merge.pkl`, which are the ones used here. It therefore cannot be
claimed that the inputs are identical to the paper's.

## Performance

Measured on a 20-core processor with 31 GB of memory.

| Operation | Time |
|---|---|
| Distances between the 18,642 nodes (once only) | 1.88 s |
| Proximity of 13 diseases x 1000 iterations | 0.26 s |
| Total | 2.14 s |

The matrix takes 1.3 GB in memory.

## Main result

The ordering of the diseases reproduces the paper's conclusion: inflammation and
the related diseases (coronary artery disease, asthma, vitamin D deficiency) are
the closest to the vitamin D targets, while those in the low-support category
come last.

| Disease | Genes | AMSPL | z | p | adjusted p |
|---|---|---|---|---|---|
| Inflammation | 608 | 0.400 | -8.50 | 0.001 | 0.003 |
| CAD | 986 | 0.600 | -6.07 | 0.001 | 0.003 |
| Vitamin D Def | 78 | 1.267 | -5.74 | 0.001 | 0.003 |
| Asthma | 1531 | 0.533 | -5.21 | 0.001 | 0.003 |
| Rickets | 45 | 1.600 | -3.74 | 0.003 | 0.006 |
| COPD | 481 | 1.067 | -3.40 | 0.003 | 0.006 |
| Beta Thalassemia | 17 | 2.067 | -1.89 | 0.053 | 0.098 |
| Rett Syn | 52 | 1.733 | -1.75 | 0.078 | 0.126 |
| Brain Neoplasms | 42 | 1.667 | -1.62 | 0.092 | 0.126 |
| Prader-Willi Syn | 63 | 1.733 | -1.62 | 0.097 | 0.126 |
| Factor VII Def | 4 | 2.600 | -0.93 | 0.241 | 0.285 |
| Fragile X Syn | 60 | 1.800 | -0.57 | 0.402 | 0.435 |
| Factor IX Def | 43 | 2.000 | -0.06 | 0.584 | 0.584 |

## Differences from the published values

| Disease | Published | netmedr | Difference |
|---|---|---|---|
| Inflammation | -7.64 | -8.50 | -0.86 |
| Factor IX Def | +1.34 | -0.06 | -1.40 |

The two differences have different explanations:

**Inflammation.** The value depends on the null model. With exact degree it comes
out at -7.79, very close to the published -7.64; with bins of 100 nodes, -9.10;
with no degree control, -6.69.

| Disease | Exact degree | bin=100 | bin=500 | Uniform |
|---|---|---|---|---|
| Inflammation | -7.79 | -9.10 | -9.19 | -6.69 |
| CAD | -6.05 | -6.28 | -6.35 | -4.72 |
| Rickets | -3.76 | -3.92 | -3.64 | -3.51 |
| Factor IX Def | -0.03 | +0.01 | +0.08 | -0.62 |

**Factor IX deficiency.** Here no null model reproduces the published +1.34: all
of them give a value near zero. The observed AMSPL is exactly 2.000 and no
target is among the disease genes, so the discrepancy points to the input sets
not being the same, rather than to the computation. The paper's qualitative
conclusion holds: factor IX deficiency is indistinguishable from chance.

## Finding: the signal comes from the overlap between the sets

Eleven of the fifteen vitamin D targets are annotated as inflammation genes as
well. Since the AMSPL includes the pairs of a node with itself, those eleven
pairs contribute a distance of 0 and pull the mean down to 0.400.

Excluding those pairs (`exclude_self = TRUE`), the measure starts quantifying
closeness to the rest of the disease module, and nearly all the significance
disappears:

| Disease | Overlapping targets | z | z without the zeros | p without the zeros |
|---|---|---|---|---|
| Inflammation | 11 | -8.50 | **-0.96** | 0.285 |
| CAD | 8 | -6.07 | **-0.49** | 0.452 |
| Asthma | 9 | -5.21 | **-0.16** | 0.593 |
| Rickets | 3 | -3.74 | **-0.52** | 0.407 |
| COPD | 5 | -3.40 | **-0.09** | 0.620 |
| Vitamin D Def | 4 | -5.74 | **-2.99** | 0.003 |
| Beta Thalassemia | 0 | -1.89 | -1.87 | 0.061 |
| Factor IX Def | 0 | -0.06 | -0.06 | 0.595 |

Of the thirteen diseases, **only vitamin D deficiency remains significant** once
the pairs of a node with itself are excluded.

This is not a computational error: `netmedr` with the default
`exclude_self = FALSE` reproduces the definition of Guney et al. (2016) exactly
as NetMedPy implements it. It is a property of the measure worth bearing in mind
when reading it, because a target that already appears in the disease gene list
confirms the starting annotation, not that the drug acts near the module. This
is why `netmedr` warns when the two sets overlap and reports `n_overlap` in the
screening output.

---

# Comparison of the five metrics

Reproduction of figure 1D of the paper, on the same 18,642-node interactome.
Script: `inst/validation/metrics.R`.

```sh
Rscript inst/validation/metrics.R <data_dir> 1000 20
```

## Cost of each metric

| Metric | Time | Iterations or terms |
|---|---|---|
| `shortest_path` | 1.90 s | --- |
| `random_walk` | 45.5 s | 58 iterations |
| `biased_random_walk` | 48.1 s | 58 iterations |
| `communicability` | 1.22 s | 1 eigenvalue of 8 |
| `communicability_normalized` | 16.1 s | 12 terms |

NetMedPy obtains the random walk by inverting a dense matrix and communicability
by exponentiating one, which for this network means 2.6 GB and some 6e12
operations. Here it is solved by fixed-point iteration and by spectral
expansion, with the same result to the requested tolerance: the package's tests
check the four diffusion metrics against the dense computation on small
networks.

## The orderings agree, bar one

Proximity z between vitamin D and each disease:

| Disease | Shortest path | Random walk | Biased walk | Communicability | Normalized communicability |
|---|---|---|---|---|---|
| Inflammation | -8.50 | -9.26 | -8.99 | **+2.24** | -8.32 |
| CAD | -6.07 | -6.15 | -6.71 | **+0.01** | -5.95 |
| Vitamin D Def | -5.74 | -6.92 | -7.36 | **+1.03** | -6.15 |
| Asthma | -5.21 | -5.60 | -5.42 | **+1.99** | -5.30 |
| Rickets | -3.74 | -5.17 | -4.98 | **+1.77** | -4.17 |
| COPD | -3.40 | -4.70 | -3.59 | **+3.50** | -3.61 |
| Beta Thalassemia | -1.89 | -0.62 | -0.70 | **+0.68** | -1.18 |
| Rett Syn | -1.75 | -2.43 | -2.05 | **+0.87** | -2.27 |
| Brain Neoplasms | -1.62 | -2.13 | -4.26 | **+2.49** | -2.74 |
| Prader-Willi Syn | -1.62 | -1.56 | -1.31 | **+2.77** | -1.55 |
| Factor VII Def | -0.93 | -3.10 | -1.91 | -0.23 | -1.98 |
| Fragile X Syn | -0.57 | +0.16 | -0.53 | **+0.04** | -0.05 |
| Factor IX Def | -0.06 | +0.05 | -1.65 | **+3.54** | -0.75 |

Spearman correlation between the z orderings:

| | Shortest path | Random walk | Biased walk | Communicability | Normalized comm. |
|---|---|---|---|---|---|
| Shortest path | 1.000 | 0.901 | 0.857 | **0.093** | 0.923 |
| Random walk | 0.901 | 1.000 | 0.945 | **0.082** | 0.978 |
| Biased walk | 0.857 | 0.945 | 1.000 | **-0.066** | 0.978 |
| Communicability | 0.093 | 0.082 | -0.066 | 1.000 | **-0.016** |
| Normalized comm. | 0.923 | 0.978 | 0.978 | -0.016 | 1.000 |

Four of the five metrics agree, with correlations from 0.86 to 0.98, and in all
four inflammation is the closest. That confirms the paper's conclusion that the
result holds under different notions of distance.

## Raw communicability inverts the conclusion

The fifth agrees with none of them: a correlation of 0.09 with the shortest
path, and **a positive z for all thirteen diseases**, that is "farther than
chance would allow" in every case, inflammation included.

The cause lies in the spectrum. The eight largest eigenvalues of the interactome
are 131.3, 92.7, 69.6, 63.7, 59.1, 55.8, 54.0 and 52.3; since `exp(A)` weighs
each term by `exp(lambda_k)`, the second weighs `exp(92.7 - 131.3) = 1.7e-17`
against the first, below the precision of a `double`. The matrix is then of rank
1:

```
exp(A)_ij = exp(lambda_1) * v_i * v_j
```

and its logarithm is the sum of two terms, one per node. The measure stops
depending on the paths between each pair and becomes a product of eigenvector
centralities: two nodes come out close because both are central. Since the
vitamin D targets include nodes of high centrality and the null model matches
degree, the test systematically returns the opposite sign.

**An important qualification.** Figure 1D of the paper does not plot the z score
but the scaled AMSPL, and there communicability does track the others: the
Spearman correlation on the raw scores runs from 0.75 to 0.81, against 0.99
among the other four. The degeneracy does not break the ordering of the scores,
but the statistical conclusion reached by testing them against the null model.

This is why `netmedr` warns when it detects the case and offers
`communicability_normalized`, which is `exp(D^-1/2 A D^-1/2)`. Its spectral
radius is 1, so every eigenvalue contributes (12 terms of the series were
needed), it keeps the pairwise information, and it agrees with the shortest path
at a correlation of 0.923.
