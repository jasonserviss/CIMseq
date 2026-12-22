CIM-seq
================

<!-- badges: start -->

[![R-CMD-check
(master)](https://github.com/jasonserviss/CIMseq/actions/workflows/R-CMD-check.yaml/badge.svg?branch=master)](https://github.com/jasonserviss/CIMseq/actions/workflows/R-CMD-check.yaml?query=branch%3Amaster)

[![R-CMD-check
(devel)](https://github.com/jasonserviss/CIMseq/actions/workflows/R-CMD-check.yaml/badge.svg?branch=devel)](https://github.com/jasonserviss/CIMseq/actions/workflows/R-CMD-check.yaml?query=branch%3Adevel)

Test coverage: [![Coverage
status](https://codecov.io/gh/jasonserviss/CIMseq/branch/master/graph/badge.svg)](https://codecov.io/github/jasonserviss/CIMseq?branch=master)
<!-- badges: end -->

## Overview

**CIMseq** (Cell Interaction by Multiplet Sequencing) is an R package
for inferring direct physical cell–cell interactions from single-cell
RNA-seq data of partially dissociated tissues. By computationally
deconvolving sequenced cell multiplets against isolated singlet
profiles, CIMseq reconstructs tissue interaction networks
(“connectomes”) and identifies transcriptional changes induced by
physical cell–cell contact.

### Key Features

- **Flexible Protocol Support:** Works with both full-length ERCC
  spike-in protocols (e.g., Smart-seq2) and ERCC-free UMI droplet
  workflows (e.g., 10x Genomics via `norm.to = 1e4` and
  `cells.per.multiplet`), including a `seuratToCIMseq()` helper.
- **Fast & Accurate Multiplet Deconvolution:** Supports deterministic
  Poisson Expectation-Maximization (`method = "analytical"`) as well as
  warm-started Monte Carlo particle swarm optimization
  (`method = "monte.carlo"` with `analyticalSwarmInit()` and a
  vectorized C++/BLAS cost engine).
- **Interaction Enrichment & Contact-Induced DE:** Tests for
  statistically enriched cell-type pairs via directional binomial
  (`calculateEdgeStats()`) or degree-preserving Curveball permutation
  (`calculateEdgeStatsPerm()`) models, and detects contact-dependent
  gene expression shifts (`calculateInteractionDE()`).
- **Connectome & Marker Visualization:** Built-in plotting functions for
  circos connectomes (`plotSwarmCircos()`), network graphs
  (`plotSwarmGraph()`), differential expression (`plotInteractionDE()`),
  and marker distributions (`plotUnsupervisedClass()`,
  `plotCountsERCC()`).

------------------------------------------------------------------------

## Installation

You can install the development version of `CIMseq` from
[GitHub](https://github.com) with:

``` r
# install.packages("remotes")
remotes::install_github("jasonserviss/CIMseq")
```

------------------------------------------------------------------------

## Quick Start

Using the built-in `CIMseqSinglets_test`, `CIMseqMultiplets_test`, and
`CIMseqSwarm_test` objects:

``` r
library(CIMseq)

# 1. Deconvolve multiplets (fast analytical EM or warm-started Monte Carlo PSO)
swarm_ana <- CIMseqSwarm(
  CIMseqSinglets_test,
  CIMseqMultiplets_test,
  method = "analytical"
)

# 2. Test for enriched cell-type interactions
edges <- calculateEdgeStats(
  CIMseqSwarm_test,
  CIMseqSinglets_test,
  CIMseqMultiplets_test
)
head(edges)
#> # A tibble: 6 × 7
#>   from   to     weight to.freq expected.edges score  pval
#>   <chr>  <chr>   <int>   <dbl>          <dbl> <dbl> <dbl>
#> 1 HCT116 A375        1     0.5              1     1  0.75
#> 2 HOS    A375        1     0.5              1     1  0.75
#> 3 A375   HCT116      1     0.5              1     1  0.75
#> 4 HOS    HCT116      1     0.5              1     1  0.75
#> 5 A375   HOS         1     0.5              1     1  0.75
#> 6 HCT116 HOS         1     0.5              1     1  0.75

# 3. Identify contact-induced differential expression between interacting pairs
de_genes <- calculateInteractionDE(
  swarm = CIMseqSwarm_test,
  singlets = CIMseqSinglets_test,
  multiplets = CIMseqMultiplets_test,
  from = "HCT116",
  to = "A375",
  min.multiplets = 1L
)
head(de_genes)
#> # A tibble: 6 × 12
#>   gene   from   to    n.target n.control mean.obs mean.exp log2FC stat   pval
#>   <chr>  <chr>  <chr>    <int>     <int>    <dbl>    <dbl>  <dbl> <lgl> <dbl>
#> 1 GDF15  HCT116 A375         1         2       0     170.  -10.7  NA       NA
#> 2 MAGEC2 HCT116 A375         1         2       0     103.   -8.96 NA       NA
#> 3 MAL2   HCT116 A375         1         2     305.    266.    7.26 NA       NA
#> 4 IGFBP3 HCT116 A375         1         2     255.    286.    7.05 NA       NA
#> 5 BCAT1  HCT116 A375         1         2       0     108.   -6.93 NA       NA
#> 6 CRABP2 HCT116 A375         1         2       0      94.1  -6.85 NA       NA
#> # ℹ 2 more variables: padj <dbl>, direction <chr>
```

For full walkthroughs of singlet/multiplet setup, UMI droplet workflows,
deconvolution tuning, and plotting, see the package vignettes:

``` r
browseVignettes("CIMseq")
```

------------------------------------------------------------------------

## Citation

If you use **CIMseq** in your research, please cite:

> Andrews, N., Serviss, J. T., Geyer, N., Andersson, A. B., Dzwonkowska,
> E., Šutevski, I., He, X., Sandberg, R., & Enge, M. (2021). An
> unsupervised method for physical cell interaction profiling of complex
> tissues. *Nature Methods*, 18(8), 912–920. <https://doi.org>
