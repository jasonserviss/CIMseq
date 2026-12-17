test_that("calculateEdgeStatsPerm preserves compartments supressing false positives", {
  set.seed(123)
  # 4 classes in 2 anatomical compartments:
  # Epithelium: Epi1, Epi2 (within-compartment doublets only)
  # Stroma: Str1, Str2 (within-compartment doublets only)
  cls <- c("Epi1", "Epi2", "Str1", "Str2")
  comp <- c(Epi1 = "Epi", Epi2 = "Epi", Str1 = "Str", Str2 = "Str")

  # 8 multiplets: 4 Epi1-Epi2 doublets, 4 Str1-Str2 doublets
  fracs <- matrix(
    c(
      0.5, 0.5, 0.0, 0.0,
      0.5, 0.5, 0.0, 0.0,
      0.5, 0.5, 0.0, 0.0,
      0.5, 0.5, 0.0, 0.0,
      0.0, 0.0, 0.5, 0.5,
      0.0, 0.0, 0.5, 0.5,
      0.0, 0.0, 0.5, 0.5,
      0.0, 0.0, 0.5, 0.5
    ),
    nrow = 8, byrow = TRUE,
    dimnames = list(paste0("m", 1:8), cls)
  )

  sng_counts <- matrix(10, nrow = 4, ncol = 8)
  dimnames(sng_counts) <- list(paste0("G", 1:4), paste0("s", 1:8))
  sng_ercc <- matrix(100, nrow = 2, ncol = 8)
  dimnames(sng_ercc) <- list(paste0("ERCC-", 1:2), colnames(sng_counts))

  sng <- CIMseqSinglets(
    counts = sng_counts,
    counts.ercc = sng_ercc,
    dim.red = matrix(rnorm(16), ncol = 2),
    classification = rep(cls, each = 2)
  )

  mul_counts <- matrix(20, nrow = 4, ncol = 8)
  dimnames(mul_counts) <- list(rownames(sng_counts), rownames(fracs))
  mul_ercc <- matrix(100, nrow = 2, ncol = 8)
  dimnames(mul_ercc) <- list(rownames(sng_ercc), colnames(mul_counts))

  mul <- CIMseqMultiplets(counts = mul_counts, counts.ercc = mul_ercc, features = 1:4)

  swm <- new(
    "CIMseqSwarm",
    fractions = fracs,
    costs = rep(10, 8),
    convergence = rep("Converged", 8),
    stats = tibble::tibble(),
    singlet.idx = list(1:2, 3:4, 5:6, 7:8),
    arguments = tibble::tibble(nSyntheticMultiplets = 10L)
  )

  # Without compartments, Epi1-Epi2 appears artificially enriched over cross-compartment null
  res_global <- calculateEdgeStatsPerm(swm, sng, mul, n.perm = 200L, n.boot = 50L)
  epi_global <- dplyr::filter(res_global, from == "Epi1", to == "Epi2")
  expect_lt(epi_global$pval, 0.05)

  # With compartments specified, rewiring stays within Epi and Str, so Epi1-Epi2 is not artificially enriched
  res_comp <- calculateEdgeStatsPerm(swm, sng, mul, compartment = comp, n.perm = 200L, n.boot = 50L)
  epi_comp <- dplyr::filter(res_comp, from == "Epi1", to == "Epi2")
  expect_gt(epi_comp$pval, 0.5)
  expect_equal(epi_comp$log2FC, 0, tolerance = 0.2)
  expect_lt(epi_comp$ci.low, epi_comp$ci.high)
})
