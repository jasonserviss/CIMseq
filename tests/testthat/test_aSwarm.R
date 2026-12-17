test_that("analyticalSwarmInit generates valid simplex-normalized per-multiplet matrices", {
  sng <- CIMseqSinglets_test
  mul <- CIMseqMultiplets_test
  n_mul <- ncol(getData(mul, "counts"))
  mul_ids <- colnames(getData(mul, "counts"))
  classes <- sort(unique(getData(sng, "classification")))
  n_cls <- length(classes)
  swarm_sz <- 25L

  # 1. Structure, names, and dimensions
  init_list <- analyticalSwarmInit(sng, mul, swarmsize = swarm_sz, seed = 42L)
  expect_type(init_list, "list")
  expect_equal(length(init_list), n_mul)
  expect_identical(names(init_list), mul_ids)

  # 2. Each element is n_classes x swarmsize, non-negative, simplex-normalized, and anchored at particle 1
  w_est <- .analyticalDeconv(sng, mul)
  for (j in seq_len(n_mul)) {
    mat <- init_list[[j]]
    expect_true(is.matrix(mat))
    expect_equal(dim(mat), c(n_cls, swarm_sz))
    expect_identical(rownames(mat), classes)
    expect_false(any(is.na(mat)))
    expect_true(all(mat >= 0))
    expect_equal(unname(colSums(mat)), rep(1, swarm_sz), tolerance = 1e-10)
    # Particle 1 matches the exact analytical deconvolution estimate
    expect_equal(mat[, 1], w_est[[1]][j, ], tolerance = 1e-10)
  }

  # 3. Seed reproducibility
  init_list_repeat <- analyticalSwarmInit(sng, mul, swarmsize = swarm_sz, seed = 42L)
  expect_identical(init_list, init_list_repeat)

  # 4. End-to-end integration with CIMseqSwarm
  swm <- expect_no_error(
    CIMseqSwarm(
      sng, mul,
      maxiter = 3L, swarmsize = swarm_sz, nSyntheticMultiplets = 10L,
      swarm.init = init_list, seed = 42L
    )
  )
  expect_s4_class(swm, "CIMseqSwarm")
  expect_equal(dim(getData(swm, "fractions")), c(n_mul, n_cls))
  
  # 5. Error when swarmInit list length does not match number of multiplets
  expect_error(
    CIMseqSwarm(sng, mul, swarm.init = init_list[1], maxiter = 2L, swarmsize = swarm_sz),
    "Length of 'swarm.init' list"
  )

  # 6. Error when swarmInit list names are out of order / mismatched
  bad_names <- init_list
  names(bad_names) <- rev(names(bad_names))
  expect_error(
    CIMseqSwarm(sng, mul, swarm.init = bad_names, maxiter = 2L, swarmsize = swarm_sz),
    "Names of 'swarm.init' list must match multiplet sample names."
  )

})

test_that(".analyticalDeconv recovers known cell-type mixtures and valid costs", {
  # Build synthetic singlets and multiplets using package test fixtures or small mock objects
  # Assuming `sng` and `mul` exist in your test setup (or create a small deterministic fixture):
  set.seed(42)
  genes <- paste0("Gene", 1:20)
  
  # 3 distinct cell types with strong block markers
  counts_sng <- matrix(1, nrow = 20, ncol = 6, dimnames = list(genes, paste0("S", 1:6)))
  counts_sng[1:6, 1:2]   <- 500  # TypeA
  counts_sng[7:12, 3:4]  <- 500  # TypeB
  counts_sng[13:18, 5:6] <- 500  # TypeC
  
  classes <- c("TypeA", "TypeA", "TypeB", "TypeB", "TypeC", "TypeC")
  dim_red <- matrix(rnorm(12), nrow = 6, ncol = 2, dimnames = list(colnames(counts_sng), c("UMAP_1", "UMAP_2")))
  
  sng <- CIMseqSinglets(counts_sng, matrix(nrow = 0, ncol = 0), dim_red, classes, norm.to = 1e4)
  
  # Multiplet 1: 50% TypeA + 50% TypeB
  # Multiplet 2: 100% TypeC
  # Multiplet 3: All zeros (edge case)
  counts_mul <- cbind(
    M1 = rowSums(counts_sng[, c(1, 3)]),
    M2 = counts_sng[, 5],
    M3 = rep(0, 20)
  )
  colnames(counts_mul) <- c("M1", "M2", "M3")
  
  mul <- CIMseqMultiplets(counts_mul, matrix(nrow = 0, ncol = 0), features = genes[1:18], norm.to = 1e4)
  
  res <- CIMseq:::.analyticalDeconv(sng, mul)
  
  # 1. Structure & naming
  expect_type(res, "list")
  expect_named(res, c("fractions", "costs"))
  expect_true(is.matrix(res$fractions))
  expect_equal(dim(res$fractions), c(3L, 3L))
  expect_equal(rownames(res$fractions), c("M1", "M2", "M3"))
  expect_equal(colnames(res$fractions), c("TypeA", "TypeB", "TypeC"))
  expect_equal(names(res$costs), c("M1", "M2", "M3"))
  
  # 2. Probability simplex constraints (non-negative, rows sum to 1)
  expect_true(all(res$fractions >= 0))
  expect_equal(rowSums(res$fractions), c(M1 = 1, M2 = 1, M3 = 1), tolerance = 1e-6)
  
  # 3. Accuracy on known mixtures
  expect_equal(as.numeric(res$fractions["M1", ]), c(0.5, 0.5, 0.0), tolerance = 0.02)
  expect_equal(as.numeric(res$fractions["M2", ]), c(0.0, 0.0, 1.0), tolerance = 0.02)
  
  # 4. Zero-count fallback (uniform 1/K weights, NA cost)
  expect_equal(as.numeric(res$fractions["M3", ]), rep(1 / 3, 3), tolerance = 1e-6)
  expect_true(is.na(res$costs["M3"]))
  
  # 5. Finite deterministic costs for valid multiplets
  expect_true(all(is.finite(res$costs[c("M1", "M2")])))
  res_repeat <- CIMseq:::.analyticalDeconv(sng, mul)
  expect_identical(res, res_repeat)
})

test_that("CIMseqSwarm with method = 'analytical' returns a valid CIMseqSwarm object", {
  # Uses existing package data (e.g., CIMseqSinglets_test / CIMseqMultiplets_test)
  skip_if_not(exists("CIMseqSinglets_test") && exists("CIMseqMultiplets_test"))
  
  swarm_ana <- CIMseqSwarm(
    CIMseqSinglets_test,
    CIMseqMultiplets_test,
    method = "analytical"
  )
  
  expect_s4_class(swarm_ana, "CIMseqSwarm")
  fracs <- getData(swarm_ana, "fractions")
  costs <- getData(swarm_ana, "costs")
  
  expect_equal(nrow(fracs), ncol(getData(CIMseqMultiplets_test, "counts")))
  expect_equal(unname(rowSums(fracs)), rep(1, nrow(fracs)), ignore_attr = TRUE, tolerance = 1e-6)
  expect_length(costs, nrow(fracs))
  expect_true(all(is.finite(costs)))
})
