test_that("analyticalSwarmInit generates valid simplex-normalized per-multiplet matrices", {
  sng <- CIMseqSinglets_test
  mul <- CIMseqMultiplets_test
  n_mul <- ncol(getData(mul, "counts"))
  mul_ids <- colnames(getData(mul, "counts"))
  classes <- sort(unique(getData(sng, "classification")))
  n_cls <- length(classes)
  swarm_sz <- 25L

  # 1. Structure, names, and dimensions
  init_list <- analyticalSwarmInit(sng, mul, swarmsize = swarm_sz, method = "poisson", seed = 42L)
  expect_type(init_list, "list")
  expect_equal(length(init_list), n_mul)
  expect_identical(names(init_list), mul_ids)

  # 2. Each element is n_classes x swarmsize, non-negative, simplex-normalized, and anchored at particle 1
  w_est <- analyticalDeconv(sng, mul, method = "poisson")
  for (j in seq_len(n_mul)) {
    mat <- init_list[[j]]
    expect_true(is.matrix(mat))
    expect_equal(dim(mat), c(n_cls, swarm_sz))
    expect_identical(rownames(mat), classes)
    expect_false(any(is.na(mat)))
    expect_true(all(mat >= 0))
    expect_equal(unname(colSums(mat)), rep(1, swarm_sz), tolerance = 1e-10)
    # Particle 1 matches the exact analytical deconvolution estimate
    expect_equal(mat[, 1], w_est[j, ], tolerance = 1e-10)
  }

  # 3. Seed reproducibility
  init_list_repeat <- analyticalSwarmInit(sng, mul, swarmsize = swarm_sz, method = "poisson", seed = 42L)
  expect_identical(init_list, init_list_repeat)

  # 4. Boundary local.prop values (0 = all global, 1 = all local) and nnls method
  init_global <- analyticalSwarmInit(sng, mul, swarmsize = 10L, method = "nnls", local.prop = 0, seed = 7L)
  init_local  <- analyticalSwarmInit(sng, mul, swarmsize = 10L, method = "nnls", local.prop = 1, seed = 7L)
  expect_equal(unname(colSums(init_global[[1]])), rep(1, 10L), tolerance = 1e-10)
  expect_equal(unname(colSums(init_local[[1]])), rep(1, 10L), tolerance = 1e-10)

  # 5. End-to-end integration with CIMseqSwarm
  swm <- expect_no_error(
    CIMseqSwarm(
      sng, mul,
      maxiter = 3L, swarmsize = swarm_sz, nSyntheticMultiplets = 10L,
      swarmInit = init_list, seed = 42L
    )
  )
  expect_s4_class(swm, "CIMseqSwarm")
  expect_equal(dim(getData(swm, "fractions")), c(n_mul, n_cls))
  
  # 6. Error when swarmInit list length does not match number of multiplets
  expect_error(
    CIMseqSwarm(sng, mul, swarmInit = init_list[1], maxiter = 2L, swarmsize = swarm_sz),
    "Length of 'swarmInit' list"
  )

  # 7. Error when swarmInit list names are out of order / mismatched
  bad_names <- init_list
  names(bad_names) <- rev(names(bad_names))
  expect_error(
    CIMseqSwarm(sng, mul, swarmInit = bad_names, maxiter = 2L, swarmsize = swarm_sz),
    "Names of 'swarmInit' list must match"
  )

})

test_that("analyticalDeconv solves simplex weights across methods and edge cases", {
  sng <- CIMseqSinglets_test
  mul <- CIMseqMultiplets_test
  n_mul <- ncol(getData(mul, "counts"))
  classes <- sort(unique(getData(sng, "classification")))

  # 1. Output dimensions, names, and simplex normalization for poisson & nnls
  for (m in c("poisson", "nnls")) {
    w <- analyticalDeconv(sng, mul, method = m)
    expect_true(is.matrix(w))
    expect_equal(dim(w), c(n_mul, length(classes)))
    expect_identical(dimnames(w), list(colnames(getData(mul, "counts")), classes))
    expect_false(any(is.na(w)))
    expect_true(all(w >= 0))
    expect_equal(unname(rowSums(w)), rep(1, n_mul), tolerance = 1e-6)
  }

  # 2. Custom features subset (character names vs integer indices)
  feat_idx <- 1:15
  feat_chr <- rownames(getData(sng, "counts"))[feat_idx]
  expect_equal(
    analyticalDeconv(sng, mul, method = "poisson", features = feat_idx),
    analyticalDeconv(sng, mul, method = "poisson", features = feat_chr)
  )

  # 3. Exact recovery on a noiseless synthetic mixture
  sng_mat <- matrix(c(1000, 10, 10, 10, 1000, 10, 10, 10, 1000), nrow = 3,
                    dimnames = list(paste0("G", 1:3), paste0("S", 1:3)))
  mul_mat <- matrix(c(505, 505, 10, 1010, 10, 10), nrow = 3,
                    dimnames = list(paste0("G", 1:3), c("M_AB", "M_AA")))
  s_obj <- CIMseqSinglets(sng_mat, matrix(100, 1, 3), matrix(0, 3, 2), c("A", "B", "C"))
  m_obj <- CIMseqMultiplets(mul_mat, matrix(100, 1, 2), features = 1:3)

  w_rec <- analyticalDeconv(s_obj, m_obj, method = "poisson", tol = 1e-9, maxit = 500L)
  expect_equal(unname(w_rec["M_AB", ]), c(0.5, 0.5, 0), tolerance = 1e-3)
  expect_equal(unname(w_rec["M_AA", ]), c(1, 0, 0), tolerance = 1e-3)

  # 4. Zero-count multiplet fallback & invalid method guard
  mul_zero <- mul_mat
  mul_zero[, 1] <- 0
  m_zero <- CIMseqMultiplets(mul_zero, matrix(100, 1, 2), features = 1:3)
  w_zero <- analyticalDeconv(s_obj, m_zero, method = "poisson")
  expect_equal(unname(w_zero[1, ]), rep(1 / 3, 3))
  expect_error(analyticalDeconv(sng, mul, method = "invalid"))
})

