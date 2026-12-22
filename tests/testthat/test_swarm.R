context("CIMseqSwarm")

#Function to check if all elements in a vector are identical
has_zero_range <- function(x, tol = .Machine$double.eps ^ 0.5) {
  if (length(x) == 1) return(TRUE)
  x <- range(x) / mean(x)
  isTRUE(all.equal(x[1], x[2], tolerance = tol))
}

test_that("check that CIMseqSwarm runs without issue", {
  expect_silent(CIMseqSwarm(
    CIMseqSinglets_test, CIMseqMultiplets_test, maxiter = 2, swarmsize = 2,
    nSyntheticMultiplets = 2
  ))
})

test_that("check that .optim.fun runs without issue", {
  idx <- getData(CIMseqSwarm_test, "singlet.idx")
  sngs <- appropriateSinglets(CIMseqSinglets_test, idx)
  expect_silent(.optim.fun(
    1, rep(0, 3), getData(CIMseqMultiplets_test, "counts.cpm"), t(sngs), 
    length(idx), list(maxit = 2, s = 2), NULL
  ))
})

test_that("check that .processSwarm returns the correct result", {
  cn <- paste0("c", 1:5)
  rn <- paste0("s", 1:3)
  opt.out <- list(list(1:5), list(2:6), list(3:7))
  par <- map(opt.out, 1) %>% do.call("rbind", .)
  colnames(par) <- sort(cn)
  rownames(par) <- rn
  expect_identical(par, .processSwarm(opt.out, cn, rn, FALSE))
  
  par <- par * 1 / rowSums(par)
  expect_identical(par, .processSwarm(opt.out, cn, rn, TRUE))
})

test_that("check that .processConvergence returns the correct result", {
  opt.out <- list(
    c(rep(0, 3), 1), c(rep(0, 3), 2), c(rep(0, 3), 3), c(rep(0, 3), 4)
  )
  expected <- c(
    "Maximal number of function evaluations reached.",
    "Maximal number of iterations reached.",
    "Maximal number of restarts reached.",
    "Maximal number of iterations without improvement reached."
  )
  output <- .processConvergence(opt.out)
  expect_identical(output, expected)
})

test_that("check that adjustFractions outputs the expected result", {
  
  ###TEST1####
  #arg binary = TRUE
  fractions <- getData(CIMseqSwarm_test, "fractions")
  
  cnc <- cellNumberPerClass(CIMseqSinglets_test, CIMseqMultiplets_test) %>%
  {setNames(pull(., medianCellNumber), pull(., class))}
  cnc <- cnc[match(colnames(fractions), names(cnc))]
  
  cnm <- estimateCells(CIMseqSinglets_test, CIMseqMultiplets_test) %>%
    filter(sampleType == "Multiplet") %>%
    {setNames(pull(., estimatedCellNumber), pull(., sample))}
  cnm <- cnm[match(rownames(fractions), names(cnm))]
  
  frac.renorm <- t(t(fractions) / cnc)
  rs <- rowSums(frac.renorm)
  rs[rs == 0] <- 1
  frac.renorm <- frac.renorm / rs
  est_cells <- frac.renorm * cnm
  expected1 <- expected3 <- (est_cells >= 0.5) * 1L
  expected2 <- round(est_cells)
  
  storage.mode(expected1) <- "integer"
  storage.mode(expected2) <- "numeric"
  storage.mode(expected3) <- "integer"
  
  #run function
  output1 <- adjustFractions(
    CIMseqSinglets_test, CIMseqMultiplets_test, CIMseqSwarm_test, binary = TRUE
  )
  
  #test
  expect_identical(expected1, output1)
  
  ###TEST2####
  #arg binary = FALSE
  output2 <- adjustFractions(
    CIMseqSinglets_test, CIMseqMultiplets_test, CIMseqSwarm_test, binary = FALSE
  )
  
  #test
  expect_identical(expected2, output2)
  
  ###TEST3####
  #theoretical.max arg != NULL
  output3 <- adjustFractions(
    CIMseqSinglets_test, CIMseqMultiplets_test, CIMseqSwarm_test, binary = TRUE,
    theoretical.max = 1
  )
  expected3['m.NJB00204.G04', 'HOS'] <- 0L
  expected3['m.NJB00204.A02', 'HCT116'] <- 0L
  expected3['m.NJB00204.D07', 'HOS'] <- 0L
  expect_identical(output3, expected3)
  
  ###TEST4####
  expect_silent(adjustFractions(
    CIMseqSinglets_test, CIMseqMultiplets_test, 
    getData(CIMseqSwarm_test, "fractions")
  ))
  
  ###TEST5####
  tmp <- CIMseqSwarm_test
  frac <- getData(CIMseqSwarm_test, "fractions")
  colnames(frac) <- paste0("s", colnames(frac))
  tmp@fractions <- frac
  expect_error(adjustFractions(
    CIMseqSinglets_test, CIMseqMultiplets_test, tmp
  ))

  ###TEST6: empty ERCC controls (e.g. UMI-based droplet data)####
  sng_no_ercc <- CIMseqSinglets_test
  getData(sng_no_ercc, "counts.ercc") <- matrix(nrow = 0, ncol = 0)
  mul_no_ercc <- CIMseqMultiplets_test
  getData(mul_no_ercc, "counts.ercc") <- matrix(nrow = 0, ncol = 0)

  adj_bin <- adjustFractions(sng_no_ercc, mul_no_ercc, CIMseqSwarm_test, binary = TRUE)
  expect_true(is.matrix(adj_bin))
  expect_true(all(adj_bin %in% c(0L, 1L)))
  expect_equal(dim(adj_bin), dim(getData(CIMseqSwarm_test, "fractions")))

  adj_cont <- adjustFractions(sng_no_ercc, mul_no_ercc, CIMseqSwarm_test, binary = FALSE)
  expect_true(is.matrix(adj_cont))
  expect_true(all(adj_cont >= 0))
})



################################################################################
#                                                                              #
#                                C++ functions                                 #
#                                                                              #
################################################################################


################################################################################
##          ARMADILLO FUNCTIONS TO GENERATE SYNTHETIC MULTIPLETS              ##
################################################################################

##run test normalizeFractions
test_that("check that normalizeFractions outputs the expected result", {
  
  ###TEST1####
  #prepare normal input data
  fractions <- c(0.1, 0.2)
  
  #setup expected data
  expected <- matrix(fractions / sum(fractions))
  
  #run function
  output <- normalizeFractions(fractions)
  
  #test
  expect_equal(output, expected)
})

##run test sampleSinglets
test_that("check that sampleSinglets outputs the expected result", {
  
  ###TEST1####
  #prepare normal input data
  classes <- rep(LETTERS[1:3], each = 2)
  
  #setup expected data
  a <- c(0, 1)
  b <- c(2, 3)
  c <- c(4, 5)
  
  #run function
  output <- sampleSinglets(classes) #returns a matrix
  
  #test
  expect_true(length(output) == 3)
  expect_true(output[1] %in% a)
  expect_true(output[2] %in% b)
  expect_true(output[3] %in% c)
})

##run test subsetSinglets
test_that("check that subsetSinglets outputs the expected result", {
  
  ###TEST1####
  #prepare normal input data
  singlets <- matrix(rep(1:10, each = 10), ncol = 10)
  idx <- c(0, 7)
  
  #setup expected data
  a <- 1
  b <- 8
  
  #run function
  output <- lapply(1:10, function(x) {
    set.seed(30932 + x)
    subsetSinglets(singlets, idx)
  }) %>%
    do.call("rbind", .)
  
  #test
  expect_true(all(output[, 1] == a))
  expect_true(all(output[, 2] == b))
  
  ###TEST2####
  #prepare normal input data
  classes <- rep(letters[1:4], each = 5)
  a <- rep(1, 10)
  b <- rep(2, 10)
  c <- rep(3, 10)
  d <- rep(4, 10)
  singlets <- cbind(
    a, a, a, a, a, b, b, b, b, b, c, c, c, c, c, d, d, d, d, d
  )
  rownames(singlets) <- LETTERS[1:nrow(singlets)]
  n <- 10
  
  #setup expected data
  expected <- matrix(rep(1:4, each = 10), nrow = 10)
  storage.mode(expected) <- "numeric"
  
  #run function
  set.seed(82390)
  idx <- purrr::map(1:n, ~sampleSinglets(classes))
  
  #check the indexes first
  idxCheck <- purrr::map_dfc(idx, function(i) tibble::tibble(classes[i + 1]))
  expect_true(all("a" == unname(unlist(idxCheck[1, ]))))
  expect_true(all("b" == unname(unlist(idxCheck[2, ]))))
  expect_true(all("c" == unname(unlist(idxCheck[3, ]))))
  expect_true(all("d" == unname(unlist(idxCheck[4, ]))))
  
  #run subsetSinglets
  output <- purrr::map(idx, ~subsetSinglets(singlets, .x))
  
  #test
  expect_true(all(purrr::map_lgl(output, ~identical(.x, expected))))
})

##run test adjustAccordingToFractions
test_that("check that adjustAccordingToFractions outputs the expected result", {
  
  ###TEST1####
  #prepare normal input data
  singlets <- matrix(rep(1:10, each = 10), ncol = 10) * 0.5
  fractions <- rep(c(0.1, 0.9), each = 5)
  
  #setup expected data
  expected <- t(t(singlets) * fractions)
  
  #run function
  output <- adjustAccordingToFractions(fractions, singlets)
  
  #test
  expect_identical(output, expected)
})

##run test multipletSums
test_that("check that multipletSums outputs the expected result", {
  
  ###TEST1####
  #prepare normal input data
  singlets <- matrix(c(rep(0.5, 10), rep(2:10, each = 10)), ncol = 10)
  
  #setup expected data
  ##note that R rounds down with 0.5 i.e. round(54.5) gives 54 whereas Armadillo
  ##gives 55. Due to this, ceiling is used when generating expected.
  expected <- matrix(ceiling(rowSums(singlets)))
  
  #run function
  output <- multipletSums(singlets)
  
  #test
  expect_identical(output, expected)
})

##run test vecToMat
test_that("check that vecToMat outputs the expected result", {
  
  ###TEST1####
  #prepare normal input data
  vec <- c(
    rep(1, 10),
    rep(2, 10),
    rep(3, 10)
  )
  names(vec) <- c(
    rep("a", 10),
    rep("b", 10),
    rep("c", 10)
  )
  #setup expected data
  expected <- matrix(vec, nrow = 3, byrow = TRUE)
  
  #run function
  output <- vecToMat(vec, 3, 10)
  
  #test
  expect_identical(output, expected)
})


################################################################################
##                        FUNCTIONS TO CALCULATE COST ARMA                    ##
################################################################################

##run test calculateCostDensity
test_that("check that calculateCostDensity outputs the expected result", {
  
  ###TEST1####
  #prepare normal input data
  set.seed(3289)
  oneMultiplet <- as.integer(runif(10, 1, 10))
  syntheticMultiplets <- matrix(runif(20, 1, 10) + 0.1, ncol = 2)
  
  #setup expected data
  expected <- dpois(oneMultiplet, syntheticMultiplets)
  
  #run function
  storage.mode(oneMultiplet) <- "numeric"
  output <- calculateCostDensity(oneMultiplet, syntheticMultiplets)
  
  #test
  expect_identical(output, expected)
})

##run test calculateLogRowMeans
test_that("check that calculateLogRowMeans outputs the expected result", {
  
  ###TEST1####
  #prepare normal input data
  densities <- matrix(sample(seq(0.001, 0.1, 0.0001), 20), ncol = 2)
  
  #setup expected data
  expected <- matrix(log10(rowMeans(densities)))
  
  #run function
  output <- calculateLogRowMeans(densities)
  
  #test
  expect_identical(output, expected)
})

##run test fixNegInf
test_that("check that fixNegInf outputs the expected result", {
  
  ###TEST1####
  #prepare normal input data
  values <- c(-Inf, rnorm(20), -Inf)
  
  #setup expected data
  tmp <- values
  tmp[is.infinite(tmp)] <- -323.0052
  expected <- matrix(tmp)
  
  #run function
  output <- fixNegInf(values)
  
  #test
  expect_identical(output, expected)
})

##run test costNegSum
test_that("check that costNegSum outputs the expected result", {
  
  ###TEST1####
  #prepare normal input data
  values <- rnorm(20)
  
  #setup expected data
  expected <- -sum(values)
  
  #run function
  output <- costNegSum(values)
  
  #test
  expect_true(all.equal(output, expected))
})

##run test appropriateSinglets
test_that("check that appropriateSinglets outputs the expected result", {
  
  ###TEST1####
  #extract needed variables
  selectInd <- getData(CIMseqSwarm_test, "arguments")$features[[1]]
  singlets <- getData(CIMseqSinglets_test, "counts.cpm")
  n <- getData(CIMseqSwarm_test, "arguments")$nSyntheticMultiplets
  idx <- getData(CIMseqSwarm_test, "singlet.idx")
  
  #setup expected data
  nc <- length(unique(getData(CIMseqSinglets_test, "classification")))
  nr <- prod(length(selectInd), n)
  rn <- paste(rep(rownames(singlets)[selectInd], each = n), 1:n, sep = ".")
  singlets <- singlets[selectInd, ]
  
  col.first.first.gene <- singlets[1, idx[[1]] + 1]
  col.last.first.gene <- singlets[1, idx[[length(idx)]] + 1]
  col.first.last.gene <- singlets[nrow(singlets), idx[[1]] + 1]
  col.last.last.gene <- singlets[nrow(singlets), idx[[length(idx)]] + 1]
  
  #run function
  set.seed(82390)
  output <- appropriateSinglets(CIMseqSinglets_test, idx, selectInd)
  
  #test
  expect_equal(nr, nrow(output))
  expect_equal(nc, ncol(output))
  expect_identical(rn, rownames(output))
  expect_identical(unname(col.first.first.gene), unname(output[1, ]))
  expect_identical(unname(col.last.first.gene), unname(output[400, ]))
  expect_identical(unname(col.first.last.gene), unname(output[nrow(output) - 399, ]))
  expect_identical(unname(col.last.last.gene), unname(output[nrow(output), ]))
  expect_true(all(colnames(output) == sort(colnames(output))))
  expect_identical(
    appropriateSinglets(CIMseqSinglets_test, idx), 
    appropriateSinglets(CIMseqSinglets_test, idx, 1:nrow(singlets))
  )
})

test_that("calculateCosts returns expected costs per multiplet", {
  out <- calculateCosts(CIMseqSinglets_test, CIMseqMultiplets_test, CIMseqSwarm_test)
  expect_equal(unlist(out), getData(CIMseqSwarm_test, "costs"), tolerance = 1e-6)
  expect_named(out, colnames(getData(CIMseqMultiplets_test, "counts")))
})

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

test_that(".costCalculationR matches calculateCostBatch for both roundLambda modes", {
  idx <- getData(CIMseqSwarm_test, "singlet.idx")
  sng_sub <- appropriateSinglets(CIMseqSinglets_test, idx, 1:17)
  mul_vec <- round(getData(CIMseqMultiplets_test, "counts.cpm")[1:17, 1])
  fractions <- c(0.5, 0.3, 0.2)
  
  # Unrounded synthetic multiplets (nGenes x nSyntheticMultiplets)
  sm_unrounded <- adjustAccordingToFractions(fractions, sng_sub) |>
    rowSums() |>
    vecToMat(length(mul_vec), length(idx))
  
  # 1. Default unrounded lambda parity (roundLambda = FALSE)
  cpp_cost <- as.numeric(
    calculateCostBatch(mul_vec, t(sng_sub), fractions, length(idx), roundLambda = FALSE)
  )
  r_cost <- CIMseq:::.costCalculationR(mul_vec, sm_unrounded, roundLambda = FALSE)
  expect_equal(r_cost, cpp_cost, tolerance = 1e-10)
  
  # 2. Legacy rounded lambda parity (roundLambda = TRUE)
  cpp_cost_round <- as.numeric(
    calculateCostBatch(mul_vec, t(sng_sub), fractions, length(idx), roundLambda = TRUE)
  )
  r_cost_round <- CIMseq:::.costCalculationR(mul_vec, sm_unrounded, roundLambda = TRUE)
  expect_equal(r_cost_round, cpp_cost_round, tolerance = 1e-10)
  
  # 3. Extreme underflow case (dpois < 1e-308 in linear space, finite in log-sum-exp)
  extreme_mul <- rep(5000, nrow(sm_unrounded))
  sm_low <- matrix(1, nrow = nrow(sm_unrounded), ncol = ncol(sm_unrounded))
  expect_equal(
    CIMseq:::.costCalculationR(extreme_mul, sm_low),
    -sum(dpois(extreme_mul, lambda = 1, log = TRUE) / log(10)),
    tolerance = 1e-10
  )
})
