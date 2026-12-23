
test_that("calculateEdgeStatsPerm detects rare interacting niche pairs against singlet abundance", {
  set.seed(42)
  
  # 1. Singlet tissue abundances: Paneth and Stem are rare (5% each),
  #    while Enterocyte and Goblet make up the bulk of the tissue (45% each)
  classes <- c(
    rep("Paneth", 5),
    rep("Stem", 5),
    rep("Enterocyte", 45),
    rep("Goblet", 45)
  )
  n_sng <- length(classes)
  
  sng_counts <- matrix(
    10L, nrow = 4L, ncol = n_sng,
    dimnames = list(paste0("G", 1:4), paste0("S", seq_len(n_sng)))
  )
  sng_ercc <- matrix(
    100L, nrow = 2L, ncol = n_sng,
    dimnames = list(paste0("ERCC-", 1:2), colnames(sng_counts))
  )
  
  sng <- CIMseqSinglets(
    counts = sng_counts,
    counts.ercc = sng_ercc,
    dim.red = matrix(0, nrow = n_sng, ncol = 2L),
    classification = classes
  )
  
  # 2. Construct 25 doublets:
  #    - 14 Paneth-Stem niche multiplets (strong positive control)
  #    - 11 random Enterocyte-Goblet background multiplets
  n_mul <- 25L
  mul_counts <- matrix(
    20L, nrow = 4L, ncol = n_mul,
    dimnames = list(paste0("G", 1:4), paste0("M", seq_len(n_mul)))
  )
  mul_ercc <- matrix(
    50L, nrow = 2L, ncol = n_mul,
    dimnames = list(paste0("ERCC-", 1:2), colnames(mul_counts))
  )
  
  mul <- CIMseqMultiplets(
    counts = mul_counts,
    counts.ercc = mul_ercc,
    features = 1:4
  )
  
  # Deconvolved fractions matching the 14 Paneth-Stem and 11 Enterocyte-Goblet doublets
  fracs <- matrix(
    0, nrow = n_mul, ncol = 4L,
    dimnames = list(colnames(mul_counts), c("Enterocyte", "Goblet", "Paneth", "Stem"))
  )
  fracs[1:14, c("Paneth", "Stem")] <- 0.5
  fracs[15:25, c("Enterocyte", "Goblet")] <- 0.5
  
  swm <- new(
    "CIMseqSwarm",
    fractions = fracs,
    costs = rep(10, n_mul),
    convergence = rep("Converged", n_mul),
    stats = tibble::tibble(),
    singlet.idx = list(1:4),
    arguments = tibble::tibble(nSyntheticMultiplets = 10L)
  )
  
  res <- calculateEdgeStatsPerm(swm, sng, mul, n.perm = 1000L, seed = 42L)
  
  # Paneth-Stem should be strongly enriched (observed = 14 vs expected < 1)
  ps_row <- dplyr::filter(res, from == "Paneth", to == "Stem")
  expect_equal(ps_row$weight, 14L)
  expect_lt(ps_row$expected.edges, 1.0)
  expect_gt(ps_row$score, 10)
  expect_lt(ps_row$pval, 0.01)
  
  # Abundant Enterocyte-Goblet background collisions should not be enriched
  eg_row <- dplyr::filter(res, from == "Enterocyte", to == "Goblet")
  expect_equal(eg_row$weight, 11L)
  expect_gt(eg_row$pval, 0.05)
})


#run test getMultipletsForEdge
test_that("check that getMultipletsForEdge outputs the expected result", {
  
  ###TEST1####
  #setup expected data
  #A1 and B1 should have an edge
  #I1 and J1 should have an edge
  expected1 <- tibble::tibble(
    sample = "m.NJB00204.G04",
    from = "A375",
    to = "HOS"
  )
  expected2 <- tibble::tibble(
    sample = "m.NJB00204.D07",
    from = "HCT116",
    to = "HOS"
  )
  expected3 <- tibble::tibble(
    sample = c("m.NJB00204.A02", "m.NJB00204.G04"),
    from = c("A375", "A375"),
    to = c("HCT116", "HOS")
  )
  
  #run function
  output1 <- getMultipletsForEdge(
    CIMseqSwarm_test, CIMseqSinglets_test, CIMseqMultiplets_test,
    data.frame("A375", "HOS")
  )
  output2 <- getMultipletsForEdge(
    CIMseqSwarm_test, CIMseqSinglets_test, CIMseqMultiplets_test,
    data.frame("HCT116", "HOS")
  )
  output3 <- getMultipletsForEdge(
    CIMseqSwarm_test, CIMseqSinglets_test, CIMseqMultiplets_test,
    data.frame(c("A375", "A375"), c("HCT116", "HOS"))
  )
  
  #test
  expect_identical(output1, expected1)
  expect_identical(output2, expected2)
  expect_identical(output3, expected3)
})

##run test getEdgesForMultiplet
test_that("check that getEdgesForMultiplet outputs the expected result", {
  
  ###TEST1####
  #setup expected data
  expected1 <- tibble::tibble(
    sample = c("m.NJB00204.D07", "m.NJB00204.D07"),
    from =  c("HOS", "HCT116"),
    to = c("HCT116", "HOS")
  )
  expected2 <- tibble::tibble(
    sample = c("m.NJB00204.G04", "m.NJB00204.G04"),
    from = c("HOS", "A375"),
    to = c("A375", "HOS")
  )
  
  #run function
  output1 <- getEdgesForMultiplet(
    CIMseqSwarm_test, CIMseqSinglets_test, CIMseqMultiplets_test, 'm.NJB00204.D07'
  )
  output2 <- getEdgesForMultiplet(
    CIMseqSwarm_test, CIMseqSinglets_test, CIMseqMultiplets_test, 'm.NJB00204.G04'
  )
  
  #test
  expect_identical(output1, expected1)
  expect_identical(output2, expected2)
  
  ###TEST2####
  #setup expected data
  expected1 <- tibble::tibble(
    sample = rep(c("m.NJB00204.G04", "m.NJB00204.D07"), 2),
    from = c("HOS", "HOS", "A375", "HCT116"),
    to = c("A375", "HCT116", "HOS", "HOS")
  )
  
  #run function
  output1 <- getEdgesForMultiplet(
    CIMseqSwarm_test, CIMseqSinglets_test, CIMseqMultiplets_test,
    c('m.NJB00204.G04', 'm.NJB00204.D07')
  )
  
  #test
  expect_identical(output1, expected1)
})

test_that("check that calculateEdgeStats outputs the expected result", {
  
  ###TEST1####
  #.calculateWeight
  #setup input data
  mat <- structure(
    c(
      1, 1, 0, 1, 1, 0, 0, 1, 1, 0, 0, 1, 1, 0, 1, 0, 0,
      0, 0, 1, 1, 1, 0, 1, 1, 1, 0, 0, 1, 1
    ),
    .Dim = c(10L, 3L), .Dimnames = list(NULL, c("A", "B", "C"))
  )
  
  #setup expected data
  expected <- c(2L, 5L, 2L, 3L, 5L, 3L)
  
  #run function
  output <- .calculateWeight(mat)
  
  #test
  expect_identical(expected, output$weight)
  
  ###TEST2####
  #test with theoretical.max arg != NULL
  expect_true(!identical(
    calculateEdgeStats(CIMseqSwarm_test, CIMseqSinglets_test, CIMseqMultiplets_test, theoretical.max = NULL),
    calculateEdgeStats(CIMseqSwarm_test, CIMseqSinglets_test, CIMseqMultiplets_test, theoretical.max = 1)
  ))
})

test_that(".calculateP computes directional binomial enrichment and FDR adjustment work", {
  mat <- matrix(
    c(1, 1, 0,
      1, 1, 0,
      0, 1, 1,
      1, 0, 1,
      1, 0, 0),
    nrow = 5, byrow = TRUE,
    dimnames = list(paste0("r", 1:5), c("C1", "C2", "C3"))
  )
  out <- CIMseq:::.calculateP(mat, CIMseq:::.calculateWeight(mat))
  expect_equal(nrow(out), 6L)
  
  # C1 totals: C1=4, C2=3, C3=2; weights from C1: C2=2, C3=1 (n=3)
  p12 <- stats::binom.test(2, 3, 3 / 5, "greater")$p.value
  p13 <- stats::binom.test(1, 3, 2 / 5, "greater")$p.value
  # C2 weights: C1=2, C3=1 (n=3); C3 weights: C1=1, C2=1 (n=2)
  p21 <- stats::binom.test(2, 3, 4 / 6, "greater")$p.value
  p23 <- stats::binom.test(1, 3, 2 / 6, "greater")$p.value
  p31 <- stats::binom.test(1, 2, 4 / 7, "greater")$p.value
  p32 <- stats::binom.test(1, 2, 3 / 7, "greater")$p.value
  
  raw_p <- c(p21, p31, p12, p32, p13, p23)
  expect_equal(out$pval, stats::p.adjust(raw_p, method = "fdr"))
  
  # Zero-weight fallback returns p = 1 before FDR
  mat_zero <- cbind(mat, C4 = c(0, 0, 0, 0, 1))
  out_zero <- CIMseq:::.calculateP(mat_zero, CIMseq:::.calculateWeight(mat_zero))
  expect_equal(out_zero$pval[out_zero$from == "C4"], rep(1, 3))
})
  
#run test getCellsForMultiplet
test_that("check that getCellsForMultiplet outputs the expected result", {
  
  ###TEST1####
  #setup expected data
  sample <- "m.NJB00204.G04"
  expected <- tibble::tibble(
    sample = rep(sample, 2),
    cells = c("HOS", "A375")
  )
  
  #run function
  output <- getCellsForMultiplet(
    CIMseqSwarm_test, CIMseqSinglets_test, CIMseqMultiplets_test, sample
  )
  
  #test
  expect_identical(output, expected)
  
  ###TEST2####
  #setup expected data
  #m.NJB00204.A02  A375-HCT116
  #m.NJB00204.D07  HCT116-HCT116-HOS
  #m.NJB00204.G04  A375-HOS
  samples <- sort(colnames(getData(CIMseqMultiplets_test, "counts")))
  expected <- tibble::tibble(
    sample = rep(samples, each = 2),
    cells = c("HCT116", "A375", "HOS", "HCT116", "HOS", "A375")
  )
  
  #run function
  output <- getCellsForMultiplet(
    CIMseqSwarm_test, CIMseqSinglets_test, CIMseqMultiplets_test
  ) |> dplyr::arrange(sample)
  
  #test
  expect_identical(output, expected)
})

test_that("batch cost parity and untested swarm helpers work as expected", {
  idx <- getData(CIMseqSwarm_test, "singlet.idx")
  sng_sub <- appropriateSinglets(CIMseqSinglets_test, idx, 1:17)
  mul_vec <- round(getData(CIMseqMultiplets_test, "counts.cpm")[1:17, 1])
  w_mat <- cbind(c(0.5, 0.3, 0.2), c(0.1, 0.8, 0.1))

  batch_costs <- as.numeric(calculateCostBatch(mul_vec, t(sng_sub), w_mat, length(idx), roundLambda = TRUE))

  sm1 <- CIMseq:::.buildSyntheticMultiplets(w_mat[, 1], sng_sub, length(mul_vec), length(idx), round_sums = TRUE)
  sm2 <- CIMseq:::.buildSyntheticMultiplets(w_mat[, 2], sng_sub, length(mul_vec), length(idx), round_sums = TRUE)

  expect_equal(batch_costs[1], CIMseq:::.costCalculationR(mul_vec, sm1, roundLambda = TRUE))
  expect_equal(batch_costs[2], CIMseq:::.costCalculationR(mul_vec, sm2, roundLambda = TRUE))

  expect_equal(
    nrow(calcResiduals(
      CIMseqSinglets_test, CIMseqMultiplets_test, CIMseqSwarm_test,
      include = colnames(getData(CIMseqMultiplets_test, "counts"))[1]
    )),
    length(getData(CIMseqMultiplets_test, "features"))
  )
})


test_that("calculateInteractionDE detects contact-induced and repressed genes",{
    set.seed(42)
    n_genes <- 50
    genes <- paste0("Gene", seq_len(n_genes))

    #1. Build synthetic singlets: 10 TypeA, 10 TypeB

    sng_counts <- matrix(100, nrow = n_genes, ncol = 20)
    rownames(sng_counts) <- genes
    colnames(sng_counts) <- paste0("s", seq_len(20))

    #Make Gene1 specific to TypeA, Gene2 specific to TypeB, Gene3 baseline = 100

    sng_counts[1, 1:10] <- 2000
    sng_counts[1, 11:20] <- 10
    sng_counts[2, 1:10] <- 10
    sng_counts[2, 11:20] <- 2000

    #Gene3 is silent in dissociated singlets (induced upon TypeA-TypeB contact)

    sng_counts[3, ] <- 5

    #Gene4 is expressed in singlets but repressed upon TypeA-TypeB contact

    sng_counts[4, ] <- 1500
    sng_ercc <- matrix(100, nrow = 5, ncol = 20)
    colnames(sng_ercc) <- colnames(sng_counts)
    rownames(sng_ercc) <- paste0("ERCC-", seq_len(5))
    
    sng <- CIMseqSinglets(
        counts = sng_counts,
        counts.ercc = sng_ercc,
        dim.red = matrix(rnorm(40), ncol = 2),
        classification = rep(c("TypeA", "TypeB"), each = 10)
    )

    # 2. Build 8 multiplets: 4 heterotypic TypeA-TypeB, 4 homotypic TypeA-TypeA
      # Add Poisson biological/technical count variance across all samples and genes
      mul_means <- matrix(200, nrow = n_genes, ncol = 8)

      # Heterotypic TypeA-TypeB (m1..m4): Gene3 induced (~2500), Gene4 repressed (~10)
      mul_means[1, 1:4] <- 2010
      mul_means[2, 1:4] <- 2010
      mul_means[3, 1:4] <- 2500
      mul_means[4, 1:4] <- 10

      # Homotypic TypeA-TypeA (m5..m8): baseline expression (no Gene3 induction)
      mul_means[1, 5:8] <- 4000
      mul_means[2, 5:8] <- 20
      mul_means[3, 5:8] <- 10
      mul_means[4, 5:8] <- 3000

      mul_counts <- matrix(
        stats::rpois(n_genes * 8, lambda = as.vector(mul_means)),
        nrow = n_genes,
        ncol = 8,
        dimnames = list(genes, paste0("m", seq_len(8)))
      )

    #Half ERCC reads in doublets (~2 cells per multiplet)

    mul_ercc <- matrix(50, nrow = 5, ncol = 8)
    colnames(mul_ercc) <- colnames(mul_counts)
    rownames(mul_ercc) <- paste0("ERCC-", seq_len(5))
    mul <- CIMseqMultiplets(
        counts = mul_counts,
        counts.ercc = mul_ercc,
        features = 1:10
    )

    #3. Mock CIMseqSwarm object with exact deconvoluted fractions

    fracs <- matrix(
        c(
            0.5, 0.5,
            0.5, 0.5,
            0.5, 0.5,
            0.5, 0.5,
            1.0, 0.0,
            1.0, 0.0,
            1.0, 0.0,
            1.0, 0.0
        ),
        nrow = 8, byrow = TRUE,
        dimnames = list(colnames(mul_counts), c("TypeA", "TypeB"))
    )
    
    swm <- new(
        "CIMseqSwarm",
        fractions = fracs,
        costs = rep(100, 8),
        convergence = rep("Converged", 8),
        stats = tibble::tibble(),
        singlet.idx = list(1:10, 11:20),
        arguments = tibble::tibble(nSyntheticMultiplets = 10L)
    )

    #Test Mode A: one-sample baseline test (control.edges = "none")

    de_none <- calculateInteractionDE(
        swm, sng, mul, from = "TypeA", to = "TypeB", control.edges = "none"
    )
    
    expect_s3_class(de_none, "tbl_df")
    g3_none <- dplyr::filter(de_none, gene == "Gene3")
    g4_none <- dplyr::filter(de_none, gene == "Gene4")
    expect_gt(g3_none$log2FC, 5)
    expect_lt(g3_none$padj, 0.01)
    expect_equal(g3_none$direction, "up")
    expect_lt(g4_none$log2FC, -5)
    expect_lt(g4_none$padj, 0.01)
    expect_equal(g4_none$direction, "down")

    #Test Mode B: two-sample contrast against homotypic control multiplets

    de_homo <- calculateInteractionDE(
        swm, sng, mul, from = "TypeA", to = "TypeB", control.edges = "homotypic"
    )
    g3_homo <- dplyr::filter(de_homo, gene == "Gene3")
    expect_equal(g3_homo$n.target, 4L)
    expect_equal(g3_homo$n.control, 4L)
    expect_gt(g3_homo$log2FC, 5)
    expect_lt(g3_homo$padj, 0.01)
    expect_equal(g3_homo$direction, "up")

    #Test input validation errors

    expect_error(
        calculateInteractionDE(swm, sng, mul, from = "TypeA", to = "TypeA"),
        "distinct cell type names"
    )
    expect_error(
        calculateInteractionDE(swm, sng, mul, from = "TypeA", to = "NonExistent"),
        "must exist in singlet classifications"
    )
})

test_that("calcResiduals computes per-gene residuals and handles include/fractions", {
  sng <- CIMseqSinglets_test
  mul <- CIMseqMultiplets_test
  swm <- CIMseqSwarm_test
  n_feat <- length(getData(mul, "features"))
  mul_ids <- colnames(getData(mul, "counts"))

  # 1. Default run across all multiplets
  # Full Output Schema: Confirms calcResiduals() returns a tibble with gene,
  # sample, and residual columns and n_features * n_multiplets rows.
  res_all <- calcResiduals(sng, mul, swm)
  expect_s3_class(res_all, "tbl_df")
  expect_identical(colnames(res_all), c("gene", "sample", "residual"))
  expect_equal(nrow(res_all), n_feat * length(mul_ids))
  expect_false(any(is.na(res_all$residual)))

  # 2. Single-sample include branch (length(include) == 1)
  # Single vs. Multi-Sample include: Explicitly tests the length(include) == 1
  # matrix-coercion path alongside length(include) > 1, ensuring values match
  # the full run.
  set.seed(123)
  res_one <- calcResiduals(sng, mul, swm, include = mul_ids[1])
  expect_equal(nrow(res_one), n_feat)
  expect_identical(unique(res_one$sample), mul_ids[1])
  expect_equal(res_one$residual, res_all$residual[res_all$sample == mul_ids[1]])

  # 3. Multi-sample include branch (length(include) > 1)
  res_two <- calcResiduals(sng, mul, swm, include = mul_ids[1:2])
  expect_equal(nrow(res_two), n_feat * 2L)
  expect_identical(unique(res_two$sample), mul_ids[1:2])

  # 4. Custom fractions matrix override changes output
  # Custom fractions Override: Confirms passing a custom weight matrix
  # overrides getData(swarm, "fractions").
  w_custom <- getData(swm, "fractions")
  w_custom[] <- 1 / ncol(w_custom)
  res_custom <- calcResiduals(sng, mul, swm, fractions = w_custom)
  expect_false(identical(res_all$residual, res_custom$residual))

  # 5. Sum of per-gene residuals matches total multiplet cost
  # Cost Consistency: Verifies that summing per-gene residuals for a multiplet
  # matches calculateCosts().
  cost_sum <- sum(res_one$residual)
  set.seed(123)
  total_cost <- as.numeric(
    calculateCostBatch(round(getData(mul, "counts.cpm")[getData(mul, "features"), 1]),
      t(appropriateSinglets(sng, getData(swm, "singlet.idx"), getData(mul, "features"))),
      as.numeric(getData(swm, "fractions")[1, ]),
      getData(swm, "arguments")$nSyntheticMultiplets[[1]],
      roundLambda = TRUE
    )
  )
  expect_equal(cost_sum, total_cost, tolerance = 1e-3)
})

test_that("getEdgesForMultiplet handles drop = FALSE, default multipletName, and empty edges", {
  sng <- CIMseqSinglets_test
  mul <- CIMseqMultiplets_test
  swm <- CIMseqSwarm_test
  all_muls <- colnames(getData(mul, "counts"))

  # 1. Default multipletName = NULL returns edges across all multiplets
  res_default <- getEdgesForMultiplet(swm, sng, mul, multipletName = NULL, drop = TRUE)
  expect_s3_class(res_default, "tbl_df")
  expect_identical(colnames(res_default), c("sample", "from", "to"))
  expect_true(all(res_default$sample %in% all_muls))
  expect_false(any(res_default$from == res_default$to))

  # 2. Homotypic multiplet with drop = FALSE returns self-edge (from == to)
  swm_homo <- swm
  frac_homo <- getData(swm, "fractions")
  frac_homo[] <- 0
  frac_homo[, 1] <- 1
  swm_homo@fractions <- frac_homo

  res_self <- getEdgesForMultiplet(
    swm_homo, sng, mul,
    multipletName = all_muls[1], drop = FALSE
  )
  expect_equal(nrow(res_self), 1L)
  expect_identical(res_self$sample, all_muls[1])
  expect_identical(res_self$from, colnames(frac_homo)[1])
  expect_identical(res_self$to, colnames(frac_homo)[1])

  # 3. Same homotypic multiplet with drop = TRUE triggers empty fallback (from = NA, to = NA)
  res_empty <- getEdgesForMultiplet(
    swm_homo, sng, mul,
    multipletName = all_muls[1], drop = TRUE
  )
  expect_identical(
    res_empty,
    tibble::tibble(sample = all_muls[1], from = NA, to = NA)
  )
})

