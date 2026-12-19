test_that(".curveball_step preserves exact row sums, column sums, and binary values", {
  set.seed(42)
  mat <- matrix(
    c(
      1L, 1L, 0L, 0L,
      1L, 0L, 1L, 0L,
      0L, 1L, 0L, 1L,
      0L, 0L, 1L, 1L,
      1L, 1L, 1L, 0L
    ),
    nrow = 5L, byrow = TRUE
  )

  perm <- CIMseq:::.curveball_step(mat, n_steps = 100L)

  expect_identical(dim(perm), dim(mat))
  expect_true(all(perm %in% c(0L, 1L)))
  expect_identical(rowSums(perm), rowSums(mat))
  expect_identical(colSums(perm), colSums(mat))

  # Edge case: 1-row matrix returns unchanged
  one_row <- mat[1L, , drop = FALSE]
  expect_identical(CIMseq:::.curveball_step(one_row, n_steps = 10L), one_row)
})

test_that("calculateEdgeStatsPerm matches calculateEdgeStats schema and is reproducible", {
  res_perm <- calculateEdgeStatsPerm(
    CIMseqSwarm_test, CIMseqSinglets_test, CIMseqMultiplets_test,
    n.perm = 50L, seed = 11L
  )
  res_std <- calculateEdgeStats(
    CIMseqSwarm_test, CIMseqSinglets_test, CIMseqMultiplets_test
  )

  expect_s3_class(res_perm, "tbl_df")
  expect_true(all(c("from", "to", "weight", "pval", "expected.edges", "score") %in% colnames(res_perm)))
  expect_equal(nrow(res_perm), nrow(res_std))
  expect_true(all(res_perm$pval > 0 & res_perm$pval <= 1))

  # Observed weights match calculateEdgeStats identically
  joined <- dplyr::inner_join(
    res_perm, res_std,
    by = c("from", "to"), suffix = c(".perm", ".std")
  )
  expect_equal(joined$weight.perm, joined$weight.std)

  # Mirrored pairs (from, to) and (to, from) have identical p-values and weights
  rev_joined <- dplyr::inner_join(
    res_perm, res_perm,
    by = c("from" = "to", "to" = "from")
  )
  expect_equal(rev_joined$weight.x, rev_joined$weight.y)
  expect_equal(rev_joined$pval.x, rev_joined$pval.y)

  # Reproducibility with identical seed
  res_perm2 <- calculateEdgeStatsPerm(
    CIMseqSwarm_test, CIMseqSinglets_test, CIMseqMultiplets_test,
    n.perm = 50L, seed = 11L
  )
  expect_identical(res_perm, res_perm2)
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

test_that(".calculateP computes symmetric p-values and deduplicates FDR tests", {
  # Construct a synthetic binary adjacency matrix (6 multiplets x 3 cell types)
  # A and B co-occur in 4 multiplets; C never co-occurs with A or B
  adj <- matrix(
    c(
      1, 1, 0,
      1, 1, 0,
      1, 1, 0,
      1, 1, 0,
      1, 0, 0,
      0, 0, 1
    ),
    nrow = 6, byrow = TRUE,
    dimnames = list(paste0("m", 1:6), c("TypeA", "TypeB", "TypeC"))
  )

  res <- CIMseq:::.calculateP(adj, CIMseq:::.calculateWeight(adj))

  # 1. Both directions exist for backward compatibility, with identical weights & p-values
  ab <- dplyr::filter(res, from == "TypeA", to == "TypeB")
  ba <- dplyr::filter(res, from == "TypeB", to == "TypeA")
  expect_equal(nrow(ab), 1)
  expect_equal(nrow(ba), 1)
  expect_identical(ab$weight, 4L)
  expect_identical(ab$weight, ba$weight)
  expect_identical(ab$pval, ba$pval)

  # 2. FDR is adjusted across choose(3, 2) = 3 unique pairs (not 6 directed pairs)
  # Raw hypergeometric p-value for TypeA-TypeB:
  # weight = 4, m = 5, n = 5, k = 4 -> phyper(3, 5, 5, 4, lower.tail = FALSE)
  raw_p_ab <- stats::phyper(3, m = 5, n = 5, k = 4, lower.tail = FALSE)
  expected_fdr_ab <- stats::p.adjust(c(raw_p_ab, 1, 1), method = "fdr")[1]
  expect_equal(ab$pval, expected_fdr_ab)

  # 3. Zero-weight pairs receive pval == 1
  ac <- dplyr::filter(res, from == "TypeA", to == "TypeC")
  expect_identical(ac$weight, 0L)
  expect_equal(ac$pval, 1)
})

#run test getCellsForMultiplet
test_that("check that getCellsForMultiplet outputs the expected result", {
  
  ###TEST1####
  #setup expected data
  sample <- "m.NJB00204.G04"
  expected <- tibble(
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
  expected <- tibble(
    sample = rep(samples, each = 2),
    cells = c("HCT116", "A375", "HOS", "HCT116", "HOS", "A375")
  )
  
  #run function
  output <- getCellsForMultiplet(
    CIMseqSwarm_test, CIMseqSinglets_test, CIMseqMultiplets_test
  ) |> arrange(sample)
  
  #test
  expect_identical(output, expected)
})

test_that("batch cost parity and untested swarm helpers work as expected", {
  idx <- getData(CIMseqSwarm_test, "singlet.idx")
  sng_sub <- t(appropriateSinglets(CIMseqSinglets_test, idx, 1:17))
  mul_vec <- round(getData(CIMseqMultiplets_test, "counts.cpm")[1:17, 1])
  w_mat <- cbind(c(0.5, 0.3, 0.2), c(0.1, 0.8, 0.1))

  batch_costs <- as.numeric(calculateCostBatch(mul_vec, sng_sub, w_mat, length(idx)))
  expect_equal(batch_costs[1], calculateCost(mul_vec, sng_sub, w_mat[, 1], length(idx)))
  expect_equal(batch_costs[2], calculateCost(mul_vec, sng_sub, w_mat[, 2], length(idx)))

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
  total_cost <- calculateCosts(sng, mul, swm)[[1]]
  expect_equal(cost_sum, total_cost, tolerance = 1e-3)
})

test_that(".backTransform reshapes long singlet subsets to wide gene-by-draw matrices", {
  mat <- matrix(1:12, nrow = 6, ncol = 2, dimnames = list(paste0("G", rep(1:2, each = 3), ".", 1:3), c("C1", "C2")))
  wide <- CIMseq:::.backTransform(mat, n = 3)
  expect_equal(dim(wide), c(2L, 6L))
  expect_identical(rownames(wide), c("G1", "G2"))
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

