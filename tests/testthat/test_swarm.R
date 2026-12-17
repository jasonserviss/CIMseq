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
  cnm <- cnm[match(names(cnm), rownames(fractions))]
  
  frac.renorm <- t(t(fractions) / cnc)
  expected1 <- round(frac.renorm * cnm)
  expected2 <- expected1
  expected1[expected1 > 0] <- 1
  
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
  expected3 <- expected2
  expected3['m.NJB00204.G04', 'HOS'] <- 0
  expected3['m.NJB00204.A02', 'HCT116'] <- 0
  expected3['m.NJB00204.D07', 'HOS'] <- 0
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

# test_that("check that calculateCost and cost give identical results", {
#   
#   ###TEST1####
#   #prepare normal input data
#   selectInd <- getData(CIMseqSwarm_test, "arguments")$features[[1]]
#   singletIdx <- getData(CIMseqSwarm_test, "singletIdx")
#   singletSubset <- appropriateSinglets(CIMseqSinglets_test, singletIdx, selectInd)
#   t.singletSubset <- t(singletSubset)
#   
#   m <- "m.NJB00204.G04"
#   oneMultiplet <- ceiling(getData(CIMseqMultiplets_test, "counts.cpm")[, m])
#   fractions <- as.numeric(getData(CIMseqSwarm_test, "fractions")[m, ])
#   n <- getData(CIMseqSwarm_test, "arguments")$nSyntheticMultiplets
#   
#   adj <- adjustAccordingToFractions(fractions, singletSubset)
#   rm <- multipletSums(adj)
#   sm <- vecToMat(rm, length(oneMultiplet), n)
#   
#   #expected
#   expected <- cost(oneMultiplet, singletSubset, fractions, n)
#   expected2 <- .costCalculationR(oneMultiplet, sm)
#   
#   #output
#   output <- calculateCost(oneMultiplet, t.singletSubset, fractions, n)
#   
#   #test
#   expect_equal(expected, output)
#   expect_equal(expected2, output)
#   
#   #check with "simple example"
#   #setup input data
#   classes <- rep(letters[1:2], each = 2)
#   singlets <- matrix(c(rep(1:10, 2), rep(11:20, 2)), ncol = 4)
#   rownames(singlets) <- LETTERS[1:nrow(singlets)]
#   n <- 2
#   
#   sm <- purrr::map(1:n, ~sampleSinglets(classes)) %>%
#     purrr::map(., ~subsetSinglets(singlets, .x)) %>%
#     purrr::map2(., 1:n, function(x, i) {
#       rownames(x) <- paste(rownames(singlets), i, sep = ".")
#       x
#     }) %>%
#     purrr::map(., function(x) {colnames(x) <- sort(unique(classes)); x}) %>%
#     do.call("rbind", .) %>%
#     .[order(rownames(.)), ]
#   
#   fractions <- rep(0.5, 2)
#   multiplets <- matrix(rep(rowSums(singlets[,2:3]), 2), ncol = 2)
#   oneMultiplet <- multiplets[, 1]
#   
#   #calculate cost "by hand"
#   adj <- t(t(sm) * fractions)
#   rs <- rowSums(adj)
#   sm.hand <- matrix(rs, ncol = 2, byrow = TRUE)
#   dp <- dpois(round(oneMultiplet), sm.hand)
#   rm <- rowMeans(dp)
#   lrm <- log10(rm)
#   lrm[is.infinite(lrm)] <- -323.0052
#   cost <- sum(lrm) * (-1)
#   
#   #calculate cost with c++ fun
#   cost.cpp <- calculateCost(oneMultiplet, t(sm), fractions, n)
#   
#   #test
#   expect_equal(cost.cpp, cost)
# })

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

test_that("calculateCosts returns expected costs per multiplet", {
  out <- calculateCosts(CIMseqSinglets_test, CIMseqMultiplets_test, CIMseqSwarm_test)
  expect_equal(unlist(out), getData(CIMseqSwarm_test, "costs"), tolerance = 1e-6)
  expect_named(out, colnames(getData(CIMseqMultiplets_test, "counts")))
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
