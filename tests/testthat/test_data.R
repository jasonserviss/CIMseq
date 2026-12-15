context("CIMseqData")

test_that("check that the CIMseqSinglets function outputs the expected result", {
  expect_silent(CIMseqSinglets(
    getData(CIMseqSinglets_test, "counts"),
    getData(CIMseqSinglets_test, "counts.ercc"),
    getData(CIMseqSinglets_test, "dim.red"),
    getData(CIMseqSinglets_test, "classification")
  ))
})

test_that("check that the CIMseqMultiplets function outputs the expected result", {
  expect_silent(CIMseqMultiplets(
    getData(CIMseqMultiplets_test, "counts"),
    getData(CIMseqMultiplets_test, "counts.ercc"),
    getData(CIMseqMultiplets_test, "features")
  ))
})

test_that("check that the .norm.counts function outputs the expected result", {
    
  ###TEST1####
  #prepare normal input data
  input <- matrix(c(0,1,1,0), nrow = 2, ncol = 2)
  
  #setup expected data
  expected <- matrix(
    c(0, 1000000, 1000000, 0),
    nrow = 2,
    ncol = 2
  )
  
  #run function
  output <- .norm.counts(input)
  
  #test
  expect_true(all.equal(expected, output))
})

test_that("check that the .norm.log.counts function outputs the expected result", {
  c <- getData(CIMseqSinglets_test, "counts")
  expect_true(all.equal(.norm.log.counts(c), log2(.norm.counts(c) + 1)))
})

test_that("check that the .inputCheckSinglets outputs the expected result", {
    
    ###TEST1####
    #non-conforming counts and counts.ercc
    #setup input
    counts <- matrix(1:10, ncol = 10)
    counts.ercc <- matrix(1:11, ncol = 11)
    classification <- rep("A", 10)
    dim.red <- matrix(1:20, nrow = 10)
    
    #test
    expect_message(
      .inputCheckSinglets(
        counts, counts.ercc, dim.red, classification
      )
    )
    
    ###TEST2####
    #NA's present
    #setup input
    counts <- matrix(NA, ncol = 10)
    counts.ercc <- matrix(NA, ncol = 11)
    
    #test
    expect_message(
      .inputCheckSinglets(
        counts, counts.ercc, dim.red, classification
      )
    )
    
    ###TEST3####
    #classification too few
    expect_message(
      .inputCheckSinglets(
        counts, counts.ercc, dim.red, classification[1:2]
      )
    )
    
    ###TEST4####
    #dim.red too few
    expect_message(
      .inputCheckSinglets(
        counts, counts.ercc, dim.red[1:5, ], classification
      )
    )
})

test_that("check that the .inputCheckMultiplets outputs the expected result", {
  
  ###TEST1####
  #non-conforming counts and counts.ercc
  #setup input
  counts <- matrix(1:10, ncol = 10)
  counts.ercc <- matrix(1:11, ncol = 11)
  classification <- rep("A", 10)
  dim.red <- matrix(1:20, nrow = 10)
  features <- numeric()
  
  #test
  expect_message(.inputCheckMultiplets(counts, counts.ercc, features))
  
  ###TEST2####
  #NA's present
  #setup input
  counts <- matrix(NA, ncol = 10)
  counts.ercc <- matrix(NA, ncol = 11)
  
  #test
  expect_message(.inputCheckMultiplets(counts, counts.ercc, features))
})

test_that("check that estimateCells outputs the expected result", {
    
  ###TEST1####
  #setup expected data
  expected1 <- tibble::tibble(
    sampleType=c(rep("Singlet", 79), rep("Multiplet", 3))
  )
  
  expected2 <- tibble::tibble(
    frac.ercc = c("s.NJB00201.G12" = 0),
    estimatedCellNumber = c("s.NJB00201.G12" = 1)
  )
  
  expected3 <- tibble::tibble(
    frac.ercc = c("m.NJB00204.A02" = 0),
    estimatedCellNumber = c("m.NJB00204.A02" = 2)
  )
  
  #run function
  output <- estimateCells(CIMseqSinglets_test, CIMseqMultiplets_test)
  firstRow <- output %>%
    dplyr::slice(1) %>%
    dplyr::select(frac.ercc:estimatedCellNumber) %>%
    round()
  lastRow <- output %>%
    dplyr::slice(nrow(output)) %>%
    dplyr::select(frac.ercc:estimatedCellNumber) %>%
    round()
  
  #test
  expect_identical(expected1, dplyr::select(output, `sampleType`))
  expect_identical(expected2, firstRow)
  expect_identical(expected3, lastRow)
  expect_type(output$sample, "character")
  expect_type(output$sampleType, "character")
  expect_type(output$frac.ercc, "double")
  expect_type(output$estimatedCellNumber, "double")
})

test_that("check that estimateCells gives error with all 0 ercc", {
  ercc <- getData(CIMseqSinglets_test, "counts.ercc")
  ercc[ ,1] <- rep(0, nrow(ercc))
  tmp <- CIMseqSinglets_test
  getData(tmp, "counts.ercc") <- ercc
  expect_warning(estimateCells(tmp, CIMseqMultiplets_test))
  
  ercc[ ,2:6] <- rep(0, nrow(ercc) * 5)
  getData(tmp, "counts.ercc") <- ercc
  expect_warning(estimateCells(tmp, CIMseqMultiplets_test))
})

test_that("estimateCells correct with theoretical.max argument non-null", {
  theoretical.max <- 2
  output <- estimateCells(
    CIMseqSinglets_test, CIMseqMultiplets_test, 
    theoretical.max = theoretical.max
  )
  expect_true(max(pull(output, estimatedCellNumber)) <= theoretical.max)
})

test_that("ERCC-free objects work across estimateCells, c(), and CIMseqSwarm", {
  sng_counts <- getData(CIMseqSinglets_test, "counts")
  mul_counts <- getData(CIMseqMultiplets_test, "counts")
  dim_red    <- getData(CIMseqSinglets_test, "dim.red")
  classes    <- getData(CIMseqSinglets_test, "classification")
  features   <- getData(CIMseqMultiplets_test, "features")

  # 1. Constructors emit informational message when counts.ercc is empty
  expect_message(
    sng_no_ercc <- CIMseqSinglets(
      counts = sng_counts,
      counts.ercc = matrix(nrow = 0, ncol = 0),
      dim.red = dim_red,
      classification = classes
    ),
    "No ERCC controls"
  )
  expect_message(
    mul_no_ercc <- CIMseqMultiplets(
      counts = mul_counts,
      counts.ercc = matrix(nrow = 0, ncol = 0),
      features = features
    ),
    "No ERCC controls"
  )

  # 2. estimateCells defaults cells.per.multiplet = 2 with message and
  # returns NA frac.ercc
  expect_message(
    est_default <- estimateCells(sng_no_ercc, mul_no_ercc),
    "defaulting cells.per.multiplet = 2"
  )
  expect_identical(
    colnames(est_default),
    c("sample", "sampleType", "frac.ercc", "estimatedCellNumber")
  )
  expect_true(all(is.na(est_default$frac.ercc)))
  expect_equal(
    median(est_default$estimatedCellNumber[est_default$sampleType == "Multiplet"]),
    2
  )

  # 3. Custom cells.per.multiplet scales multiplet cell numbers
  # proportionally & respects theoretical.max
  est_scaled <- estimateCells(
    sng_no_ercc, mul_no_ercc,
    theoretical.max = 3, cells.per.multiplet = 3.5
  )
  expect_equal(
    est_scaled$estimatedCellNumber[est_scaled$sampleType == "Multiplet"],
    pmin(est_default$estimatedCellNumber[est_default$sampleType == "Multiplet"] * (3.5 / 2), 3)
  )

  # 4. Concatenating ERCC-free objects with c() succeeds without rowname errors
  sng_cat <- expect_no_error(c(sng_no_ercc, sng_no_ercc))
  mul_cat <- expect_no_error(c(mul_no_ercc, mul_no_ercc))
  expect_equal(ncol(getData(sng_cat, "counts")), ncol(sng_counts) * 2L)
  expect_equal(ncol(getData(mul_cat, "counts")), ncol(mul_counts) * 2L)

  # 5. End-to-end CIMseqSwarm and calculateEdgeStats with cells.per.multiplet
  swm_no_ercc <- expect_no_error(
    CIMseqSwarm(
      sng_no_ercc, mul_no_ercc,
      maxiter = 2L, swarmsize = 10L, nSyntheticMultiplets = 10L,
      cells.per.multiplet = 2.5, seed = 11L
    )
  )
  expect_equal(getData(swm_no_ercc, "cells.per.multiplet"), 2.5)
  edge_stats <- expect_no_error(
    calculateEdgeStats(swm_no_ercc, sng_no_ercc, mul_no_ercc)
  )
  expect_s3_class(edge_stats, "tbl_df")
})

test_that("norm.to scaling and character features work as expected", {
  sng_counts <- getData(CIMseqSinglets_test, "counts")
  mul_counts <- getData(CIMseqMultiplets_test, "counts")
  sng_ercc   <- getData(CIMseqSinglets_test, "counts.ercc")
  mul_ercc   <- getData(CIMseqMultiplets_test, "counts.ercc")
  dim_red    <- getData(CIMseqSinglets_test, "dim.red")
  classes    <- getData(CIMseqSinglets_test, "classification")
  feat_idx   <- 1:10
  feat_names <- rownames(mul_counts)[feat_idx]

  # 1. Custom norm.to = 1e4 scales counts.cpm and counts.log accurately
  sng_10k <- CIMseqSinglets(
    sng_counts, sng_ercc, dim_red, classes, norm.to = 1e4
  )
  expect_equal(getData(sng_10k, "norm.to"), 1e4)
  expect_equal(
    unname(colSums(getData(sng_10k, "counts.cpm"))),
    rep(1e4, ncol(sng_counts))
  )
  expect_equal(
    getData(sng_10k, "counts.log"),
    log2(getData(sng_10k, "counts.cpm") + 1)
  )

  # 2. Character features match row indices and drop unmatched genes with message
  mul_chr <- expect_silent(
    CIMseqMultiplets(mul_counts, mul_ercc, features = feat_names, norm.to = 1e4)
  )
  expect_identical(getData(mul_chr, "features"), as.integer(feat_idx))
  expect_equal(
    unname(colSums(getData(mul_chr, "counts.cpm"))),
    rep(1e4, ncol(mul_counts))
  )

  expect_message(
    mul_partial <- CIMseqMultiplets(
      mul_counts, mul_ercc,
      features = c(feat_names[1:3], "NOT_A_REAL_GENE")
    ),
    "Dropped 1 unmatched features"
  )
  expect_identical(getData(mul_partial, "features"), 1:3)

  # 3. Concatenation with c() preserves matching norm.to and errors on mismatch
  sng_10k_cat <- c(sng_10k, sng_10k)
  expect_equal(getData(sng_10k_cat, "norm.to"), 1e4)
  expect_equal(
    unname(colSums(getData(sng_10k_cat, "counts.cpm"))),
    rep(1e4, ncol(sng_counts) * 2L)
  )

  sng_1m <- CIMseqSinglets(
    sng_counts, sng_ercc, dim_red, classes, norm.to = 1e6
  )
  expect_error(c(sng_10k, sng_1m), "norm.to")
})
