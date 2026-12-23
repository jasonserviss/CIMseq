
##run test coloursFromTargets
test_that("check that coloursFromTargets outputs the expected result", {
  
  ###TEST1####
  #run function
  singlets <- getData(CIMseqSinglets_test, "counts.cpm")
  output <- coloursFromTargets(col40(), singlets, rownames(singlets)[1:3])
  
  #test
  expect_s3_class(output, "tbl_df")
  expect_type(output, "list")
  
  ###TEST2####
  counts <- getData(CIMseqSinglets_test, "counts")
  output <- coloursFromTargets(letters[1:2], counts, "A")
  expect_identical(tibble::tibble(Sample = colnames(counts)), output)
  
  ###TEST3####
  counts[1, ] <- 0
  expect_error(coloursFromTargets(letters[1:2], counts, c("RNR2", "ACTB")))
})

test_that("check that plotData outputs the expected result", {
  plot <- ggplot(mtcars) + geom_point(aes(mpg, drat))
  expect_identical(tibble::as_tibble(mtcars), plotData(plot))
})

test_that("check that convertToERCC outputs the expected result", {
  expected <- c(
    1, 0, 1, 1, 1, 0, 1, 0, 0, 1, 1, 0, 0, 1, 1, 1, 0, 0, 0, 1, 
    1, 0, 0, 0, 0, 0, 1, 1, 1, 0, 1, 1, 0, 1, 1, 1, 1, 0, 0, 1, 0, 
    0, 0, 1, 1, 0, 0, 1, 1, 1, 1, 1, 1, 0, 1, 1, 0, 1, 1, 1, 0, 2, 
    0, 1, 1, 0, 1, 0, 0, 0, 0, 0, 1, 1, 0, 1, 1, 0, 1, 0, 0, 0
  )
  ercc <- estimateCells(CIMseqSinglets_test, CIMseqMultiplets_test)
  output <- convertToERCC(
    ercc$estimatedCellNumber, CIMseqSinglets_test, CIMseqMultiplets_test
  )
  expect_identical(expected, round(unname(output)))
})

test_that("check that processMarkers outputs the expected result", {
  output <- processMarkers(getData(CIMseqSinglets_test, "counts.log"), "ACTB")
  expect_identical(colnames(output), c("Sample", "ACTB"))
  expect_identical(nrow(output), ncol(getData(CIMseqSinglets_test, "counts")))
  expect_gte(min(dplyr::pull(output, ACTB)), 0)
  expect_lte(max(dplyr::pull(output, ACTB)), 1)
  
  expect_error(processMarkers(getData(CIMseqSinglets_test, "counts.log"), NA))
  expect_error(processMarkers(getData(CIMseqSinglets_test, "counts.log"), "random"))
})

test_that("check that longFormConnections outputs the expected result", {
  output <- longFormConnections(
    CIMseqSwarm_test, CIMseqSinglets_test, CIMseqMultiplets_test
  )
  expect_identical(
    colnames(output),
    c("sample", "connectionID", "class", "connectionName", "from", "to", "frac")
  )
  expect_identical(nrow(output), 12L)
  expect_identical(
    sort(dplyr::pull(output, sample)), 
    rep(sort(colnames(getData(CIMseqMultiplets_test, "counts"))), each = 4)
  )
  expect_equal(
    output |> 
      dplyr::group_by(sample, connectionID) |> 
      dplyr::summarize(n = dplyr::n()) |> 
      dplyr::pull(n),
    rep(2, length(colnames(getData(CIMseqMultiplets_test, "counts"))) * 2)
  )
})

test_that("plotExtras handles S7 plotData methods, g_legend, and edge cases", {
  # 1. col40 returns 40 distinct hex colors
  pal <- col40()
  expect_type(pal, "character")
  expect_equal(length(pal), 40L)
  expect_equal(length(unique(pal)), 40L)

  # 2. plotData S7 dispatch on data.frame and ggraph objects
  expect_identical(tibble::as_tibble(mtcars), plotData(mtcars))
  g_plot <- plotSwarmGraph(CIMseqSwarm_test, CIMseqSinglets_test, CIMseqMultiplets_test)
  expect_s3_class(plotData(g_plot), "tbl_df")

  # 3. processMarkers with markers = NULL and normalize = FALSE
  mat <- getData(CIMseqSinglets_test, "counts.log")
  null_out <- processMarkers(mat, markers = NULL)
  expect_identical(null_out, tibble::tibble(Sample = colnames(mat)))

  raw_out <- processMarkers(mat, "ACTB", normalize = FALSE)
  expect_equal(raw_out$ACTB, unname(mat["ACTB", ]))

  # 4. g_legend extracts guide-box grob and falls back to nullGrob when legend is hidden
  p_with_leg <- ggplot2::ggplot(mtcars, ggplot2::aes(mpg, drat, colour = factor(cyl))) +
    ggplot2::geom_point()
  expect_s3_class(g_legend(p_with_leg), "gtable")

  p_no_leg <- p_with_leg + ggplot2::theme(legend.position = "none")
  expect_s3_class(g_legend(p_no_leg), "null")
})
