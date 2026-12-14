context("plotSwarm")

##run test plotSwarmGraph
test_that("check that plotSwarmGraph outputs the expected result", {
  
  #run function
  output <- plotSwarmGraph(
    CIMseqSwarm_test, CIMseqSinglets_test, CIMseqMultiplets_test
  )
  
  #test
  expect_type(output, "object")
  expect_is(output, c("gg", "ggplot"))
})

test_that("plotSwarmGraph, plotSwarmCircos, and plotSwarmGenes work across edge cases", {
  sng <- CIMseqSinglets_test
  mul <- CIMseqMultiplets_test
  swm <- CIMseqSwarm_test
  mul_ids <- colnames(getData(mul, "counts"))
  genes <- rownames(getData(sng, "counts"))

  # 1. plotSwarmGraph builds without error
  p_graph <- plotSwarmGraph(swm, sng, mul)
  expect_no_error(suppressWarnings(ggplot2::ggplot_build(p_graph)))

  # 2. plotSwarmCircos renders on null device, filters connectionClass, and checks classOrder
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  circ_df <- plotSwarmCircos(swm, sng, mul, legend = FALSE)
  expect_s3_class(circ_df, "data.frame")
  expect_null(plotSwarmCircos(swm, sng, mul, connectionClass = "None", legend = FALSE))
  expect_error(plotSwarmCircos(swm, sng, mul, classOrder = c("Wrong1", "Wrong2"), legend = FALSE))

  # 3. plotSwarmGenes handles 1 vs >1 multiplets and enforces gene limits
  p_g1 <- plotSwarmGenes(swm, sng, mul, genes = genes[1:2], multipletsToPlot = mul_ids[1])
  p_g2 <- plotSwarmGenes(swm, sng, mul, genes = genes[1:2], multipletsToPlot = mul_ids[1:2])
  expect_no_error(ggplot2::ggplot_build(p_g1))
  expect_no_error(ggplot2::ggplot_build(p_g2))
  expect_error(plotSwarmGenes(swm, sng, mul, genes = "FAKE_GENE", multipletsToPlot = mul_ids[1]))
  expect_error(plotSwarmGenes(swm, sng, mul, genes = genes[1:11], multipletsToPlot = mul_ids[1]))
})
