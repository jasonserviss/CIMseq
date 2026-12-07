test_that("plotInteractionDE returns valid ggplot objects and validates inputs", {
  de_mock <- tibble::tibble(
    gene = paste0("Gene", 1:20),
    from = "TypeA",
    to = "TypeB",
    n.target = 4L,
    n.control = 4L,
    mean.obs = c(2500, 10, rep(200, 18)),
    mean.exp = c(200, 2000, rep(200, 18)),
    log2FC = c(3.6, -7.6, rep(0, 18)),
    stat = c(10, -10, rep(0, 18)),
    pval = c(1e-5, 1e-5, rep(0.8, 18)),
    padj = c(1e-4, 1e-4, rep(0.9, 18)),
    direction = c("up", "down", rep("ns", 18))
  )

  p_vol <- plotInteractionDE(de_mock, type = "volcano")
  expect_s3_class(p_vol, "ggplot")

  p_scat <- plotInteractionDE(de_mock, type = "scatter")
  expect_s3_class(p_scat, "ggplot")

  expect_error(
    plotInteractionDE(de_mock[, -(1:2)]),
    "Missing required columns"
  )
})
