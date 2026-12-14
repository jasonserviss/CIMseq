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

test_that("plotInteractionDE handles zero-hit tables, padj = 0/NA, and n.label bounds", {
  de_mock <- tibble::tibble(
    gene = paste0("Gene", 1:15),
    from = "TypeA",
    to = "TypeB",
    mean.obs = c(3000, 2500, 10, 5, rep(200, 11)),
    mean.exp = c(200, 200, 2000, 2000, rep(200, 11)),
    log2FC = c(3.9, 3.6, -7.6, -8.6, rep(0.1, 11)),
    padj = c(0, 1e-6, 1e-5, NA_real_, rep(0.8, 11))
  )

  # 1. Zero-hit case (strict alpha/log2fc.cut -> nrow(label_df) == 0, skips repel layer)
  p_zero_vol <- plotInteractionDE(de_mock, type = "volcano", alpha = 1e-20, log2fc.cut = 20)
  p_zero_scat <- plotInteractionDE(de_mock, type = "scatter", alpha = 1e-20, log2fc.cut = 20)
  expect_s3_class(p_zero_vol, "ggplot")
  expect_s3_class(p_zero_scat, "ggplot")
  # Base plot has 3 layers (point, vline, hline) when no text layer is added
  expect_equal(length(p_zero_vol$layers), 3L)

  # 2. padj = 0 clamps to finite -log10(.Machine$double.xmin) without Inf
  p_clamp <- plotInteractionDE(de_mock, type = "volcano", n.label = 2L)
  built <- ggplot2::ggplot_build(p_clamp)
  expect_false(any(is.infinite(built$data[[1]]$y)))
  expect_equal(p_clamp$labels$title, "TypeA -- TypeB")
  # 4th layer (text/repel) is capped at n.label = 2 rows
  expect_equal(nrow(p_clamp$layers[[4]]$data), 2L)

  # 3. n.label = 0 suppresses text labels even when significant genes exist
  p_nolab <- plotInteractionDE(de_mock, type = "volcano", n.label = 0L)
  expect_equal(length(p_nolab$layers), 3L)

  # 4. Invalid plot type errors cleanly
  expect_error(plotInteractionDE(de_mock, type = "heatmap"))
})
