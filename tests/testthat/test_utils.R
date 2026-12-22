context("utlis")

test_that("selectTopVar and selectTopMax return expected gene indices", {
  cpm <- matrix(
    c(
      10, 10, 10,   # row 1: var = 0, max = 10
      0,  50, 100,  # row 2: var = 2500, max = 100
      80, 85, 90,   # row 3: var = 25, max = 90
      1,  20, 40    # row 4: var = 380.33, max = 40
    ),
    nrow = 4, byrow = TRUE,
    dimnames = list(paste0("G", 1:4), paste0("S", 1:3))
  )

  # selectTopVar orders strictly by decreasing row variance
  expect_identical(selectTopVar(cpm, 2), c(2L, 4L))
  expect_identical(selectTopVar(cpm, 4), c(2L, 4L, 3L, 1L))

  # selectTopMax orders strictly by decreasing row maximum and clamps n > nrow(cpm)
  expect_identical(selectTopMax(cpm, 2), c(2L, 3L))
  expect_identical(selectTopMax(cpm, 10), c(2L, 3L, 4L, 1L))
})

test_that("pearsonsDist and runTsne compute valid distance and 2D embeddings", {
  cpm <- getData(CIMseqSinglets_test, "counts.cpm")
  sel <- selectTopMax(cpm, 50)

  d <- pearsonsDist(cpm, sel)
  expect_s3_class(d, "dist")
  expect_equal(attr(d, "Size"), ncol(cpm))
  expect_identical(attr(d, "Labels"), colnames(cpm))
  expect_true(all(d >= 0 & d <= 2))

  # Manual verification for first pair
  expected_d12 <- 1 - stats::cor(cpm[sel, 1], cpm[sel, 2], method = "pearson")
  expect_equal(as.matrix(d)[1, 2], expected_d12, tolerance = 1e-10)

  # runTsne produces reproducible matrix with preserved sample rownames
  tsne1 <- runTsne(d, dims = 2, max_iter = 20, perplexity = 5, seed = 42)
  tsne2 <- runTsne(d, dims = 2, max_iter = 20, perplexity = 5, seed = 42)
  expect_true(is.matrix(tsne1))
  expect_equal(dim(tsne1), c(ncol(cpm), 2L))
  expect_identical(rownames(tsne1), colnames(cpm))
  expect_identical(tsne1, tsne2)
})

test_that("means.dim.red computes per-class centroid coordinates", {
  dr <- matrix(
    c(
      0, 0,
      2, 4,
      10, 20,
      20, 40
    ),
    ncol = 2, byrow = TRUE
  )
  classes <- c("A", "A", "B", "B")

  res <- means.dim.red(dr, classes)
  expect_s3_class(res, "data.frame")
  expect_identical(colnames(res), c("classification", "x", "y"))
  expect_equal(res$classification, c("A", "B"))
  expect_equal(res$x, c(1, 15))
  expect_equal(res$y, c(2, 30))
})

test_that("erccPerClass, cellNumberPerClass, and countsPerClass summarize classes accurately", {
  sng <- CIMseqSinglets_test
  mul <- CIMseqMultiplets_test
  classes <- sort(unique(getData(sng, "classification")))

  # 1. erccPerClass
  ercc_res <- erccPerClass(sng, mul)
  expect_s3_class(ercc_res, "tbl_df")
  expect_identical(colnames(ercc_res), c("class", "medianFracErcc", "meanFracErcc"))
  expect_identical(ercc_res$class, classes)
  expect_true(all(ercc_res$medianFracErcc > 0 & ercc_res$medianFracErcc < 1))

  # 2. cellNumberPerClass
  cn_res <- cellNumberPerClass(sng, mul)
  expect_s3_class(cn_res, "tbl_df")
  expect_identical(colnames(cn_res), c("class", "medianCellNumber", "meanCellNumber"))
  expect_identical(cn_res$class, classes)
  # Overall median singlet cell number is ~1
  expect_equal(median(cn_res$medianCellNumber), 1, tolerance = 0.25)

  # 3. countsPerClass
  cnt_res <- countsPerClass(sng)
  expect_s3_class(cnt_res, "tbl_df")
  expect_identical(colnames(cnt_res), c("class", "medianCounts"))
  expect_identical(cnt_res$class, classes)
  expect_true(all(cnt_res$medianCounts > 0))
})

test_that("expectedInteractionFreq and estimateTotalConnections compute expected values", {
  # 1. expectedInteractionFreq
  freq <- expectedInteractionFreq(CIMseqSinglets_test)
  expect_equal(sum(freq), 1, tolerance = 1e-10)
  expect_identical(
    names(freq),
    sort(unique(getData(CIMseqSinglets_test, "classification")))
  )

  # 2. estimateTotalConnections on test dataset
  # Test multiplets have estimated cell numbers ~2, 2, 3 -> choose(2,2)+choose(2,2)+choose(3,2) = 1+1+3 = 5
  tot_conn <- estimateTotalConnections(CIMseqSinglets_test, CIMseqMultiplets_test)
  expect_type(tot_conn, "double")
  expect_gte(tot_conn, 1)

  # Verify exact combinatorial math on synthetic counts where cell numbers = c(1, 2, 3, 4)
  # Expected connections = 0 + 1 + 3 + 6 = 10
  sng_c <- matrix(100, nrow = 5, ncol = 4, dimnames = list(paste0("G", 1:5), paste0("s", 1:4)))
  sng_e <- matrix(100, nrow = 2, ncol = 4, dimnames = list(paste0("ERCC-", 1:2), paste0("s", 1:4)))
  mul_c <- matrix(c(100, 240, 380, 520), nrow = 5, ncol = 4, byrow = TRUE,
                  dimnames = list(paste0("G", 1:5), paste0("m", 1:4)))
  mul_e <- matrix(100, nrow = 2, ncol = 4, dimnames = list(paste0("ERCC-", 1:2), paste0("m", 1:4)))
  # Singlet total = 500 + 200 = 700 (frac.ercc = 200/700)
  # Multiplet totals = c(700, 1400, 2100, 2800) -> est cells = c(1, 2, 3, 4)
  s_obj <- CIMseqSinglets(sng_c, sng_e, matrix(0, 4, 2), c("A", "A", "B", "B"))
  m_obj <- CIMseqMultiplets(mul_c, mul_e, 1:5)
  expect_equal(estimateTotalConnections(s_obj, m_obj), 10)
})

test_that("seuratToCIMseq converts a Seurat object into CIMseqSinglets and CIMseqMultiplets", {
  skip_if_not_installed("Seurat")

  sng_counts <- getData(CIMseqSinglets_test, "counts")[1:50, 1:12]
  sng_ercc   <- getData(CIMseqSinglets_test, "counts.ercc")[, 1:12]
  mul_counts <- getData(CIMseqMultiplets_test, "counts")[1:50, ]
  mul_ercc   <- getData(CIMseqMultiplets_test, "counts.ercc")
  classes    <- getData(CIMseqSinglets_test, "classification")[1:12]

  # Build minimal Seurat object with classifications and UMAP reduction
  seu <- Seurat::CreateSeuratObject(counts = methods::as(sng_counts, "dgCMatrix"))
  Seurat::Idents(seu) <- factor(classes)
  umap_coords <- getData(CIMseqSinglets_test, "dim.red")[1:12, ]
  colnames(umap_coords) <- c("UMAP_1", "UMAP_2")
  seu[["umap"]] <- Seurat::CreateDimReducObject(
    embeddings = umap_coords,
    key = "UMAP_",
    assay = Seurat::DefaultAssay(seu)
  )

  markers_df <- data.frame(
    gene = rownames(sng_counts)[c(1:5, 3:8)],
    cluster = rep(unique(classes)[1:2], length.out = 11),
    stringsAsFactors = FALSE
  )

  res <- seuratToCIMseq(
    seurat.obj = seu,
    singlets = sng_counts,
    singlet.ercc = sng_ercc,
    multiplets = mul_counts,
    multiplet.ercc = mul_ercc,
    markers = markers_df
  )

  expect_type(res, "list")
  expect_length(res, 2L)
  expect_s4_class(res[[1]], "CIMseqSinglets")
  expect_s4_class(res[[2]], "CIMseqMultiplets")
  expect_identical(
    getData(res[[1]], "classification"),
    setNames(classes, colnames(sng_counts))
  )
  expect_identical(getData(res[[2]], "features"), 1:8)
  expect_null(colnames(getData(res[[1]], "dim.red")))
})

