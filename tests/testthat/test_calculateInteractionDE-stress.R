library(testthat)
library(CIMseq)

# Helper to build a genuine, self-contained CIMseq test fixture via CIMseqSwarm
make_stress_fixture <- function(
  n_genes = 20,
  n_sng_per_class = 15,
  mul_pairs = list(c("A", "B"), c("A", "C"), c("B", "C")),
  mul_counts_per_pair = c(10, 10, 10),
  seed = 42
) {
  set.seed(seed)
  classes <- c("A", "B", "C")
  sng_labels <- rep(classes, each = n_sng_per_class)
  n_sng <- length(sng_labels)

  # Baseline Poisson counts per class
  sng_counts <- matrix(
    rpois(n_genes * n_sng, lambda = 10),
    nrow = n_genes,
    ncol = n_sng,
    dimnames = list(paste0("Gene", seq_len(n_genes)), paste0("SNG_", seq_len(n_sng)))
  )

  # Put class-specific markers on rows 5..13 so rows 1..4 can be zeroed out in Test 1
  for (k in seq_along(classes)) {
    marker_rows <- (4 + (k - 1) * 3 + 1):min(4 + k * 3, n_genes)
    sng_counts[marker_rows, sng_labels == classes[k]] <- rpois(
      length(marker_rows) * n_sng_per_class,
      lambda = 300
    )
  }

  # Build multiplets from known pairs AND record exact ground-truth fractions
    mul_list <- list()
    frac_list <- list()
    idx <- 1L
    for (p in seq_along(mul_pairs)) {
      pair <- mul_pairs[[p]]
      n_rep <- mul_counts_per_pair[[p]]
      for (r in seq_len(n_rep)) {
        c1 <- sample(which(sng_labels == pair[1]), 1)
        c2 <- sample(which(sng_labels == pair[2]), 1)
        mul_list[[idx]] <- sng_counts[, c1] + sng_counts[, c2]

        w <- setNames(rep(0, length(classes)), classes)
        w[pair[1]] <- 0.5
        w[pair[2]] <- 0.5
        frac_list[[idx]] <- w
        idx <- idx + 1L
      }
    }

    mul_counts <- do.call(cbind, mul_list)
    colnames(mul_counts) <- paste0("MUL_", seq_len(ncol(mul_counts)))
    rownames(mul_counts) <- rownames(sng_counts)

    true_fractions <- do.call(rbind, frac_list)
    rownames(true_fractions) <- colnames(mul_counts)

  # Non-zero ERCC counts so estimateCells() / multiplet.factor does not divide by 0
  sng_ercc <- matrix(
    rpois(5 * n_sng, lambda = 50),
    nrow = 5,
    ncol = n_sng,
    dimnames = list(paste0("ERCC_", 1:5), colnames(sng_counts))
  )
  mul_ercc <- matrix(
    rpois(5 * ncol(mul_counts), lambda = 100),
    nrow = 5,
    ncol = ncol(mul_counts),
    dimnames = list(paste0("ERCC_", 1:5), colnames(mul_counts))
  )

  sng_obj <- CIMseqSinglets(
    counts = sng_counts,
    counts.ercc = sng_ercc,
    dim.red = matrix(0, nrow = n_sng, ncol = 2),
    classification = sng_labels
  )

  mul_obj <- CIMseqMultiplets(
    counts = mul_counts,
    counts.ercc = mul_ercc,
    features = seq_len(n_genes)
  )

  # Run CIMseqSwarm with enough iterations to resolve the strong markers cleanly
  swarm_obj <- CIMseqSwarm(
      sng_obj, mul_obj,
      maxit = 5,
      nSyntheticMultiplets = 20,
      seed = seed
    )
    swarm_obj@fractions <- true_fractions[, colnames(swarm_obj@fractions), drop = FALSE]

  list(singlets = sng_obj, multiplets = mul_obj, swarm = swarm_obj)
}


# -------------------------------------------------------------------------
# 1. Zero-Inflation & Sparsity Stress Tests
# -------------------------------------------------------------------------
# Boundary Collapse (Test 1): Catches glm.nb theta-divergence or 0 / 0 NaNs when
# a gene has zero variance or is completely absent from singlets or multiplets.
test_that("calculateInteractionDE handles all-zero and sparse genes gracefully", {
  fix <- make_stress_fixture(n_genes = 15, mul_counts_per_pair = c(12, 12, 12))

  sng_mat <- getData(fix$singlets, "counts")
  mul_mat <- getData(fix$multiplets, "counts")

  # Gene 1: Completely zero across all singlets AND all multiplets
  sng_mat[1, ] <- 0
  mul_mat[1, ] <- 0

  # Gene 2: Zero in all singlets, non-zero in 2 target multiplets (division-by-zero test)
  sng_mat[2, ] <- 0
  mul_mat[2, ] <- 0
  mul_mat[2, 1:2] <- 5

  # Gene 3: Non-zero in singlets, completely zero in all multiplets
  mul_mat[3, ] <- 0

  # Gene 4: Constant identical count across every cell (zero variance test)
  sng_mat[4, ] <- 10
  mul_mat[4, ] <- 20

  fix$singlets <- CIMseqSinglets(
      counts = sng_mat,
      counts.ercc = getData(fix$singlets, "counts.ercc"),
      dim.red = getData(fix$singlets, "dim.red"),
      classification = getData(fix$singlets, "classification")
  )
  fix$multiplets <- CIMseqMultiplets(
    counts = mul_mat,
    counts.ercc = getData(fix$multiplets, "counts.ercc"),
    features = seq_len(nrow(mul_mat))
  )

  res <- expect_no_error(
    calculateInteractionDE(
      fix$swarm, fix$singlets, fix$multiplets,
      from = "A", to = "B", min.multiplets = 3
    )
  )

  # Ensure no NaN, Inf, or -Inf leaked into statistics or p-values
  expect_false(any(is.nan(res$log2FC)))
  expect_false(any(is.infinite(res$log2FC)))
  expect_false(any(is.nan(res$pval)))
  expect_false(any(is.nan(res$padj)))
  expect_true(all(res$pval >= 0 & res$pval <= 1, na.rm = TRUE))
  expect_true(all(res$padj >= 0 & res$padj <= 1, na.rm = TRUE))
})

# -------------------------------------------------------------------------
# 2. Low Multiplet Sample Size & Extreme Overdispersion
# -------------------------------------------------------------------------
# Small-n & Outlier Instability (Test 2): Confirms that pairs with n = 2 or
# n = 3 multiplets and extreme UMI spikes don't crash IRLS or invert
# padj >= pval.

test_that("calculateInteractionDE handles very small sample sizes (n = 3) without crashing", {
  fix <- make_stress_fixture(
    n_genes = 12,
    mul_pairs = list(c("A", "B"), c("A", "C"), c("B", "C")),
    mul_counts_per_pair = c(3, 10, 3),
    seed = 101
  )

  # Inject strong overdispersion on a non-marker gene (Gene 1) without blowing out global cost
  mul_mat <- getData(fix$multiplets, "counts")
  mul_mat[1, 1] <- 400
  fix$multiplets <- CIMseqMultiplets(
    counts = mul_mat,
    counts.ercc = getData(fix$multiplets, "counts.ercc"),
    features = seq_len(nrow(mul_mat))
  )
  
  res <- expect_warning(
      calculateInteractionDE(
        fix$swarm, fix$singlets, fix$multiplets,
        from = "A", to = "B", min.multiplets = 2
      ),
      regexp = "falling back to control\\.edges = 'none'"
    )

  expect_s3_class(res, "tbl_df")
  expect_false(any(is.nan(res$stat)))
  expect_true(all(res$padj >= res$pval, na.rm = TRUE))
})

# -------------------------------------------------------------------------
# 3. Fractional vs. Discrete Swarm Weight Sensitivity
# -------------------------------------------------------------------------
# Swarm Weight Jitter (Test 3): Confirms that minor background weights
# (e.g., 0.02 assigned to a third non-participating cell type by PSO) do not
# distort the A–B interaction ranking.

test_that("calculateInteractionDE is stable under noisy continuous swarm fractions", {
  fix <- make_stress_fixture(
    n_genes = 25,
    mul_counts_per_pair = c(25, 25, 25),
    seed = 77
  )

  # Inject strong interaction signals across Gene1 (6x), Gene2 (4x), and Gene3 (8x) in pair A-B
  mul_mat <- getData(fix$multiplets, "counts")
  mul_mat[1, 1:25] <- mul_mat[1, 1:25] * 6L
  mul_mat[2, 1:25] <- mul_mat[2, 1:25] * 4L
  mul_mat[3, 1:25] <- mul_mat[3, 1:25] * 8L
  fix$multiplets <- CIMseqMultiplets(
    counts = mul_mat,
    counts.ercc = getData(fix$multiplets, "counts.ercc"),
    features = seq_len(nrow(mul_mat))
  )

  # Run 1: Clean discrete weights (0.5 / 0.5)
  res_discrete <- calculateInteractionDE(
    fix$swarm, fix$singlets, fix$multiplets,
    from = "A", to = "B", min.multiplets = 3
  )

  # Run 2: Perturb active pair fractions (e.g., 0.47 / 0.53) + tiny background noise (< 0.005)
  set.seed(88)
  frac_noisy <- fix$swarm@fractions
  active <- frac_noisy > 0
  frac_noisy[active] <- frac_noisy[active] + runif(sum(active), -0.04, 0.04)
  frac_noisy[!active] <- runif(sum(!active), 0, 0.003)
  frac_noisy <- pmax(frac_noisy, 0)
  frac_noisy <- frac_noisy / rowSums(frac_noisy)

  swarm_noisy <- fix$swarm
  swarm_noisy@fractions <- frac_noisy

  res_noisy <- calculateInteractionDE(
    swarm_noisy, fix$singlets, fix$multiplets,
    from = "A", to = "B", min.multiplets = 3
  )

  # Top 3 spiked genes (Gene1, Gene2, Gene3) must remain the top 3 hits in both runs
  top3_discrete <- res_discrete$gene[order(res_discrete$pval)][1:3]
  top3_noisy <- res_noisy$gene[order(res_noisy$pval)][1:3]
  expect_setequal(top3_discrete, c("Gene1", "Gene2", "Gene3"))
  expect_setequal(top3_noisy, c("Gene1", "Gene2", "Gene3"))

  # Fold changes on spiked genes and overall correlation remain stable
  merged <- merge(res_discrete, res_noisy, by = "gene")
  spiked <- merged[merged$gene %in% c("Gene1", "Gene2", "Gene3"), ]
  expect_lt(max(abs(spiked$log2FC.x - spiked$log2FC.y)), 0.75)
  expect_gt(cor(merged$log2FC.x, merged$log2FC.y), 0.95)
})


# -------------------------------------------------------------------------
# 4. Pair Symmetry & Multiple Testing (BH FDR) Integrity
# -------------------------------------------------------------------------
# FDR Inflation & Symmetry (Test 4): Ensures A -> B and B -> A are tested once
# rather than double-counted in p.adjust(..., method = "BH") and that results
# are invariant to factor ordering.

test_that("calculateInteractionDE is symmetric for (from, to) and invariant to column order", {
  fix <- make_stress_fixture(
    n_genes = 15,
    mul_counts_per_pair = c(15, 15, 15),
    seed = 202
  )

  res_ab <- calculateInteractionDE(
    fix$swarm, fix$singlets, fix$multiplets,
    from = "A", to = "B", min.multiplets = 3
  )
  res_ba <- calculateInteractionDE(
    fix$swarm, fix$singlets, fix$multiplets,
    from = "B", to = "A", min.multiplets = 3
  )

  # Verify padj equals exact Benjamini-Hochberg adjustment over valid p-values
  valid <- !is.na(res_ab$pval)
  expect_equal(
    res_ab$padj[valid],
    p.adjust(res_ab$pval[valid], method = "BH"),
    tolerance = 1e-10
  )

  # Swapping from="A", to="B" vs from="B", to="A" must yield identical results
  res_ab_ord <- res_ab[order(res_ab$gene), ]
  res_ba_ord <- res_ba[order(res_ba$gene), ]
  expect_equal(res_ab_ord$log2FC, res_ba_ord$log2FC, tolerance = 1e-10)
  expect_equal(res_ab_ord$stat, res_ba_ord$stat, tolerance = 1e-10)
  expect_equal(res_ab_ord$pval, res_ba_ord$pval, tolerance = 1e-10)
  expect_equal(res_ab_ord$padj, res_ba_ord$padj, tolerance = 1e-10)

  # Reverse cell-type column order in fractions -> results must match
  rev_cols <- rev(colnames(fix$swarm@fractions))
  swarm_rev <- fix$swarm
  swarm_rev@fractions <- swarm_rev@fractions[, rev_cols, drop = FALSE]

  res_rev <- calculateInteractionDE(
    swarm_rev, fix$singlets, fix$multiplets,
    from = "A", to = "B", min.multiplets = 3
  )
  res_rev_ord <- res_rev[order(res_rev$gene), ]

  expect_equal(res_ab_ord$stat, res_rev_ord$stat, tolerance = 1e-8)
  expect_equal(res_ab_ord$pval, res_rev_ord$pval, tolerance = 1e-8)
})

# -------------------------------------------------------------------------
# 5. Synthetic Additive Null Calibration (Type I Error & P-Value Uniformity)
# -------------------------------------------------------------------------
#It generates a larger synthetic dataset (200 genes across 30 target A–B multiplets and 60 control multiplets) from pure additive Negative Binomial / Poisson counts with zero interaction effect, verifying three statistical calibration properties:
#1. Nominal Type I Error Control: Fewer than 5% of genes achieve raw pval < 0.05 (with a reasonable buffer for finite-sample variance, e.g., < 0.10), and 0 (or < 2%) pass padj < 0.05.
#2. Unbiased Fold-Change Centering: The median log2FC across all null genes is centered near 0 (|median(log2FC)| < 0.15).
#3. Uniform P-Value Calibration: Mean raw p-value lies near the theoretical uniform expectation of 0.5 (0.35 < mean(pval) < 0.65), confirming the Negative Binomial dispersion model is neither anti-conservative nor overly conservative.

test_that("calculateInteractionDE controls Type I error under pure additive null", {
  # Simulate 200 genes with pure additive counts (zero contact-induced changes)
  fix <- make_stress_fixture(
    n_genes = 200,
    n_sng_per_class = 30,
    mul_pairs = list(c("A", "B"), c("A", "C"), c("B", "C")),
    mul_counts_per_pair = c(30, 30, 30),
    seed = 314
  )

  res_null <- calculateInteractionDE(
    fix$swarm, fix$singlets, fix$multiplets,
    from = "A", to = "B", min.multiplets = 5
  )

  valid_p <- res_null$pval[!is.na(res_null$pval)]
  expect_gt(length(valid_p), 150)

  # 1. Empirical false positive rate at alpha = 0.05 should stay near nominal ~5%
  fpr_05 <- mean(valid_p < 0.05)
  expect_lt(fpr_05, 0.10)

  # 2. BH-adjusted FDR < 0.05 should yield virtually zero false discoveries
  fdr_hits <- sum(res_null$padj < 0.05, na.rm = TRUE)
  expect_lte(fdr_hits, 2L)

  # 3. Median log2FC across null genes must be centered around 0 (no systematic bias)
  expect_lt(abs(median(res_null$log2FC, na.rm = TRUE)), 0.15)

  # 4. Raw p-values should follow Uniform(0, 1) with mean near 0.50
  expect_gt(mean(valid_p), 0.35)
  expect_lt(mean(valid_p), 0.65)
})

# -------------------------------------------------------------------------
# 6. Power & Controlled Spike-In Sensitivity Test
# -------------------------------------------------------------------------
#It injects known up- and down-regulated interaction signals (e.g., 4×, 3×, 2×, and 0.25× fold changes) into specific non-marker genes (Gene1–Gene4) exclusively within A–B target multiplets (n = 30), while leaving the remaining ~196 genes untouched as a background null. It verifies four statistical properties:
#1. High Recall / Statistical Power: Strong spiked genes (4×, 3×, 0.25×) are detected at padj < 0.05.
#2. Directional & Quantitative Fold-Change Recovery: Estimated log2FC matches the expected log2(multiplier) direction and correlates strongly (r > 0.90) with true injected log2 fold changes.
#3. Monotonic Effect-Size Ordering: Stronger spikes (4×) yield larger absolute test statistics (|stat|) than weaker spikes (2×).
#4. Specificity Against Background: Non-spiked background genes remain unperturbed (FDR <= 10% among detected hits).

test_that("calculateInteractionDE accurately recovers spiked interaction signals", {
  fix <- make_stress_fixture(
    n_genes = 200,
    n_sng_per_class = 30,
    mul_pairs = list(c("A", "B"), c("A", "C"), c("B", "C")),
    mul_counts_per_pair = c(30, 30, 30),
    seed = 512
  )

  # Inject known fold changes on non-marker rows 1..4 in target pair A-B (cols 1..30)
  # Note: rows 5..13 are class markers in make_stress_fixture(), so we use rows 1..4
  mul_mat <- getData(fix$multiplets, "counts")
  target_cols <- 1:30

  spiked_genes <- c("Gene1", "Gene2", "Gene3", "Gene4")
  multipliers  <- c(4.0, 2.5, 1.8, 0.25)

  for (i in seq_along(spiked_genes)) {
    g_idx <- match(spiked_genes[i], rownames(mul_mat))
    mul_mat[g_idx, target_cols] <- pmax(
      1L,
      as.integer(round(mul_mat[g_idx, target_cols] * multipliers[i]))
    )
  }

  fix$multiplets <- CIMseqMultiplets(
    counts = mul_mat,
    counts.ercc = getData(fix$multiplets, "counts.ercc"),
    features = seq_len(nrow(mul_mat))
  )

  res_spike <- calculateInteractionDE(
    fix$swarm, fix$singlets, fix$multiplets,
    from = "A", to = "B", min.multiplets = 5
  )

  spike_df <- res_spike[match(spiked_genes, res_spike$gene), ]
  true_log2fc <- log2(multipliers)

  # 1. Strongest spiked signals (4x, 2.5x, 0.25x) must be detected at padj < 0.05
  expect_true(all(spike_df$padj[c(1, 2, 4)] < 0.05))

  # 2. Direction of estimated log2FC must match injected direction (+, +, +, -)
  expect_equal(unname(sign(spike_df$log2FC)), sign(true_log2fc))

  # 3. Estimated log2FC correlates strongly with true injected log2 fold changes
  expect_gt(cor(spike_df$log2FC, true_log2fc), 0.90)

  # 4. Monotonic power: stronger upregulation (4x) has larger test stat than moderate (1.8x)
  expect_gt(spike_df$stat[1], spike_df$stat[3])

  # 5. Specificity: background genes remain largely non-significant at padj < 0.05
  bg_df <- res_spike[!res_spike$gene %in% spiked_genes, ]
  expect_lte(sum(bg_df$padj < 0.05, na.rm = TRUE), 3L)
})
