#'@include All-classes.R
NULL

#' calculateEdgeStatsPerm
#'
#' Calculates interaction enrichment statistics using a degree-preserving,
#' compartment-aware bipartite edge-rewiring permutation null and
#' bootstrapped confidence intervals for log2(Obs. / Exp.).
#'
#' @name calculateEdgeStatsPerm
#' @rdname calculateEdgeStatsPerm
#' @aliases calculateEdgeStatsPerm
#' @param swarm CIMseqSwarm; A CIMseqSwarm object.
#' @param singlets CIMseqSinglets; A CIMseqSinglets object.
#' @param multiplets CIMseqMultiplets; A CIMseqMultiplets object.
#' @param compartment Optional named character or factor vector mapping each
#'   singlet class to an anatomical compartment (e.g., epithelium vs. stroma).
#'   When provided, rewiring occurs strictly within each compartment.
#' @param n.perm integer; Number of degree-preserving permutations.
#' @param n.boot integer; Number of bootstrap resamples for 95% CIs on log2(Obs/Exp).
#' @param theoretical.max integer; See \code{\link{estimateCells}}.
#' @param pseudocount numeric; Pseudocount added to observed and expected weights.
#' @param seed integer; Random seed for reproducibility.
#' @param ... additional arguments to pass on.
#' @return A tibble with from, to, weight, expected, score, log2FC, ci.low,
#'   ci.high, and fdr-adjusted pval.
#' @export
setGeneric("calculateEdgeStatsPerm", function(
  swarm, singlets, multiplets, ...
){
  standardGeneric("calculateEdgeStatsPerm")
})

#' @rdname calculateEdgeStatsPerm
#' @export
#' @importFrom dplyr bind_rows filter mutate rename select
#' @importFrom matrixStats rowSums2
#' @importFrom rlang .data
#' @importFrom stats p.adjust quantile
#' @importFrom tibble tibble
setMethod(
  "calculateEdgeStatsPerm",
  c("CIMseqSwarm", "CIMseqSinglets", "CIMseqMultiplets"),
  function(
    swarm, singlets, multiplets,
    compartment = NULL,
    n.perm = 1000L,
    n.boot = 500L,
    theoretical.max = NULL,
    pseudocount = 0.5,
    seed = 42L,
    ...
  ) {
    set.seed(seed)

    adj <- adjustFractions(
      singlets, multiplets, swarm,
      binary = TRUE, theoretical.max = theoretical.max
    )
    classes <- colnames(adj)
    n_classes <- length(classes)
    if (n_classes < 2) {
      stop("At least 2 cell types are required to calculate edge statistics.")
    }

    # 1. Validate compartment mapping if provided
    if (!is.null(compartment)) {
      if (is.null(names(compartment)) || !all(classes %in% names(compartment))) {
        stop("'compartment' must be a named vector covering all singlet classes.")
      }
      comp_class <- as.character(compartment[classes])
    } else {
      comp_class <- rep("global", n_classes)
    }

    # Assign each multiplet to a compartment (if mixed, assign to most frequent compartment)
    mul_comp <- apply(adj, 1, function(row) {
      act <- which(row > 0L)
      if (length(act) == 0L) return("empty")
      cs <- comp_class[act]
      names(sort(table(cs), decreasing = TRUE))[1L]
    })

    # 2. Observed cooccurrence weights for unique undirected pairs (from < to)
    obs_mat <- crossprod(adj)
    pairs <- which(upper.tri(obs_mat), arr.ind = TRUE)
    from_vec <- classes[pairs[, 1L]]
    to_vec <- classes[pairs[, 2L]]
    obs_weights <- as.integer(obs_mat[pairs])
    n_pairs <- length(obs_weights)

    # 3. Degree-preserving Curveball rewiring within each compartment
    .rewire_bipartite <- function(adj_mat, mul_groups, n_swaps) {
      adj_list <- lapply(seq_len(nrow(adj_mat)), function(i) which(adj_mat[i, ] > 0L))
      for (grp in unique(mul_groups)) {
        ids_grp <- which(mul_groups == grp & vapply(adj_list, length, integer(1)) > 0L)
        if (length(ids_grp) < 2) next
        n_steps <- max(n_swaps, length(ids_grp) * 2L)
        for (s in seq_len(n_steps)) {
          pair_m <- sample(ids_grp, 2L, replace = FALSE)
          m1 <- pair_m[1L]; m2 <- pair_m[2L]
          c1 <- adj_list[[m1]]; c2 <- adj_list[[m2]]
          only1 <- c1[!c1 %in% c2]
          only2 <- c2[!c2 %in% c1]
          if (length(only1) > 0L && length(only2) > 0L) {
            w1 <- only1[sample.int(length(only1), 1L)]
            w2 <- only2[sample.int(length(only2), 1L)]
            adj_list[[m1]] <- c(c1[c1 != w1], w2)
            adj_list[[m2]] <- c(c2[c2 != w2], w1)
          }
        }
      }
      rew <- matrix(0L, nrow(adj_mat), ncol(adj_mat))
      for (i in seq_len(length(adj_list))) {
        if (length(adj_list[[i]]) > 0L) rew[i, adj_list[[i]]] <- 1L
      }
      rew
    }

    null_weights <- matrix(0L, nrow = n_pairs, ncol = n.perm)
    cur_adj <- adj
    n_swaps_per_iter <- max(nrow(adj) * 2L, 10L)
    for (b in seq_len(n.perm)) {
      cur_adj <- .rewire_bipartite(cur_adj, mul_comp, n_swaps_per_iter)
      nm <- crossprod(cur_adj)
      null_weights[, b] <- as.integer(nm[pairs])
    }

    exp_weights <- rowMeans2(null_weights)
    pval_raw <- (1 + rowSums2(null_weights >= obs_weights)) / (1 + n.perm)
    pval_raw_obs_gt0 -0if (0); pval_raw[obs_weights == 0L] <- 1
    pval_fdr <- p.adjust(pval_raw, method = "fdr")

    score <- (obs_weights + pseudocount) / (exp_weights + pseudocount)
    log2fc <- log2(score)

    # 4. Bootstrap multiplets to estimate 95% CIs on log2(Obs / Exp)
    if (n.boot > 0L) {
      boot_log2fc <- matrix(NA_real_, nrow = n_pairs, ncol = n.boot)
      n_mul <- nrow(adj)
      for (b in seq_len(n.boot)) {
        b_idx <- sample.int(n_mul, n_mul, replace = TRUE)
        bmat <- crossprod(adj[b_idx, , drop = FALSE])
        boot_log2fc[, b] <- log2((bmat[pairs] + pseudocount) / (exp_weights + pseudocount))
      }
      ci_low <- apply(boot_log2fc, 1, quantile, probs = 0.025, na.rm = TRUE)
      ci_high <- apply(boot_log2fc, 1, quantile, probs = 0.975, na.rm = TRUE)
    } else {
      ci_low <- rep(NA_real_, n_pairs)
      ci_high <- rep(NA_real_, n_pairs)
    }

    stats_unique <- tibble(
      from = from_vec,
      to = to_vec,
      weight = obs_weights,
      expected = exp_weights,
      score = score,
      log2FC = log2fc,
      ci.low = ci_low,
      ci.high = ci_high,
      pval = pval_fdr
    )

    # Mirror (from, to) and (to, from) for downstream compatibility
    stats_mirrored <- stats_unique %>%
      rename(from = "to", to = "from") %>%
      select("from", "to", "weight", "expected", "score", "log2FC", "ci.low", "ci.high", "pval")

    bind_rows(stats_unique, stats_mirrored)
  }
)
