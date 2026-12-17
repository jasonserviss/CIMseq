#' Fast Analytical Deconvolution Using Singlet Class Means
#'
#' Estimates cell-type fractions for each multiplet using class-wise mean
#' expression profiles via Poisson Maximum Likelihood (EM / multiplicative
#' updates) or Non-Negative Least Squares (NNLS), normalized to the simplex.
#'
#' The function models each gene count \eqn{y_g}{y_g} in
#' a multiplet as a Poisson random variable whose expected rate is a weighted
#' average of the singlet class means:
#' \eqn{y_g \sim \mathrm{Poisson}(\mu_g)}{y_g ~ Poisson(mu_g)}, where
#' \eqn{\mu_g = \sum_k M_{gk} w_k}{mu_g = sum_k M_{gk} w_k}. Maximizing this
#' Poisson log-likelihood is equivalent to minimizing the Kullback-Leibler (KL)
#' divergence between the observed multiplet profile \eqn{\mathbf{y}}{y} and
#' the predicted mixture \eqn{\mathbf{M}\mathbf{w}}{M w}. Because a sum of
#' independent Poisson variables is itself Poisson, we can treat each observed
#' transcript \eqn{y_g}{y_g} as the sum of unobserved, cell-type-specific
#' contributions
#' \eqn{Z_{gk} \sim \mathrm{Poisson}(M_{gk} w_k)}{Z_{gk} ~ Poisson(M_{gk} w_k)}
#' and solve for \eqn{\mathbf{w}}{w} via Expectation-Maximization (EM).
#'
#' In each iteration, the E-step (\code{ratio <- y / mu}) computes how much the
#' model under- or over-predicts each gene, attributing a fraction
#' \eqn{\frac{M_{gk} w_k}{\mu_g}}{(M_{gk} w_k) / mu_g} of gene \eqn{g}{g}'s
#' observed reads to cell type \eqn{k}{k}. The M-step
#' (\code{w <- w * crossprod(M_safe, ratio) / col_sums_M}) then updates each
#' cell-type weight in proportion to its total attributed reads across all genes,
#' followed by normalizing \eqn{\mathbf{w}}{w} to sum to 1. Because all terms
#' are non-negative and the EM update monotonically increases the log-likelihood
#' at every step, it converges reliably without needing a step-size parameter
#' while naturally weighting genes by their inverse Poisson variance
#' (\eqn{1/\mu_g}{1 / mu_g}).
#'
#'
#' @param singlets A \code{CIMseqSinglets} object.
#' @param multiplets A \code{CIMseqMultiplets} object.
#' @param features Optional character or integer vector of gene indices/names
#'   to use (defaults to \code{getData(singlets, "features")}).
#' @param maxit Integer; maximum EM iterations for \code{"poisson"} (default 200).
#' @param tol Numeric; convergence tolerance on fraction changes (default 1e-6).
#'
#' @return A numeric matrix of estimated fractions (multiplets x cell classes),
#'   matching the structure of \code{getData(swarm, "fractions")}.
#' @export

.analyticalDeconv <- function(
  singlets,
  multiplets,
  features = NULL,
  maxit = 200L,
  tol = 1e-6
) {

  # 1. Extract expression matrices and class labels
  
  sng_cpm <- getData(singlets, "counts.cpm")
  mul_cpm <- getData(multiplets, "counts.cpm")
  classes <- getData(singlets, "classification")

  if (is.null(features)) {
    features <- getData(singlets, "features")
  }
  if (length(features) > 0) {
    sng_cpm <- sng_cpm[features, , drop = FALSE]
    mul_cpm <- mul_cpm[features, , drop = FALSE]
  }

  class_levels <- sort(unique(classes))
  n_classes <- length(class_levels)
  n_genes <- nrow(sng_cpm)
  n_mul <- ncol(mul_cpm)

  # 2. Compute class-wise mean expression matrix: M (genes x classes)
  # Builds a genes × classes reference matrix where column k is the mean CPM
  # profile of cell type k. If a class has only 1 singlet (length(idx) == 1L),
  # it extracts that vector directly instead of calling rowMeans.
  
  M <- vapply(class_levels, function(cl) {
    idx <- which(classes == cl)
    if (length(idx) == 1L) {
      as.numeric(sng_cpm[, idx])
    } else {
      Matrix::rowMeans(sng_cpm[, idx, drop = FALSE])
    }
  }, numeric(n_genes))
  colnames(M) <- class_levels
  rownames(M) <- rownames(sng_cpm)

  # Add tiny floor to avoid 0 * Inf issues in Poisson log-likelihood
  M_safe <- pmax(M, 1e-8)

  # 3. Solve for fractions W (multiplets x classes)
  # Pre-allocates the output multiplets × classes fraction matrix, initialized
  # to uniform weights (1 / n_classes). Any empty/zero-count multiplet skipped
  # later automatically retains this uniform fallback.
  
  W <- matrix(1 / n_classes, nrow = n_mul, ncol = n_classes)
  rownames(W) <- colnames(mul_cpm)
  colnames(W) <- class_levels
  
  # Pre-allocate costs
  costs <- rep(NA_real_, n_mul)
  names(costs) <- colnames(mul_cpm)

  # Multiplicative EM updates for Poisson likelihood: Y_j ~ Poisson(M %*% w_j)
  # Equivalent to KL-divergence NMF with fixed basis M and sum(w_j) = 1
  
  # Precomputes total expression per class once outside the loop (used as the
  # normalizing denominator in multiplicative Poisson updates).
  col_sums_M <- colSums(M_safe)

  for (j in seq_len(n_mul)) {
    y <- as.numeric(mul_cpm[, j])
    
    # Extracts multiplet j's CPM vector and skips optimization (leaving
    # uniform 1 / n_classes weights) if all counts are zero (0/0 = NaN in
    # CPM) or sum(y) == 0.
    
    if (any(is.na(y)) || sum(y) == 0) next

    w <- rep(1 / n_classes, n_classes)
    for (iter in seq_len(maxit)) {
      w_old <- w
      # computes expected multiplet expression under current weights W.
      mu <- as.vector(M_safe %*% w)
      # measures observed-to-expected gene ratios
      ratio <- y / pmax(mu, 1e-12)
      # updates each class weight in proportion to how strongly its marker
      # genes explain the observed counts, guaranteed to stay non-negative
      # (w >= 0).
      w <- w * as.vector(crossprod(M_safe, ratio)) / col_sums_M
      # Normalizes w so ∑ₖwₖ = 1, halts early if the largest weight
      # change across classes drops below tol (1e-6), and stores the
      # converged row in W[j, ].
      w <- pmax(w, 0)
      s <- sum(w)
      if (s > 0) w <- w / s

      if (max(abs(w - w_old)) < tol) break
    }
    W[j, ] <- w
    
    #calculate cost
    mu <- pmax(as.vector(M_safe %*% w), 1e-12)
    costs[j] <- sum(mu - y * log(mu) + lgamma(y + 1))
  }
  return(list(fractions = W, costs = costs))
}

#' analyticalSwarmInit
#'
#' Generates per-multiplet initial particle positions for
#' \code{\link{CIMseqSwarm}} using fast analytical deconvolution of singlet
#' class means.
#'
#' @description
#' \code{analyticalSwarmInit} builds a seeded, hybrid initial particle swarm for
#' each multiplet by combining an exact analytical deconvolution estimate, local
#' Gaussian perturbations around it, and broad half-normal exploration particles
#' on the probability simplex.
#'
#' @details
#' First estimates cell-type fractions for each multiplet via
#' \code{\link{.analyticalDeconv}}. For each multiplet, particle 1 is set to the
#' exact analytical estimate, a proportion (\code{local.prop}) of particles are
#' perturbed locally around that estimate, and the remaining particles are
#' drawn globally across the simplex to preserve exploratory search.
#'
#' \strong{Parameter Guidance:}
#' \itemize{
#'   \item \code{local.prop}: Controls the exploration-exploitation balance.
#'     For simple datasets with 3--6 discrete, well-separated cell types, values
#'     of \code{0.50}--\code{0.70} yield rapid convergence. For complex tissues
#'     with 8 or more clusters, continuous trajectories, or closely related
#'     sub-clusters, lower values (\code{0.30}--\code{0.40}, default \code{0.35})
#'     prevent the swarm from getting trapped in suboptimal local minima when
#'     class means blur intra-cluster heterogeneity.
#'   \item \code{sd.local}: Controls the spread of Gaussian perturbations around
#'     the analytical estimate prior to simplex normalization. Use smaller values
#'     (\code{0.03}--\code{0.05}) when singlet clusters are homogeneous, and
#'     larger values (\code{0.08}--\code{0.12}, default \code{0.10}) when
#'     clusters exhibit substantial internal heterogeneity or higher-order
#'     multiplets are present.
#'   \item \code{sd.global}: Controls the scale of half-normal draws for
#'     exploratory particles prior to simplex normalization. Because columns are
#'     normalized to sum to 1, the default (\code{0.25}) is scale-invariant and
#'     rarely requires adjustment.
#' }
#'
#' If warm-started deconvolution yields higher final Poisson costs
#' (\code{getData(swarm, "costs")}) than cold-started runs, decrease
#' \code{local.prop} and increase \code{maxit.stagnate} in
#' \code{\link{CIMseqSwarm}}.
#'
#' @name analyticalSwarmInit
#' @rdname analyticalSwarmInit
#' @aliases analyticalSwarmInit
#' @param singlets CIMseqSinglets; A \code{CIMseqSinglets} object.
#' @param multiplets CIMseqMultiplets; A \code{CIMseqMultiplets} object.
#' @param swarmsize integer; Number of swarm particles per multiplet. Must
#'   match the \code{swarmsize} passed to \code{\link{CIMseqSwarm}}.
#' @param local.prop numeric; Proportion of particles in \code{[0, 1]} seeded
#'   locally around the analytical solution (default \code{0.35}).
#' @param sd.local numeric; Standard deviation of Gaussian jitter applied to
#'   locally seeded particles before simplex normalization (default \code{0.10}).
#' @param sd.global numeric; Standard deviation of half-normal draws for
#'   globally exploratory particles before simplex normalization
#'   (default \code{0.25}).
#' @param seed integer; Random seed set prior to generating jittered particles.
#' @return A named list of numeric matrices (one per multiplet), each of
#'   dimension \code{n_classes x swarmsize} with columns summing to 1, suitable
#'   for passing to the \code{swarm.init} argument of \code{\link{CIMseqSwarm}}.
#' @seealso \code{\link{.analyticalDeconv}}, \code{\link{CIMseqSwarm}}
#' @importFrom stats rnorm
#' @examples
#' init_list <- analyticalSwarmInit(
#'   CIMseqSinglets_test, CIMseqMultiplets_test, swarmsize = 20
#' )
#' @export

analyticalSwarmInit <- function(
  singlets, multiplets, swarmsize = 150L, local.prop = 0.35,
  sd.local = 0.1, sd.global = 0.25, seed = 11L
) {
  set.seed(seed)
  # Computes the closed-form / fast analytical cell-type fraction matrix W
  # (dimensions n_multiplets × n_classes) using the singlet class means.
  W <- .analyticalDeconv(singlets, multiplets)
  W <- W[[1]]
  
  # Extracts the number of multiplets and cell classes from W.
  n_mul <- nrow(W); n_cls <- ncol(W)
  
  # Calculates how many particles will be concentrated near the analytical
  # estimate (at least 1L so the exact analytical particle always fits).
  n_local <- max(1L, as.integer(round(swarmsize * local.prop)))
  
  #Assigns the remaining particles (swarmsize - n_local) to broad, exploratory
  # positions across the simplex.
  n_global <- swarmsize - n_local
  
  # Pre-allocates the output list (one element per multiplet) and names
  # each element after its multiplet sample ID.
  init_list <- vector("list", n_mul)
  names(init_list) <- rownames(W)
  
  # Loops over each multiplet j and extracts its analytical fraction
  # vector w0 (length n_cls).
  for (j in seq_len(n_mul)) {
    w0 <- W[j, ]
    # Generates n_local - 1 locally perturbed particles by adding
    # Gaussian noise (sd = sd.local) to w0, clamping negative values to 0
    # (pmax(0, ...)), and reshaping into an n_cls × (n_local - 1) matrix.
    local_mat <- matrix(pmax(0, w0 + rnorm(n_cls * (n_local - 1L), 0, sd.local)), n_cls)
    
    # Generates n_global exploratory particles using folded/half-normal
    # draws (abs(rnorm(...)) with sd = sd.global) so PSO still searches
    # distant regions of the simplex in case w0 missed a minor cell type.
    global_mat <- matrix(abs(rnorm(n_cls * n_global, 0, sd.global)), n_cls)
    
    # Combines the exact analytical vector w0 (as particle 1), the locally
    # jittered particles (local_mat), and the global exploratory particles
    # (global_mat) into a single n_cls × swarmsize matrix.
    mat <- cbind(w0, local_mat, global_mat)
    
    # Divides every column with positive sum (pos) by its column sum cs[pos]
    # so all particle weights sum to 1. If any column ever summed to 0 (!pos),
    # it falls back safely to uniform weights (1 / n_cls).
    cs <- colSums(mat); pos <- cs > 0
    mat[, pos] <- sweep(mat[, pos, drop = FALSE], 2, cs[pos], "/")
    if (any(!pos)) mat[, !pos] <- 1 / n_cls
    
    #  Labels the rows with the sorted cell-type names (colnames(W)),
    # stores mat in init_list[[j]], and returns the full list of initialization
    # matrices.
    rownames(mat) <- colnames(W); init_list[[j]] <- mat
  }
  init_list
}
