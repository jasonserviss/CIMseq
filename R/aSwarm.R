#' Fast Analytical Deconvolution Using Singlet Class Means
#'
#' Estimates cell-type fractions for each multiplet using class-wise mean
#' expression profiles via Poisson Maximum Likelihood (EM / multiplicative
#' updates) or Non-Negative Least Squares (NNLS), normalized to the simplex.
#'
#' The \code{method = "poisson"} branch models each gene count \eqn{y_g}{y_g} in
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
#' The NNLS method solves a simplex-constrained Non-Negative Least Squares
#' problem independently for each multiplet using Projected Gradient Descent
#' (PGD). Mathematically, for multiplet j, it finds the weight vector
#' \eqn{\mathbf{w}} that minimizes the squared error between observed expression
#' \eqn{\mathbf{y}} and the linear combination of class means
#' \eqn{\mathbf{M}\mathbf{w}}, subject to weights being non-negative and
#' summing to 1:
#'
#' \deqn{
#'   \min_{\mathbf{w}} \frac{1}{2} \|\mathbf{M}\mathbf{w} - \mathbf{y}\|_2^2
#'   \quad \text{subject to} \quad
#'   w_k \ge 0, \quad \sum_{k=1}^{K} w_k = 1
#' }
#'
#' @param singlets A \code{CIMseqSinglets} object.
#' @param multiplets A \code{CIMseqMultiplets} object.
#' @param method Character; \code{"poisson"} (default, exact Poisson MLE matching
#'   CIMseq's count likelihood) or \code{"nnls"} (fast least-squares on CPM).
#' @param features Optional character or integer vector of gene indices/names
#'   to use (defaults to \code{getData(singlets, "features")}).
#' @param maxit Integer; maximum EM iterations for \code{"poisson"} (default 200).
#' @param tol Numeric; convergence tolerance on fraction changes (default 1e-6).
#'
#' @return A numeric matrix of estimated fractions (multiplets x cell classes),
#'   matching the structure of \code{getData(swarm, "fractions")}.
#' @export

analyticalDeconv <- function(
  singlets,
  multiplets,
  method = c("poisson", "nnls"),
  features = NULL,
  maxit = 200L,
  tol = 1e-6
) {
  # Validates that method is either "poisson" (default) or "nnls", throwing an
  # informative error otherwise.
  
  method <- match.arg(method)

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

  if (method == "poisson") {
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
    }
  } else if (method == "nnls") {
    # Fast coordinate-descent / projected gradient NNLS on the simplex.
    # These loops solve a simplex-constrained Non-Negative Least Squares (NNLS)
    # problem independently for each multiplet using Projected Gradient \
    # Descent (PGD).
    
    # Precomputes MtM and its largest singular
    # value L = ||MtM||₂. Setting step
    # size η = 1/L guarantees monotone convergence of projected gradient
    # descent.
    
    MtM <- crossprod(M)
    L <- norm(MtM, type = "2") # Lipschitz constant for step size
    step <- if (L > 0) 1 / L else 1e-6

    # Computes the least-squares gradient ∇𝑓(w) = MᵀMw - Mᵀy,
    # takes a step -step * grad, projects back onto the simplex via
    # .proj_simplex(), stops when max(abs(w - w_old)) < tol, and returns W.

    for (j in seq_len(n_mul)) {
      # Pulls the gene expression vector for multiplet j as a standard
      # numeric vector.
      y <- as.numeric(mul_cpm[, j])
      # Skips empty or corrupted multiplets. If skipped, row W[j, ] keeps its
      # default uniform initialization (1 / n_classes).
      if (any(is.na(y)) || sum(y) == 0) next
      # Computes Mᵀy (a short vector of length n_classes measuring the
      # dot-product similarity between multiplet j and each cell-type mean).
      # Doing this once outside the iter loop avoids multiplying a
      # genes × classes matrix inside every iteration.
      Mty <- as.vector(crossprod(M, y))
      # Starts the search at the exact center of the probability simplex
      # (equal proportions for all cell types).
      w <- rep(1 / n_classes, n_classes)

      for (iter in seq_len(maxit)) {
        # Saves the previous iteration's weights so we can measure how much
        # w moved at the end of the step.
        w_old <- w
        # Computes the gradient of the objective function f(w) = ½‖Mw - y‖₂²:
        # ∇𝑓(𝐰) = 𝐌ᵀ(𝐌𝐰 − 𝐲) = (𝐌ᵀ𝐌)𝐰 − 𝐌ᵀ𝐲
        # Because MtM is only n_classes × n_classes (e.g., 3 × 3 or 10 × 10),
        # this matrix-vector multiply takes nanoseconds regardless of how
        # many genes are in the dataset.
        grad <- as.vector(MtM %*% w) - Mty
        # proj_simplex(...) snaps the updated vector back onto the nearest
        # valid point on the probability simplex (zeroing out negative weights
        # and shifting values so ∑ wₖ = 1.
        # w - step * grad takes an unconstrained downhill step against the
        # gradient. Because step = 1 / L (where L is the Lipschitz constant
        # of ∇ f), the step is guaranteed never to overshoot and oscillate.
        w <- .proj_simplex(w - step * grad)
        # Checks the 𝐿∞ stopping criterion—if no single cell-type fraction
        # changed by more than tol (1e-6), the algorithm has converged and
        # exits early.
        if (max(abs(w - w_old)) < tol) break
      }
      # Stores the converged fraction vector for multiplet j into row j of the
      # output matrix.
      W[j, ] <- w
    }
  }

  return(W)
}

# Implements the exact Euclidean projection onto the probability simplex by
# taking an unconstrained vector 𝐯 ∈ ℝᴷ (after a gradient descent step) and
# finds the closest point W on the probability simplex
# (Δᴷ⁻¹ = {𝐰 : wₖ ≥ 0, ∑ₖ₌₁ᴷ wₖ = 1}) in Euclidean distance:
# min_w ½ ‖w − v‖₂²   subject to   wₖ ≥ 0,  ∑_{k=1}^K wₖ = 1.
# From KKT optimality conditions, the exact solution always has the form:
# 𝑤ₖ = max(𝑣ₖ − θ, 0). Imagine pouring water into a container whose floor has
# heights −vₖ, or shifting every coordinate down by a single scalar
# threshold θ and clipping negative values at 0. proj_simplex() finds the
# exact θ so the remaining positive pieces sum to 1.
#
# Worked Numerical Example
#
# Suppose v = (0.8, 0.5, -0.1):
# Sort: u = (0.8, 0.5, -0.1)
# cssv: (0.8 - 1, 1.3 - 1, 1.2 - 1) = (-0.2, 0.3, 0.2)
# Test 𝑢ᵢ − cssvᵢ / 𝑖 >0:
#   i = 1: 0.8 - (-0.2)/1 = 1.0 > 0 (True)
#   i = 2: 0.5 - (0.3)/2 = 0.35 > 0 (True)
#   i = 3: -0.1 - (0.2)/3 = -0.167 > 0 (False)
# rho: max(1, 2) = 2 (two cell types survive)
# theta: cssv₂ / 2 = 0.3 / 2 = 0.15
# pmax(v - 0.15, 0): max((0.65, 0.35, -0.25), 0) = (0.65, 0.35, 0)
# — non-negative and sums to 1.0.

.proj_simplex <- function(v) {
  # Sorts the elements of v from largest to smallest. Because
  # wₖ = max(vₖ − θ, 0), the coordinates that survive (𝑤ₖ > 0) are guaranteed
  # to be the top ρ largest elements of v for some integer ρ ∈ {1, …, K}.
  u <- sort(v, decreasing = TRUE)
  
  # Computes the cumulative sum of the top i sorted values minus 1:
  # 𝑐𝑠𝑠𝑣ᵢ = (∑ₘ₌₁ⁱ 𝑢ₘ) − 1
  # If exactly the top i elements survive, then
  # ∑ₘ₌₁ⁱ (uₘ - θ) = 1 ⟹ θ = (∑ₘ₌₁ⁱ uₘ - 1) / i = cssvᵢ / i
  cssv <- cumsum(u) - 1
  
  #Creates the index vector \(1, 2, \dots, K\) representing candidate counts
  # ρ of non-zero classes.
  ind <- seq_along(v)
  
  # Tests each candidate ρ = i to see if the smallest included element 𝑢ᵢ
  # remains strictly positive after subtracting the candidate threshold
  # θᵢ = cssvᵢ / i: 𝑢ᵢ − cssvᵢ / i > 0.
  # The largest index ρ satisfying this inequality is the exact number of
  # non-zero cell types in the projected solution
  # (note that for i = 1, u₁ - (u₁ - 1)/1 = 1 > 0,
  # so rho is always at least 1).
  rho <- max(ind[u - cssv / ind > 0])
  
  # Computes the exact Lagrange multiplier / shift threshold θ using the
  # winning support size ρ.
  theta <- cssv[rho] / rho
  # Applies the shift 𝑣ₖ − 𝜃 to the original (unsorted) vector
  # v and clamps any negative entries to 0, returning a vector
  # where every entry is ≥ 0 and the sum is guaranteed to equal 1.
  pmax(v - theta, 0)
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
#' \code{\link{analyticalDeconv}}. For each multiplet, particle 1 is set to the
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
#' @param method character; Deconvolution method passed to
#'   \code{\link{analyticalDeconv}} (\code{"poisson"} or \code{"nnls"}).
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
#'   for passing to the \code{swarmInit} argument of \code{\link{CIMseqSwarm}}.
#' @seealso \code{\link{analyticalDeconv}}, \code{\link{CIMseqSwarm}},
#'   \code{\link{swarmInit}}
#' @importFrom stats rnorm
#' @examples
#' init_list <- analyticalSwarmInit(
#'   CIMseqSinglets_test, CIMseqMultiplets_test, swarmsize = 20
#' )
#' @export

analyticalSwarmInit <- function(
  singlets, multiplets, swarmsize = 150L,
  method = "poisson", local.prop = 0.35,
  sd.local = 0.1, sd.global = 0.25, seed = 11L
) {
  set.seed(seed)
  # Computes the closed-form / fast analytical cell-type fraction matrix W
  # (dimensions n_multiplets × n_classes) using the singlet class means.
  W <- analyticalDeconv(singlets, multiplets, method = method)
  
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
