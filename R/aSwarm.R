#' Fast Analytical Deconvolution Using Singlet Class Means
#'
#' Estimates cell-type fractions for each multiplet using class-wise mean
#' expression profiles via Poisson Maximum Likelihood (EM / multiplicative
#' updates) or Non-Negative Least Squares (NNLS), normalized to the simplex.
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
  W <- matrix(1 / n_classes, nrow = n_mul, ncol = n_classes)
  rownames(W) <- colnames(mul_cpm)
  colnames(W) <- class_levels

  if (method == "poisson") {
    # Multiplicative EM updates for Poisson likelihood: Y_j ~ Poisson(M %*% w_j)
    # Equivalent to KL-divergence NMF with fixed basis M and sum(w_j) = 1
    col_sums_M <- colSums(M_safe)

    for (j in seq_len(n_mul)) {
      y <- as.numeric(mul_cpm[, j])
      if (any(is.na(y)) || sum(y) == 0) next

      w <- rep(1 / n_classes, n_classes)
      for (iter in seq_len(maxit)) {
        w_old <- w
        mu <- as.vector(M_safe %*% w)
        ratio <- y / pmax(mu, 1e-12)
        w <- w * as.vector(crossprod(M_safe, ratio)) / col_sums_M
        w <- pmax(w, 0)
        s <- sum(w)
        if (s > 0) w <- w / s

        if (max(abs(w - w_old)) < tol) break
      }
      W[j, ] <- w
    }
  } else if (method == "nnls") {
    # Fast coordinate-descent / projected gradient NNLS on the simplex
    MtM <- crossprod(M)
    L <- norm(MtM, type = "2") # Lipschitz constant for step size
    step <- if (L > 0) 1 / L else 1e-6

    proj_simplex <- function(v) {
      u <- sort(v, decreasing = TRUE)
      cssv <- cumsum(u) - 1
      ind <- seq_along(v)
      rho <- max(ind[u - cssv / ind > 0])
      theta <- cssv[rho] / rho
      pmax(v - theta, 0)
    }

    for (j in seq_len(n_mul)) {
      y <- as.numeric(mul_cpm[, j])
      Mty <- as.vector(crossprod(M, y))
      w <- rep(1 / n_classes, n_classes)

      for (iter in seq_len(maxit)) {
        w_old <- w
        grad <- as.vector(MtM %*% w) - Mty
        w <- proj_simplex(w - step * grad)
        if (max(abs(w - w_old)) < tol) break
      }
      W[j, ] <- w
    }
  }

  return(W)
}

#' analyticalSwarmInit
#'
#' Generates per-multiplet initial particle positions for
#' \code{\link{CIMseqSwarm}} using fast analytical deconvolution of singlet
#' class means.
#'
#' @details
#' First estimates cell-type fractions for each multiplet via
#' \code{\link{analyticalDeconv}}. For each multiplet, particle 1 is set to the
#' exact analytical estimate, a fraction (\code{local.prop}) of particles are
#' perturbed locally around that estimate, and the remaining particles are
#' drawn globally across the simplex to preserve exploratory search.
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
#'   locally around the analytical solution (default \code{0.7}).
#' @param sd.local numeric; Standard deviation of Gaussian jitter applied to
#'   locally seeded particles before simplex normalization (default \code{0.05}).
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
  method = "poisson", local.prop = 0.7,
  sd.local = 0.05, sd.global = 0.25, seed = 11L
) {
  set.seed(seed)
  W <- analyticalDeconv(singlets, multiplets, method = method)
  n_mul <- nrow(W); n_cls <- ncol(W)
  n_local <- max(1L, as.integer(round(swarmsize * local.prop)))
  n_global <- swarmsize - n_local

  init_list <- vector("list", n_mul)
  names(init_list) <- rownames(W)
  for (j in seq_len(n_mul)) {
    w0 <- W[j, ]
    local_mat <- matrix(pmax(0, w0 + rnorm(n_cls * (n_local - 1L), 0, sd.local)), n_cls)
    global_mat <- matrix(abs(rnorm(n_cls * n_global, 0, sd.global)), n_cls)
    mat <- cbind(w0, local_mat, global_mat)
    cs <- colSums(mat); pos <- cs > 0
    mat[, pos] <- sweep(mat[, pos, drop = FALSE], 2, cs[pos], "/")
    if (any(!pos)) mat[, !pos] <- 1 / n_cls
    rownames(mat) <- colnames(W); init_list[[j]] <- mat
  }
  init_list
}
