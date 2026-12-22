#' @include All-classes.R
NULL

#' Vectorized Simplex Particle Swarm Optimization
#'
#' Internal particle swarm optimizer (SPSO2007) supporting warm-started
#' initial swarm states, probability simplex projection, stagnation-based early
#' stopping, and iteration tracking for \code{\link{CIMseqSwarm}}.
#'
#' @param par Numeric vector whose length defines the dimensionality of the
#'   optimization problem (number of cell classes).
#' @param fn Vectorized objective function taking an \code{npar x s} matrix of
#'   candidate particle positions and returning a numeric vector of length
#'   \code{s}.
#' @param lower Numeric lower bound(s) on the variables.
#' @param upper Numeric upper bound(s) on the variables.
#' @param swarmInit Optional \code{npar x s} numeric matrix of initial particle
#'   positions on the probability simplex.
#' @param control List of control parameters:
#'   \describe{
#'     \item{\code{trace}}{Integer; if \code{> 0}, prints progress messages.}
#'     \item{\code{fnscale}}{Numeric scaling factor applied as \code{fn(X) / fnscale}.}
#'     \item{\code{maxit}}{Integer maximum number of iterations (default \code{1000L}).}
#'     \item{\code{maxf}}{Numeric maximum number of function evaluations (default \code{Inf}).}
#'     \item{\code{abstol}}{Numeric absolute convergence tolerance (default \code{-Inf}).}
#'     \item{\code{reltol}}{Numeric relative swarm diameter tolerance for restarts (default \code{0}).}
#'     \item{\code{REPORT}}{Integer iteration interval for progress reporting (default \code{10L}).}
#'     \item{\code{s}}{Integer swarm size (default \code{floor(10 + 2 * sqrt(npar))}).}
#'     \item{\code{k}}{Integer number of informants per particle (default \code{3}).}
#'     \item{\code{p}}{Numeric informant probability (default \code{1 - (1 - 1 / s)^k}).}
#'     \item{\code{w}}{Numeric inertia weight, or length-2 vector \code{c(w0, w1)} for linear decay.}
#'     \item{\code{c.p}}{Numeric cognitive (personal best) acceleration constant.}
#'     \item{\code{c.g}}{Numeric social (informant best) acceleration constant.}
#'     \item{\code{d}}{Numeric domain diameter (default \code{sqrt(sum((upper - lower)^2))}).}
#'     \item{\code{v.max}}{Numeric maximum velocity factor relative to \code{d} (default \code{NA}).}
#'     \item{\code{max.restart}}{Integer maximum number of swarm restarts (default \code{Inf}).}
#'     \item{\code{maxit.stagnate}}{Integer maximum iterations without improvement \code{>= eps.stagnate} (default \code{15}).}
#'     \item{\code{eps.stagnate}}{Numeric minimum improvement threshold resetting stagnation counter (default \code{1e-3}).}
#'     \item{\code{trace.stats}}{Logical; if \code{TRUE} and \code{trace > 0}, records iteration history.}
#'   }
#' @param ... Additional arguments passed to \code{fn}.
#' @return A list with elements \code{par}, \code{value}, \code{counts},
#'   \code{convergence}, \code{message}, and (if \code{trace > 0} and
#'   \code{trace.stats = TRUE}) \code{stats}.
#' @author Claus Bendtsen, modified by Martin Enge and Jason T. Serviss
#' @importFrom stats runif
#' @keywords internal

.pso <- function(
  par, fn, lower = -1, upper = 1, swarmInit = NULL, control = list(), ...
) {
  fn1 <- function(X) as.numeric(fn(X, ...)) / p.fnscale
  mrunif <- function(n, m, lo, hi) {
    matrix(runif(n * m, 0, 1), nrow = n, ncol = m) * (hi - lo) + lo
  }
  norm <- function(x) sqrt(sum(x * x))
  project_simplex <- function(M) {
    cs <- colSums(M)
    pos <- cs > 0
    M[, pos] <- sweep(M[, pos, drop = FALSE], 2, cs[pos], "/")
    if (any(!pos)) M[, !pos] <- 1 / nrow(M)
    M
  }

  npar <- length(par)
  lower <- as.double(rep(lower, length.out = npar))
  upper <- as.double(rep(upper, length.out = npar))

  con <- list(
    trace = 0L, fnscale = 1, maxit = 1000L, maxf = Inf, abstol = -Inf,
    reltol = 0, REPORT = 10L, s = NA, k = 3, p = NA, w = 1 / (2 * log(2)),
    c.p = 0.5 + log(2), c.g = 0.5 + log(2), d = NA, v.max = NA,
    max.restart = Inf, maxit.stagnate = 15, eps.stagnate = 1e-3,
    trace.stats = FALSE
  )
  nmsC <- names(con)
  namc <- names(control)
  con[namc] <- control
  if (length(noNms <- namc[!namc %in% nmsC])) {
    warning("unknown names in control: ", paste(noNms, collapse = ", "))
  }
  if (any(upper == Inf | lower == -Inf)) {
    stop("fixed bounds must be provided")
  }

  p.trace <- con[["trace"]] > 0L
  p.fnscale <- con[["fnscale"]]
  p.maxit <- con[["maxit"]]
  p.maxf <- con[["maxf"]]
  p.abstol <- con[["abstol"]]
  p.reltol <- con[["reltol"]]
  p.report <- as.integer(con[["REPORT"]])
  p.s <- if (is.null(con[["s"]]) || is.na(con[["s"]])) {
    floor(10 + 2 * sqrt(npar))
  } else {
    con[["s"]]
  }
  p.p <- ifelse(is.na(con[["p"]]), 1 - (1 - 1 / p.s)^con[["k"]], con[["p"]])
  p.w0 <- con[["w"]]
  if (length(p.w0) > 1L) {
    p.w1 <- p.w0[2L]
    p.w0 <- p.w0[1L]
  } else {
    p.w1 <- p.w0
  }
  p.c.p <- con[["c.p"]]
  p.c.g <- con[["c.g"]]
  p.d <- ifelse(is.na(con[["d"]]), norm(upper - lower), con[["d"]])
  p.vmax <- con[["v.max"]] * p.d
  p.maxrestart <- con[["max.restart"]]
  p.maxstagnate <- con[["maxit.stagnate"]]
  p.epsstagnate <- con[["eps.stagnate"]]
  p.trace.stats <- as.logical(con[["trace.stats"]])

  if (p.trace && p.trace.stats) {
    stats.trace.it <- c()
    stats.trace.error <- c()
    stats.trace.f <- NULL
    stats.trace.x <- NULL
  }

  if (p.reltol != 0) p.reltol <- p.reltol * p.d
  lowerM <- matrix(lower, nrow = npar, ncol = p.s)
  upperM <- matrix(upper, nrow = npar, ncol = p.s)

  X <- if (is.null(swarmInit)) mrunif(npar, p.s, lower, upper) else swarmInit
  if (nrow(X) != npar || ncol(X) != p.s) {
    stop(paste(
      "User-supplied swarm start state is not conformant with other arguments. nrow=",
      nrow(X), "npar=", npar, "ncol=", ncol(X), "p.s=", p.s
    ))
  }
  if (!any(is.na(par)) && all(par >= lower) && all(par <= upper)) {
    X[, 1L] <- par
  }

  V <- (mrunif(npar, p.s, lower, upper) - X) / 2
  if (!is.na(p.vmax)) {
    temp <- apply(V, 2L, norm)
    temp <- pmin.int(temp, p.vmax) / pmax(temp, .Machine$double.eps)
    V <- V %*% diag(temp)
  }

  f.x <- fn1(X)
  stats.feval <- p.s
  P <- X
  f.p <- f.x
  i.best <- which.min(f.p)
  error <- f.p[i.best]
  init.links <- TRUE

  if (p.trace && p.report == 1L) {
    message("It 1: fitness=", signif(error, 4))
    if (p.trace.stats) {
      stats.trace.it <- c(stats.trace.it, 1L)
      stats.trace.error <- c(stats.trace.error, error)
      stats.trace.f <- c(stats.trace.f, list(f.x))
      stats.trace.x <- c(stats.trace.x, list(X))
    }
  }

  stats.iter <- 1L
  stats.restart <- 0L
  stats.stagnate <- 0L

  while (
    stats.iter < p.maxit && stats.feval < p.maxf && error > p.abstol &&
      stats.restart < p.maxrestart && stats.stagnate < p.maxstagnate
  ) {
    stats.iter <- stats.iter + 1L
    if (p.p != 1 && init.links) {
      links <- matrix(runif(p.s * p.s, 0, 1) <= p.p, p.s, p.s)
      diag(links) <- TRUE
    }

    j <- if (p.p == 1) {
      rep(i.best, p.s)
    } else {
      vapply(seq_len(p.s), function(i) {
        idx <- which(links[, i])
        idx[which.min(f.p[idx])]
      }, integer(1L))
    }

    w_curr <- p.w0 + (p.w1 - p.w0) * max(stats.iter / p.maxit, stats.feval / p.maxf)
    V <- w_curr * V + mrunif(npar, p.s, 0, p.c.p) * (P - X)
    temp <- j != seq_len(p.s)
    if (any(temp)) {
      V[, temp] <- V[, temp] + mrunif(npar, sum(temp), 0, p.c.g) * (P[, j[temp]] - X[, temp])
    }

    if (!is.na(p.vmax)) {
      temp <- apply(V, 2L, norm)
      temp <- pmin.int(temp, p.vmax) / pmax(temp, .Machine$double.eps)
      V <- V %*% diag(temp)
    }

    X <- X + V
    below <- X < lowerM
    if (any(below)) {
      X[below] <- lowerM[below]
      V[below] <- 0
    }
    above <- X > upperM
    if (any(above)) {
      X[above] <- upperM[above]
      V[above] <- 0
    }

    X <- project_simplex(X)

    f.x <- fn1(X)
    stats.feval <- stats.feval + p.s

    improved <- f.x < f.p
    if (any(improved)) {
      P[, improved] <- X[, improved]
      f.p[improved] <- f.x[improved]
      i.best <- which.min(f.p)
    }

    if (stats.feval >= p.maxf) break

    if (p.reltol != 0) {
      d <- X - P[, i.best]
      d <- sqrt(max(colSums(d * d)))
      if (d < p.reltol) {
        X <- project_simplex(mrunif(npar, p.s, lower, upper))
        V <- (mrunif(npar, p.s, lower, upper) - X) / 2
        if (!is.na(p.vmax)) {
          temp <- apply(V, 2L, norm)
          temp <- pmin.int(temp, p.vmax) / pmax(temp, .Machine$double.eps)
          V <- V %*% diag(temp)
        }
        stats.restart <- stats.restart + 1L
        if (p.trace) message("It ", stats.iter, ": restarting")
      }
    }

    init.links <- abs(f.p[i.best] - error) < p.epsstagnate
    stats.stagnate <- ifelse(init.links, stats.stagnate + 1L, 0L)
    error <- f.p[i.best]

    if (p.trace && stats.iter %% p.report == 0L) {
      if (p.reltol != 0) {
        message(
          "It ", stats.iter, ": fitness=", signif(error, 4), ", swarm diam.=",
          signif(d, 4)
        )
      } else {
        message("It ", stats.iter, ": fitness=", signif(error, 4))
      }
      if (p.trace.stats) {
        stats.trace.it <- c(stats.trace.it, stats.iter)
        stats.trace.error <- c(stats.trace.error, error)
        stats.trace.f <- c(stats.trace.f, list(f.x))
        stats.trace.x <- c(stats.trace.x, list(X))
      }
    }
  }

  if (error <= p.abstol) {
    msg <- "Converged"
    msgcode <- 0L
  } else if (stats.feval >= p.maxf) {
    msg <- "Maximal number of function evaluations reached"
    msgcode <- 1L
  } else if (stats.iter >= p.maxit) {
    msg <- "Maximal number of iterations reached"
    msgcode <- 2L
  } else if (stats.restart >= p.maxrestart) {
    msg <- "Maximal number of restarts reached"
    msgcode <- 3L
  } else {
    msg <- "Maximal number of iterations without improvement reached"
    msgcode <- 4L
  }

  if (p.trace) message(msg)
  o <- list(
    par = P[, i.best],
    value = f.p[i.best],
    counts = c("function" = stats.feval, "iteration" = stats.iter, "restarts" = stats.restart),
    convergence = msgcode,
    message = msg
  )
    if (p.trace && p.trace.stats) {
      o <- c(o, list(stats = list(
        it = stats.trace.it, error = stats.trace.error,
        f = stats.trace.f, x = stats.trace.x
      )))
    }
  o
}
