
test_that("analyticalSwarmInit generates valid simplex-normalized matrices", {
  output <- analyticalSwarmInit(CIMseqSinglets_test, CIMseqMultiplets_test)
  expect_true(length(output) == 3)
  expect_true(nrow(output[[1]]) == 3)
  expect_true(ncol(output[[1]]) == 150)
  expect_type(output, "list")
  expect_true(mode(output) == "list")
})

test_that(".pso stops early on stagnation (maxit.stagnate)", {
  set.seed(42)
  flat_fn <- function(X) rep(5.0, ncol(X))

  suppressMessages(res <- CIMseq:::.pso(
    par = rep(NA_real_, 3),
    fn = flat_fn,
    lower = 0,
    upper = 1,
    control = list(
      maxit = 100L,
      s = 10L,
      maxit.stagnate = 4L,
      eps.stagnate = 1e-3
    )
  ))

  expect_equal(res$convergence, 4L)
  expect_match(res$message, "without improvement reached")
  expect_equal(res$counts[["iteration"]], 5L)
  expect_true(all(res$par >= 0 & res$par <= 1))
  expect_equal(res$value, 5.0)
})

test_that(".pso simplex projection handles all-zero particle clamping without NaN", {
  set.seed(123)
  # Minimized at zero -> pushes particles to lower bound = 0,
  # triggering the `any(!pos)` uniform fallback (1 / nrow(M))
  zero_pull_fn <- function(X) colSums(X)

  suppressMessages(res <- CIMseq:::.pso(
    par = rep(NA_real_, 4),
    fn = zero_pull_fn,
    lower = 0,
    upper = 1,
    control = list(maxit = 15L, s = 8L)
  ))

  expect_false(any(is.nan(res$par)))
  expect_true(all(res$par >= 0))
  expect_equal(sum(res$par), 1, tolerance = 1e-10)
})

test_that(".pso preserves simplex constraint across swarm restarts (reltol) and max.restart", {
  set.seed(77)
  target <- c(0.2, 0.5, 0.3)
  quad_fn <- function(X) colSums((X - target)^2)

  # Large reltol triggers swarm restart + simplex re-projection and stops via max.restart
  suppressMessages(res <- CIMseq:::.pso(
    par = rep(NA_real_, 3),
    fn = quad_fn,
    lower = 0,
    upper = 1,
    control = list(
      maxit = 20L,
      s = 10L,
      reltol = 5,
      max.restart = 2L,
      maxit.stagnate = 20L
    )
  ))

  expect_equal(res$counts[["restarts"]], 2L)
  expect_equal(res$convergence, 3L)
  expect_match(res$message, "restarts reached")
  expect_false(any(is.nan(res$par)))
  expect_equal(sum(res$par), 1, tolerance = 1e-10)
})

test_that(".pso covers p = 1, v.max clamping, inertia decay, default s, and valid par seed", {
  set.seed(101)
  quad_fn <- function(X) colSums((X - 0.3)^2)

  suppressMessages(res <- CIMseq:::.pso(
    par = c(0.2, 0.5, 0.3),
    fn = quad_fn,
    lower = 0,
    upper = 1,
    control = list(
      maxit = 8L,
      s = NA,
      p = 1,
      w = c(0.9, 0.4),
      v.max = 0.2,
      reltol = 5,
      max.restart = 2L
    )
  ))

  expect_equal(res$convergence, 3L)
  expect_equal(sum(res$par), 1, tolerance = 1e-10)
})

test_that(".pso covers trace messages, trace.stats, abstol, and maxf stopping criteria", {
  set.seed(303)
  quad_fn <- function(X) colSums((X - 0.25)^2)

  # 1. trace = 1 + trace.stats = TRUE (without reltol and with reltol)
  suppressMessages(expect_message(
    res_trace <- CIMseq:::.pso(
      par = rep(NA_real_, 2),
      fn = quad_fn,
      lower = 0,
      upper = 1,
      control = list(maxit = 3L, s = 5L, trace = 1L, REPORT = 1L, trace.stats = TRUE)
    ),
    "It 1:"
  ))
  expect_true("stats" %in% names(res_trace))
  expect_equal(res_trace$stats$it, 1:3)
  expect_equal(res_trace$convergence, 2L)

  suppressMessages(expect_message(
    CIMseq:::.pso(
      par = rep(NA_real_, 2),
      fn = quad_fn,
      lower = 0,
      upper = 1,
      control = list(maxit = 2L, s = 5L, reltol = 0.001, trace = 1L, REPORT = 1L)
    ),
    "swarm diam.="
  ))

  # 2. abstol convergence (code 0) and maxf stopping (code 1)
  suppressMessages(res_abstol <- CIMseq:::.pso(
    par = rep(NA_real_, 2),
    fn = quad_fn,
    lower = 0,
    upper = 1,
    control = list(maxit = 10L, s = 5L, abstol = 10)
  ))
  expect_equal(res_abstol$convergence, 0L)
  expect_equal(res_abstol$message, "Converged")

  suppressMessages(res_maxf <- CIMseq:::.pso(
    par = rep(NA_real_, 2),
    fn = quad_fn,
    lower = 0,
    upper = 1,
    control = list(maxit = 50L, s = 5L, maxf = 8L)
  ))
  expect_equal(res_maxf$convergence, 1L)
  expect_match(res_maxf$message, "function evaluations reached")
})

test_that(".pso validates swarmInit dimensions, bounds, and control names", {
  dummy_fn <- function(X) colSums(X^2)

  # Wrong swarmInit dimensions
  bad_init <- matrix(0.5, nrow = 2, ncol = 5)
  suppressMessages(expect_error(
    CIMseq:::.pso(
      par = rep(NA_real_, 3),
      fn = dummy_fn,
      lower = 0,
      upper = 1,
      swarmInit = bad_init,
      control = list(s = 5L)
    ),
    "User-supplied swarm start state is not conformant"
  ))

  # Valid custom swarmInit succeeds
  good_init <- analyticalSwarmInit(CIMseqSinglets_test, CIMseqMultiplets_test)
  suppressMessages(res_init <- CIMseq:::.pso(
    par = rep(NA_real_, nrow(good_init[[1]])),
    fn = dummy_fn,
    lower = 0,
    upper = 1,
    swarmInit = good_init[[1]],
    control = list(maxit = 5L, s = ncol(good_init[[1]]))
  ))
  expect_equal(sum(res_init$par), 1, tolerance = 1e-10)

  # Infinite bounds error & unknown control warning
  suppressMessages(expect_error(
    CIMseq:::.pso(par = c(0.5, 0.5), fn = dummy_fn, lower = -Inf, upper = 1),
    "fixed bounds must be provided"
  ))
  suppressMessages(expect_warning(
    CIMseq:::.pso(
      par = c(0.5, 0.5), fn = dummy_fn, lower = 0, upper = 1,
      control = list(maxit = 2L, s = 4L, unknown_opt = TRUE)
    ),
    "unknown names in control"
  ))
})
