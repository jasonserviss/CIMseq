context("psoptim")


test_that("check that swarmInit runs without issue", {
  output <- analyticalSwarmInit(CIMseqSinglets_test, CIMseqMultiplets_test)
  expect_true(length(output) == 3)
  expect_true(nrow(output[[1]]) == 3)
  expect_true(ncol(output[[1]]) == 150)
  expect_is(output, "list")
  expect_true(mode(output) == "list")
  expect_error(swarmInit(CIMseqSinglets_test, 1))
})

test_that("pso.2.0 stops early on stagnation (maxit.stagnate)", {
  set.seed(42)
  # Constant objective function -> zero improvement from iteration 1
  flat_fn <- function(X) {
    if (is.matrix(X)) rep(5.0, ncol(X)) else 5.0
  }

  res <- pso.2.0(
    par = rep(NA_real_, 3),
    fn = flat_fn,
    lower = 0,
    upper = 1,
    control = list(
      maxit = 100L,
      s = 10L,
      maxit.stagnate = 4L,
      eps.stagnate = 1e-3,
      vectorize = TRUE
    )
  )

  expect_equal(res$convergence, 4)
  expect_match(res$message, "without improvement reached")
  expect_lt(res$counts[["iteration"]], 100)
  expect_equal(res$counts[["iteration"]], 5)
  expect_true(all(res$par >= 0 & res$par <= 1))
  expect_equal(res$value, 5.0)
})

test_that("pso.2.0 simplex projection handles all-zero particle clamping without NaN", {
  set.seed(123)
  # Objective minimized at zero pushes particles to lower bound = 0,
  # triggering the `any(!pos)` fallback (1 / nrow(X))
  zero_pull_fn <- function(X) {
    if (is.matrix(X)) colSums(X) else sum(X)
  }

  res <- pso.2.0(
    par = rep(NA_real_, 4),
    fn = zero_pull_fn,
    lower = 0,
    upper = 1,
    control = list(maxit = 15L, s = 8L, vectorize = TRUE)
  )

  expect_false(any(is.nan(res$par)))
  expect_true(all(res$par >= 0))
  expect_equal(sum(res$par), 1, tolerance = 1e-10)
})

test_that("pso.2.0 preserves simplex constraint across swarm restarts (reltol)", {
  set.seed(77)
  target <- c(0.2, 0.5, 0.3)
  quad_fn <- function(X) {
    if (is.matrix(X)) colSums((X - target)^2) else sum((X - target)^2)
  }

  # Large reltol forces d < p.reltol and triggers swarm restart + simplex re-projection
  res <- pso.2.0(
    par = rep(NA_real_, 3),
    fn = quad_fn,
    lower = 0,
    upper = 1,
    control = list(
      maxit = 12L,
      s = 10L,
      reltol = 5,
      max.restart = 3L,
      maxit.stagnate = 20L,
      vectorize = TRUE
    )
  )

  expect_gte(res$counts[["restarts"]], 1)
  expect_false(any(is.nan(res$par)))
  expect_equal(sum(res$par), 1, tolerance = 1e-10)
})

test_that("pso.2.0 validates swarmInit dimensions, bounds, and control names", {
  dummy_fn <- function(X) if (is.matrix(X)) colSums(X^2) else sum(X^2)

  # Wrong swarmInit dimensions
  bad_init <- matrix(0.5, nrow = 2, ncol = 5)
  expect_error(
    pso.2.0(
      par = rep(NA_real_, 3),
      fn = dummy_fn,
      lower = 0,
      upper = 1,
      swarmInit = bad_init,
      control = list(s = 5L)
    ),
    "User-supplied swarm start state is not conformant"
  )

  # Valid custom swarmInit succeeds
  good_init <- analyticalSwarmInit(CIMseqSinglets_test, CIMseqMultiplets_test)
  res_init <- pso.2.0(
    par = rep(NA_real_, nrow(good_init[[1]])),
    fn = dummy_fn,
    lower = 0,
    upper = 1,
    swarmInit = good_init[[1]],
    control = list(maxit = 5L, s = ncol(good_init[[1]]))
  )
  expect_equal(sum(res_init$par), 1, tolerance = 1e-10)

  # Infinite bounds error & unknown control warning
  expect_error(
    pso.2.0(par = c(0.5, 0.5), fn = dummy_fn, lower = -Inf, upper = 1),
    "fixed bounds must be provided"
  )
  expect_warning(
    pso.2.0(
      par = c(0.5, 0.5), fn = dummy_fn, lower = 0, upper = 1,
      control = list(maxit = 2L, s = 4L, unknown_opt = TRUE)
    ),
    "unknown names in control"
  )
})
