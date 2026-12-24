test_that("HMC recovers a correlated Gaussian target", {
  skip_on_cran()
  set.seed(20260703)

  Sigma <- matrix(c(1, 0.8, 0.8, 1), 2)
  P <- solve(Sigma)
  U <- function(q) 0.5 * as.numeric(t(q) %*% P %*% q)
  grad_U <- function(q) as.numeric(P %*% q)

  fit <- simp_hmc(U, grad_U, init = c(0, 0), n_iter = 4000, eps = 0.18,
                  n_steps = 18, integrator = "leapfrog", warmup = 1000)

  expect_gt(fit$accept_rate, 0.6)
  expect_equal(fit$n_divergent, 0L)

  m <- colMeans(fit$draws)
  expect_lt(max(abs(m)), 0.1)

  S <- stats::cov(fit$draws)
  expect_lt(max(abs(S - Sigma)), 0.15)
})

test_that("a higher-order integrator also samples the target", {
  skip_on_cran()
  set.seed(11)

  U <- function(q) 0.5 * sum(q^2)
  grad_U <- function(q) q

  fit <- simp_hmc(U, grad_U, init = c(0, 0, 0), n_iter = 3000, eps = 0.3,
                  n_steps = 8, integrator = "yoshida4", warmup = 800)

  expect_gt(fit$accept_rate, 0.7)
  expect_equal(fit$n_divergent, 0L)
  expect_lt(max(abs(colMeans(fit$draws))), 0.12)
  expect_lt(max(abs(apply(fit$draws, 2, stats::sd) - 1)), 0.15)
})

test_that("warmup, step size and step count are validated", {
  U <- function(q) 0.5 * sum(q^2)
  g <- function(q) q
  expect_error(simp_hmc(U, g, c(0, 0), n_iter = 10, eps = 0.1, n_steps = 5,
                        warmup = -3),
               "warmup must be a non-negative integer")
  expect_error(simp_hmc(U, g, c(0, 0), n_iter = 10, eps = -0.1, n_steps = 5),
               "eps must be a single positive number")
  expect_error(simp_hmc(U, g, c(0, 0), n_iter = 10, eps = 0.1, n_steps = 0),
               "n_steps must be a positive integer")
})

test_that("count arguments must be whole numbers", {
  U <- function(q) 0.5 * sum(q^2)
  g <- function(q) q
  hmc <- function(n_iter = 4, n_steps = 2, warmup = 1) {
    simp_hmc(U, g, 0, n_iter = n_iter, eps = 0.1, n_steps = n_steps,
             warmup = warmup)
  }
  expect_error(hmc(n_iter = 2.7), "n_iter must be a positive integer")
  expect_error(hmc(n_iter = c(2, 3)), "n_iter must be a positive integer")
  expect_error(hmc(n_iter = 0), "n_iter must be a positive integer")
  expect_error(hmc(n_steps = 2.7), "n_steps must be a positive integer")
  expect_error(hmc(warmup = 1.9), "warmup must be a non-negative integer")
  expect_error(hmc(warmup = -0.5), "warmup must be a non-negative integer")
  expect_equal(nrow(hmc(warmup = 0)$draws), 4L)

  step <- function(n) simp_integrate(1, 0, g, eps = 0.1, n_steps = n)
  expect_error(step(2.7), "n_steps must be a positive integer")
  expect_error(step(Inf), "n_steps must be a positive integer")
  expect_error(step(3e9), "n_steps must be a positive integer")
  expect_error(
    simp_integrate_mts(1, 0, g, g, eps = 0.1, n_steps = 2, m = 2.5),
    "m must be a positive integer")
  expect_error(
    simp_integrate_nonsep(1, 0, function(q, p) q, function(q, p) p, eps = 0.1,
                          n_steps = 2, max_iter = 10.5),
    "max_iter must be a positive integer")
  expect_error(simp_b_optimal(1, stages = 2.7), "stages must be 2 or 3")
  expect_error(simp_b_optimal(1, stages = c(2, 3)), "stages must be 2 or 3")

  # 0.3 / 0.1 is one rounding error below 3.
  expect_lt(0.3 / 0.1, 3)
  expect_identical(step(0.3 / 0.1), step(3))
})
