# Exact harmonic energy-error metric and the step-adapted minimum-error schemes.

# Worst-case relative energy error of a scheme over (0, nu_max]: infinite when
# the stability interval ends inside the band, else the largest sampled error.
# A sample that lands on a step where the map is +-identity has no defined
# error and is dropped.
band_error <- function(ops, nu_max, n = 2000) {
  if (stability_limit(ops, 2 * nu_max) <= nu_max) {
    return(Inf)
  }
  nu <- nu_max * seq_len(n) / n
  e <- vapply(nu, function(x) SIMP:::simp_harmonic_error_cpp(ops$kind, ops$coef, x),
              numeric(1))
  max(e[is.finite(e)])
}

stability_limit <- function(ops, nu_hi = 10) {
  SIMP:::simp_stability_limit_cpp(ops$kind, ops$coef, nu_hi)
}

two_stage <- function(b) {
  list(kind = c(1L, 0L, 1L, 0L, 1L), coef = c(b, 0.5, 1 - 2 * b, 0.5, b))
}

three_stage <- function(b, a) {
  list(kind = c(1L, 0L, 1L, 0L, 1L, 0L, 1L),
       coef = c(b, a, 0.5 - b, 1 - 2 * a, 0.5 - b, a, b))
}

test_that("leapfrog's harmonic stability limit is nu = 2", {
  lf <- SIMP:::simp_scheme_ops_cpp("leapfrog")
  expect_equal(SIMP:::simp_stability_limit_cpp(lf$kind, lf$coef, 10), 2,
               tolerance = 1e-6)
})

test_that("energy error vanishes as the step shrinks and grows near the cliff", {
  lf <- SIMP:::simp_scheme_ops_cpp("leapfrog")
  expect_lt(SIMP:::simp_harmonic_error_cpp(lf$kind, lf$coef, 0.05), 1e-2)
  expect_gt(SIMP:::simp_harmonic_error_cpp(lf$kind, lf$coef, 1.9),
            SIMP:::simp_harmonic_error_cpp(lf$kind, lf$coef, 1.0))
  expect_true(is.infinite(
    SIMP:::simp_harmonic_error_cpp(lf$kind, lf$coef, 2.5)))  # beyond stability
})

test_that("minerror2 beats leapfrog on the harmonic energy error", {
  lf <- SIMP:::simp_scheme_ops_cpp("leapfrog")
  me <- SIMP:::simp_scheme_ops_cpp("minerror2")
  # Match per-gradient cost: leapfrog at half the step is one gradient/step like
  # minerror2 is two/step, so compare minerror2(nu) with leapfrog(nu/2).
  for (nu in c(0.5, 1.0, 1.5)) {
    e_me <- SIMP:::simp_harmonic_error_cpp(me$kind, me$coef, nu)
    e_lf <- SIMP:::simp_harmonic_error_cpp(lf$kind, lf$coef, nu / 2)
    expect_lt(e_me, e_lf)
  }
})

test_that("the adaptive coefficient minimizes the band error it targets", {
  nu_max <- 1.4
  b <- simp_b_optimal(nu_max, stages = 2)
  expect_true(b > 0 && b < 0.5)

  ad <- SIMP:::simp_adaptive_ops_cpp(nu_max, 2L)
  me <- SIMP:::simp_scheme_ops_cpp("minerror2")
  lf <- SIMP:::simp_scheme_ops_cpp("leapfrog")

  # Tuned to this band, adaptive2 is no worse than the fixed minerror2 and both
  # beat leapfrog there.
  expect_lte(band_error(ad, nu_max), band_error(me, nu_max) + 1e-8)
  expect_lt(band_error(ad, nu_max), band_error(lf, nu_max))
})

test_that("adaptive3 holds a small error over a wider band than adaptive2", {
  nu_max <- 2.5  # a demanding band where two stages struggle
  ad2 <- SIMP:::simp_adaptive_ops_cpp(nu_max, 2L)
  ad3 <- SIMP:::simp_adaptive_ops_cpp(nu_max, 3L)
  expect_lt(band_error(ad3, nu_max), band_error(ad2, nu_max))

  co <- simp_b_optimal(nu_max, stages = 3)
  expect_length(co, 2)
  expect_true(all(co > 0 & co < 0.5))
})

test_that("adaptive integrators run through simp_integrate and simp_hmc", {
  grad_U <- function(q) q
  out <- simp_integrate(c(1, 0), c(0, 1), grad_U, eps = 0.4, n_steps = 30,
                        integrator = "adaptive2", nu_max = 1.2)
  expect_length(out$q, 2)

  Sigma <- matrix(c(1, 0.6, 0.6, 1), 2)
  P <- solve(Sigma)
  U <- function(q) 0.5 * as.numeric(t(q) %*% P %*% q)
  gU <- function(q) as.numeric(P %*% q)
  set.seed(1)
  fit <- simp_hmc(U, gU, init = c(0, 0), n_iter = 300, eps = 0.3, n_steps = 15,
                  integrator = "adaptive2", nu_max = 1.5, warmup = 150)
  expect_gt(fit$accept_rate, 0.6)
  expect_lt(max(abs(colMeans(fit$draws))), 0.4)
})

test_that("adaptive integrators require nu_max", {
  grad_U <- function(q) q
  expect_error(
    simp_integrate(1, 0, grad_U, eps = 0.1, n_steps = 1, integrator = "adaptive2"),
    "nu_max must be supplied")
})

test_that("the three-stage refinement never ends above its bracketing grid", {
  G <- 24
  w <- 0.5 * seq_len(G - 1) / G
  for (nu_max in c(1.5, 3.5, 4.5)) {
    grid_best <- min(vapply(w, function(b) {
      min(vapply(w, function(a) band_error(three_stage(b, a), nu_max),
                 numeric(1)))
    }, numeric(1)))
    expect_true(is.finite(grid_best))
    co <- simp_b_optimal(nu_max, stages = 3)
    expect_lte(band_error(three_stage(co[1], co[2]), nu_max),
               grid_best * (1 + 1e-6))
  }
})

test_that("the stability limit sees an unstable window narrower than any scan", {
  # A two-stage scheme with b off 1/4 is unstable in a window around
  # nu = 1 / sqrt(b (1 - 2b)), close to 2 sqrt(2); for b = 0.2502 it is about
  # 0.003 wide.
  b <- 0.2502
  inside <- 1 / sqrt(b * (1 - 2 * b))
  expect_true(is.infinite(
    SIMP:::simp_harmonic_error_cpp(two_stage(b)$kind, two_stage(b)$coef, inside)))
  expect_lt(stability_limit(two_stage(b)), inside)
  expect_gt(stability_limit(two_stage(b)), 2.82)
})

test_that("k leapfrog substeps are stable up to nu = 2k", {
  # Their stability polynomial touches -1 or +1 inside the interval, at steps
  # where the map is +-identity; those are not instabilities.
  expect_equal(stability_limit(two_stage(1 / 4)), 4, tolerance = 1e-8)
  expect_equal(stability_limit(three_stage(1 / 6, 1 / 3)), 6, tolerance = 1e-8)
})

test_that("adapted coefficients are stable on the whole band", {
  for (nu_max in c(1, 2.5, 2.8, 3, 3.5, 3.9)) {
    b <- simp_b_optimal(nu_max, stages = 2)
    expect_gt(stability_limit(two_stage(b)), nu_max)
  }
  for (nu_max in c(1, 2.5, 3, 4, 4.5, 5.5)) {
    co <- simp_b_optimal(nu_max, stages = 3)
    expect_gt(stability_limit(three_stage(co[1], co[2])), nu_max)
  }
  # Past 2 sqrt(2) only two leapfrog substeps keep a two-stage scheme stable.
  expect_equal(simp_b_optimal(3.5, stages = 2), 0.25)
})

test_that("a band no scheme is stable on is an error", {
  expect_error(simp_b_optimal(4, stages = 2), "nu_max must be below 4")
  expect_error(simp_b_optimal(4.5, stages = 2), "no 2-stage scheme is stable")
  expect_error(simp_b_optimal(6, stages = 3), "nu_max must be below 6")
  expect_error(simp_b_optimal(8, stages = 3), "no 3-stage scheme is stable")
  grad_U <- function(q) q
  expect_error(
    simp_integrate(1, 0, grad_U, eps = 0.1, n_steps = 1,
                   integrator = "adaptive2", nu_max = 4.5),
    "no 2-stage scheme is stable")
  expect_error(
    simp_hmc(function(q) 0.5 * sum(q^2), grad_U, init = 0, n_iter = 5,
             eps = 0.1, n_steps = 2, integrator = "adaptive3", nu_max = 6),
    "no 3-stage scheme is stable")
})
