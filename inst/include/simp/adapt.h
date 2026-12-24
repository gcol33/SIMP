#ifndef SIMP_ADAPT_H
#define SIMP_ADAPT_H

#include "scheme.h"
#include "harmonic.h"
#include <algorithm>
#include <limits>
#include <cmath>
#include <sstream>
#include <stdexcept>
#include <vector>

namespace simp {

// Minimize a scalar objective on [lo, hi] by golden-section search. The
// objective is treated as unimodal on the bracket, which holds for the
// band-error curves below once bracketed near their minimum.
template <typename F>
inline double golden_min(F&& f, double lo, double hi, int iters = 80) {
  const double gr = (std::sqrt(5.0) - 1.0) / 2.0;
  double c = hi - gr * (hi - lo);
  double d = lo + gr * (hi - lo);
  double fc = f(c), fd = f(d);
  for (int i = 0; i < iters; ++i) {
    if (fc < fd) {
      hi = d; d = c; fd = fc;
      c = hi - gr * (hi - lo); fc = f(c);
    } else {
      lo = c; c = d; fc = fd;
      d = lo + gr * (hi - lo); fd = f(d);
    }
  }
  return 0.5 * (lo + hi);
}

// Worst-case harmonic energy error of a scheme over the step band (0, nu_max].
// A separable quadratic target excites modes at nu_k = omega_k * eps spanning
// this band, so the band maximum is the quantity a single fixed coefficient
// must hold down across the whole spectrum. It is +inf unless the scheme is
// stable on the whole band, which is decided from the stability polynomial and
// so does not depend on where samples fall. For a stable scheme the error is a
// smooth function of nu: it is sampled on n_grid points and each sampled local
// maximum is refined by golden-section search. Samples next to a degenerate
// step, where the error has a removable singularity, are left out; the
// supremum of a continuous function does not change by that.
inline double band_error(const Scheme& s, double nu_max, int n_grid = 64) {
  const StabilityInterval st = harmonic_stability_interval(s, nu_max);
  if (std::isfinite(st.limit)) return std::numeric_limits<double>::infinity();
  const double clear = 1e-6 * nu_max;
  auto near_degenerate = [&](double lo, double hi) {
    for (double nu : st.degenerate) {
      if (nu >= lo - clear && nu <= hi + clear) return true;
    }
    return false;
  };
  std::vector<double> nus, errs;
  for (int i = 1; i <= n_grid; ++i) {
    const double nu = nu_max * static_cast<double>(i) / n_grid;
    if (near_degenerate(nu, nu)) continue;
    nus.push_back(nu);
    errs.push_back(harmonic_energy_error(s, nu));
  }
  double worst = 0.0;
  for (double e : errs) worst = std::max(worst, e);
  for (std::size_t i = 1; i + 1 < errs.size(); ++i) {
    if (errs[i] < errs[i - 1] || errs[i] < errs[i + 1]) continue;
    if (near_degenerate(nus[i - 1], nus[i + 1])) continue;
    const double nu = golden_min(
        [&](double x) { return -harmonic_energy_error(s, x); },
        nus[i - 1], nus[i + 1], 40);
    worst = std::max(worst, harmonic_energy_error(s, nu));
  }
  return worst;
}

// Largest band a k-stage scheme can be stable on: k leapfrog substeps of
// length eps / k have the longest stability interval among explicit schemes
// with k force evaluations per step, (0, 2k).
inline double stage_stability_limit(int stages) { return 2.0 * stages; }

// Free weights of a multistage scheme tuned to a band, with the band error they
// reach. `a` is the drift weight (fixed at 1/2 for two stages). The error is
// +inf, and the weights meaningless, when no member of the family is stable on
// the whole band.
struct BandOptimum {
  double b;
  double a;
  double error;
  bool stable() const { return std::isfinite(error); }
};

// Throws when a band admits no stable member of the k-stage family, which is
// the case exactly when nu_max reaches the family's stability limit.
inline void require_stable(const BandOptimum& opt, int stages, double nu_max) {
  if (opt.stable()) return;
  std::ostringstream msg;
  msg << "no " << stages << "-stage scheme is stable on the whole band "
      << "(0, nu_max] for nu_max = " << nu_max << "; nu_max must be below "
      << stage_stability_limit(stages) << ", so use a smaller step size";
  throw std::domain_error(msg.str());
}

// The two-stage kick weight b that minimizes the worst-case harmonic energy
// error over the band (0, nu_max]. nu_max is the largest dimensionless step in
// play, omega_max * eps, where omega_max is the highest target frequency (the
// square root of the largest Hessian eigenvalue after mass scaling). Feeding an
// adapted mass spectrum in this way yields the minimum-error integrator for the
// problem at hand rather than a fixed compromise. Solved by a coarse grid to
// bracket the optimum, then golden-section refinement. For nu_max between
// 2 sqrt(2) and 4 every b other than 1/4 has an unstable window inside the
// band, so the minimizer is the isolated point b = 1/4 (two leapfrog
// substeps); it is offered explicitly, and a refinement is kept only when it
// lowers the error.
inline BandOptimum two_stage_optimum(double nu_max) {
  BandOptimum best{0.25, 0.5, std::numeric_limits<double>::infinity()};
  auto err = [&](double b) { return band_error(two_stage(b), nu_max); };
  auto offer = [&](double b) {
    const double e = err(b);
    if (e < best.error) { best.b = b; best.error = e; }
  };
  offer(0.25);
  const int G = 64;
  for (int i = 1; i < G; ++i) offer(0.5 * i / G);
  const double step = 0.5 / G;
  const double lo = std::max(1e-4, best.b - step);
  const double hi = std::min(0.5 - 1e-4, best.b + step);
  offer(golden_min(err, lo, hi));
  return best;
}

inline double two_stage_optimal_b(double nu_max) {
  const BandOptimum opt = two_stage_optimum(nu_max);
  require_stable(opt, 2, nu_max);
  return opt.b;
}

// The step-adapted two-stage scheme for a band of dimensionless steps up to
// nu_max.
inline Scheme two_stage_adaptive(double nu_max) {
  return two_stage(two_stage_optimal_b(nu_max), "adaptive2");
}

// The (b, a) that minimize the worst-case harmonic energy error over
// (0, nu_max] for the three-stage family. The extra free weight lets the
// three-stage member hold a small error over a wider band than the two-stage
// one, at the cost of a third gradient per step. A coarse 2-D grid brackets the
// optimum; a few coordinate golden-section sweeps refine it. The band error is
// not unimodal over the whole weight range (it is infinite wherever the scheme
// is unstable on the band), so a sweep's result is kept only when it lowers
// the error. Three leapfrog substeps, (b, a) = (1/6, 1/3), are offered
// explicitly: they are stable on every band below the family's limit, where
// the stable weights around them shrink to that single point.
inline BandOptimum three_stage_optimum(double nu_max) {
  BandOptimum best{1.0 / 6.0, 1.0 / 3.0,
                   std::numeric_limits<double>::infinity()};
  auto err = [&](double b, double a) {
    return band_error(three_stage(b, a), nu_max);
  };
  auto offer = [&](double b, double a) {
    const double e = err(b, a);
    if (e < best.error) { best.b = b; best.a = a; best.error = e; }
  };
  offer(1.0 / 6.0, 1.0 / 3.0);
  const int G = 24;
  for (int i = 1; i < G; ++i) {
    for (int j = 1; j < G; ++j) offer(0.5 * i / G, 0.5 * j / G);
  }
  for (int sweep = 0; sweep < 3; ++sweep) {
    const double a_fixed = best.a;
    offer(golden_min([&](double b) { return err(b, a_fixed); },
                     1e-4, 0.5 - 1e-4),
          a_fixed);
    const double b_fixed = best.b;
    offer(b_fixed,
          golden_min([&](double a) { return err(b_fixed, a); },
                     1e-4, 0.5 - 1e-4));
  }
  return best;
}

inline void three_stage_optimal(double nu_max, double& b_out, double& a_out) {
  const BandOptimum opt = three_stage_optimum(nu_max);
  require_stable(opt, 3, nu_max);
  b_out = opt.b;
  a_out = opt.a;
}

// The step-adapted three-stage scheme for a band of dimensionless steps up to
// nu_max.
inline Scheme three_stage_adaptive(double nu_max) {
  double b = 0.25, a = 0.25;
  three_stage_optimal(nu_max, b, a);
  return three_stage(b, a, "adaptive3");
}

}  // namespace simp

#endif  // SIMP_ADAPT_H
