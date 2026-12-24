#ifndef SIMP_HARMONIC_H
#define SIMP_HARMONIC_H

#include "scheme.h"
#include <Eigen/Dense>
#include <limits>
#include <algorithm>
#include <cmath>
#include <vector>

namespace simp {

// One-step propagation matrix of a splitting scheme on the unit harmonic
// oscillator H = (q^2 + p^2) / 2, at dimensionless step nu = omega * eps. The
// scheme's elementary flows become shears on (q, p): a kick with weight c sends
// p -= (c * nu) q, a drift with weight c sends q += (c * nu) p. Every separable
// quadratic system diagonalizes into independent oscillators, so this 2x2 map
// at nu = omega_k * eps characterizes the scheme's action on mode k exactly.
inline Eigen::Matrix2d harmonic_map(const Scheme& s, double nu) {
  Eigen::Matrix2d M = Eigen::Matrix2d::Identity();
  for (const auto& op : s.ops) {
    Eigen::Matrix2d F = Eigen::Matrix2d::Identity();
    if (op.first == Op::Kick) {
      F(1, 0) = -op.second * nu;  // p -= c nu q
    } else {
      F(0, 1) = op.second * nu;   // q += c nu p
    }
    M = F * M;
  }
  return M;
}

// True iff the scheme is linearly stable at nu, i.e. the harmonic map is
// elliptic (|trace| < 2), so the modified energy stays bounded rather than
// growing geometrically.
inline bool harmonic_stable(const Scheme& s, double nu) {
  return std::abs(harmonic_map(s, nu).trace()) < 2.0;
}

// Relative amplitude of the energy oscillation the scheme induces on the unit
// harmonic oscillator at dimensionless step nu, in [0, 1). An elliptic
// symplectic map preserves a modified energy whose level sets are ellipses; the
// true energy H = (q^2 + p^2) / 2 therefore oscillates as the state traverses
// one, between the ellipse's minor and major extents. With lambda_min,
// lambda_max the eigenvalues of the invariant form, H_max / H_min =
// lambda_max / lambda_min, so the peak-to-peak relative swing is
// (lambda_max - lambda_min) / (lambda_max + lambda_min): zero for the exact
// rotation, rising to one at the stability boundary. This is the quantity the
// minimum-error and step-adapted coefficients minimize. Returns +inf when the
// scheme is unstable at nu.
inline double harmonic_energy_error(const Scheme& s, double nu) {
  const Eigen::Matrix2d M = harmonic_map(s, nu);
  if (!(std::abs(M.trace()) < 2.0)) {
    return std::numeric_limits<double>::infinity();
  }
  // Invariant quadratic form of a symplectic 2x2 map M = [[a, b], [c, d]]:
  // S = [[-c, (a - d) / 2], [(a - d) / 2, b]] satisfies M' S M = S.
  const double a = M(0, 0), b = M(0, 1), c = M(1, 0), d = M(1, 1);
  Eigen::Matrix2d S;
  S << -c, 0.5 * (a - d), 0.5 * (a - d), b;
  Eigen::SelfAdjointEigenSolver<Eigen::Matrix2d> es(S);
  double l0 = es.eigenvalues()(0), l1 = es.eigenvalues()(1);
  if (l0 + l1 < 0.0) { l0 = -l0; l1 = -l1; }  // orient to the PD representative
  const double lo = std::min(l0, l1), hi = std::max(l0, l1);
  if (!(lo > 0.0)) return std::numeric_limits<double>::infinity();
  return (hi - lo) / (hi + lo);
}

// Coefficients, ascending in z = nu^2, of the scheme's stability polynomial
// p(z) = trace(harmonic_map(s, nu)) / 2. Each elementary flow is a shear linear
// in nu, so the entries of the map are polynomials in nu and the trace of a
// consistent splitting is even in nu; p(0) = 1. The scheme is linearly stable
// at nu exactly where |p(nu^2)| < 1.
inline std::vector<double> stability_polynomial(const Scheme& s) {
  // m[r][c] holds the (r, c) entry of the map as coefficients ascending in nu.
  const std::size_t len = s.ops.size() + 1;
  std::vector<double> m[2][2];
  for (int r = 0; r < 2; ++r) {
    for (int c = 0; c < 2; ++c) m[r][c].assign(len, 0.0);
  }
  m[0][0][0] = 1.0;
  m[1][1][0] = 1.0;
  for (const auto& op : s.ops) {
    // A kick adds -(c nu) * row 0 to row 1; a drift adds (c nu) * row 1 to
    // row 0.
    const int dst = (op.first == Op::Kick) ? 1 : 0;
    const double w = (op.first == Op::Kick) ? -op.second : op.second;
    for (int c = 0; c < 2; ++c) {
      for (std::size_t k = len - 1; k >= 1; --k) {
        m[dst][c][k] += w * m[1 - dst][c][k - 1];
      }
    }
  }
  std::vector<double> p;
  for (std::size_t k = 0; k < len; k += 2) {
    p.push_back(0.5 * (m[0][0][k] + m[1][1][k]));
  }
  return p;
}

// Value of the polynomial with the given ascending coefficients at x, and the
// same sum taken over absolute values, which bounds the rounding error of the
// value up to a factor of machine epsilon.
inline void poly_eval(const std::vector<double>& coef, double x, double& value,
                      double& magnitude) {
  value = 0.0;
  magnitude = 0.0;
  for (std::size_t k = coef.size(); k-- > 0;) {
    value = value * x + coef[k];
    magnitude = magnitude * std::abs(x) + std::abs(coef[k]);
  }
}

// Real roots in (lo, hi] of the polynomial with the given ascending
// coefficients, in increasing order. The roots of the derivative, found by the
// same routine, cut the interval into pieces on which the polynomial is
// monotone; each piece holds at most one root, located by bisection. A root of
// even multiplicity shows no sign change and sits at a cut point, where it is
// recognised by the polynomial vanishing to within rounding.
inline std::vector<double> real_roots(std::vector<double> coef, double lo,
                                      double hi) {
  double scale = 0.0;
  for (double c : coef) scale = std::max(scale, std::abs(c));
  while (!coef.empty() && std::abs(coef.back()) <= 1e-14 * scale) {
    coef.pop_back();
  }
  std::vector<double> roots;
  if (coef.size() < 2) return roots;

  std::vector<double> deriv(coef.size() - 1);
  for (std::size_t k = 1; k < coef.size(); ++k) {
    deriv[k - 1] = static_cast<double>(k) * coef[k];
  }
  std::vector<double> knots = real_roots(deriv, lo, hi);
  if (knots.empty() || knots.back() < hi) knots.push_back(hi);

  auto f = [&](double x, bool& zero) {
    double value, magnitude;
    poly_eval(coef, x, value, magnitude);
    zero = std::abs(value) <= 1e-12 * magnitude;
    return value;
  };
  double x0 = lo;
  bool zero0;
  double f0 = f(x0, zero0);
  for (double x1 : knots) {
    bool zero1;
    const double f1 = f(x1, zero1);
    if (zero1) {
      roots.push_back(x1);
    } else if (!zero0 && (f0 < 0.0) != (f1 < 0.0)) {
      double a = x0, b = x1;
      for (int it = 0; it < 200 && a < b; ++it) {
        const double mid = 0.5 * (a + b);
        if (mid <= a || mid >= b) break;
        bool zero_mid;
        const double fm = f(mid, zero_mid);
        if ((fm < 0.0) == (f0 < 0.0)) a = mid; else b = mid;
      }
      roots.push_back(b);
    }
    x0 = x1; f0 = f1; zero0 = zero1;
  }
  return roots;
}

// Where a scheme's linear stability ends, and the isolated steps below that
// point at which the stability polynomial touches +-1 while the map itself is
// +-identity.
struct StabilityInterval {
  double limit;                    // first unstable nu in (0, nu_hi], else +inf
  std::vector<double> degenerate;  // nu < limit with harmonic map = +-identity
};

// The stability interval (0, limit) of a scheme, from the roots of
// p(z) = +-1 for its stability polynomial rather than from samples of nu, so an
// unstable window of any width is found. A root where the map is +-identity is
// not an instability: the motion stays bounded there, as at nu = 2 sqrt(2) for
// two leapfrog substeps, whose map is the square of a quarter-turn. Such a step
// is recorded in `degenerate` (the invariant form of harmonic_energy_error
// vanishes there) and the scan continues. limit is +inf when the scheme is
// stable on all of (0, nu_hi]; a root within rounding of nu_hi counts as inside
// the interval.
inline StabilityInterval harmonic_stability_interval(const Scheme& s,
                                                     double nu_hi = 10.0) {
  const std::vector<double> p = stability_polynomial(s);
  const double z_hi = nu_hi * nu_hi * (1.0 + 1e-12);
  // p(z) - 1 = z * q(z) since p(0) = 1, so the positive roots of p = 1 are
  // those of q.
  std::vector<double> candidates =
      real_roots(std::vector<double>(p.begin() + 1, p.end()), 0.0, z_hi);
  std::vector<double> plus = p;
  plus[0] += 1.0;
  const std::vector<double> lower = real_roots(plus, 0.0, z_hi);
  candidates.insert(candidates.end(), lower.begin(), lower.end());
  std::sort(candidates.begin(), candidates.end());

  StabilityInterval out{std::numeric_limits<double>::infinity(), {}};
  const Eigen::Matrix2d I = Eigen::Matrix2d::Identity();
  for (double z : candidates) {
    const double nu = std::sqrt(z);
    const Eigen::Matrix2d M = harmonic_map(s, nu);
    const double off_identity =
        std::min((M - I).cwiseAbs().maxCoeff(), (M + I).cwiseAbs().maxCoeff());
    if (off_identity > 1e-5) {
      out.limit = std::min(nu, nu_hi);
      break;
    }
    out.degenerate.push_back(nu);
  }
  return out;
}

// Largest dimensionless step below which the scheme stays stable: the upper end
// of the stability interval (0, nu_lim). Returns nu_hi if the scheme is stable
// on all of (0, nu_hi].
inline double harmonic_stability_limit(const Scheme& s, double nu_hi = 10.0) {
  return std::min(harmonic_stability_interval(s, nu_hi).limit, nu_hi);
}

}  // namespace simp

#endif  // SIMP_HARMONIC_H
