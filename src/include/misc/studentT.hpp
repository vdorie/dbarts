#ifndef MISC_STUDENT_T_HPP
#define MISC_STUDENT_T_HPP

#include <cmath>
#include <limits>
#include <numbers>

#include <misc/stats.h> // misc_logGamma
#include <misc/stirling.hpp>

namespace misc {

/// The standard Student-t log density at \p nu degrees of freedom,
///   log dt(t, nu) = C(nu) - (nu + 1)/2 log1p(t^2 / nu),
///   C(nu) = lgamma((nu + 1)/2) - lgamma(nu/2) - log(nu pi)/2,
/// with the constant taken once and each row one log1p. It stands in for R's
/// dt, which chains on worker threads cannot call: R's stirlerr takes the C
/// library's lgamma, writing the process-wide signgam, at a non-integer nu up
/// to about 10.5. It agrees with R's dt to a relative 1e-14 over nu in
/// [1e-6, 1e10] and t across both tails, bounds tests/cpp pins.
///
/// From x = nu/2 = kStirlingFrom the constant is
///   x log1p(1/(2x)) - 1/2 - log(2 pi)/2 + S(x + 1/2) - S(x),
/// S = stirlingTail, since there the two log-gammas, each near
/// (x - 1/2) log x, cancel to a constant near -1/2 - log(2 pi)/2 and their
/// rounding grows with them. Once t^2 / nu passes 1 / epsilon,
/// log1p(t^2 / nu) is 2 log|t| - log nu, which holds where t^2 overflows.
class StudentTLogDensity {
public:
  /// \p nu must be positive and finite.
  explicit StudentTLogDensity(double nu)
    : nu_(nu), halfShape_(0.5 * (nu + 1.0)) {
    if (nu < 2.0 * kStirlingFrom) {
      constant_ = misc_logGamma(halfShape_) - misc_logGamma(0.5 * nu) -
                  0.5 * std::log(nu * std::numbers::pi);
    } else {
      double x = 0.5 * nu;
      constant_ = x * std::log1p(0.5 / x) - 0.5 -
                  0.5 * std::log(2.0 * std::numbers::pi) +
                  stirlingTail(x + 0.5) - stirlingTail(x);
    }
  }

  /// log dt(\p t, nu).
  double operator()(double t) const {
    double ratio = t * t / nu_;
    double logTerm = ratio > 1.0 / std::numeric_limits<double>::epsilon()
                       ? 2.0 * std::log(std::fabs(t)) - std::log(nu_)
                       : std::log1p(ratio);
    return constant_ - halfShape_ * logTerm;
  }

private:
  double nu_;
  double halfShape_;
  double constant_;
};

} // namespace misc

#endif // MISC_STUDENT_T_HPP
