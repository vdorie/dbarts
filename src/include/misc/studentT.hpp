#ifndef MISC_STUDENT_T_HPP
#define MISC_STUDENT_T_HPP

#include <cmath>
#include <limits>
#include <numbers>

#include <misc/stats.h> // misc_logGamma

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
/// From nu = 15 the constant is the Stirling series' difference at x = nu/2,
///   x log1p(1/(2x)) - 1/2 - log(2 pi)/2 + S(x + 1/2) - S(x),
/// since there the two log-gammas, each near (x - 1/2) log x, cancel to a
/// constant near -1/2 - log(2 pi)/2 and their rounding grows with them; S's
/// first omitted term, 43867 / (244188 z^17), is below 1e-15 from z = 7.5.
/// Once t^2 / nu passes 1 / epsilon, log1p(t^2 / nu) is 2 log|t| - log nu,
/// which holds where t^2 overflows.
class StudentTLogDensity {
public:
  /// \p nu must be positive and finite.
  explicit StudentTLogDensity(double nu)
    : nu_(nu), halfShape_(0.5 * (nu + 1.0)) {
    if (nu < seriesThreshold) {
      constant_ = misc_logGamma(halfShape_) - misc_logGamma(0.5 * nu) -
                  0.5 * std::log(nu * std::numbers::pi);
    } else {
      double x = 0.5 * nu;
      constant_ = x * std::log1p(0.5 / x) - 0.5 -
                  0.5 * std::log(2.0 * std::numbers::pi) +
                  stirlingSeries(x + 0.5) - stirlingSeries(x);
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
  static constexpr double seriesThreshold = 15.0;

  /// lgamma(z) - [(z - 1/2) log z - z + log(2 pi)/2], through z^-15: the
  /// terms B_2k / (2k (2k - 1) z^(2k - 1)), k = 1, ..., 8, by Horner in 1/z^2.
  static double stirlingSeries(double z) {
    static constexpr double coefficients[] = {
      1.0 / 12.0,       -1.0 / 360.0, 1.0 / 1260.0, -1.0 / 1680.0,
      1.0 / 1188.0,     -691.0 / 360360.0,          1.0 / 156.0,
      -3617.0 / 122400.0};
    double inverseSq = 1.0 / (z * z);
    double sum = coefficients[7];
    for (int k = 6; k >= 0; --k) sum = coefficients[k] + inverseSq * sum;
    return sum / z;
  }

  double nu_;
  double halfShape_;
  double constant_;
};

} // namespace misc

#endif // MISC_STUDENT_T_HPP
