#ifndef MISC_STIRLING_HPP
#define MISC_STIRLING_HPP

namespace misc {

/// The least z stirlingTail serves.
inline constexpr double kStirlingFrom = 7.5;

/// lgamma(z) - [(z - 1/2) log z - z + log(2 pi)/2] at \p z of at least
/// kStirlingFrom: Stirling's series through z^-15, the terms
/// B_2k / (2k (2k - 1) z^(2k - 1)), k = 1, ..., 8, by Horner in 1/z^2. The
/// first omitted term, 43867 / (244188 z^17), is below 1e-15 there. A
/// difference of log-gammas, each near z log z, keeps its digits when that size
/// is taken out by hand and only the tails are subtracted.
inline double stirlingTail(double z) {
  constexpr double coefficients[] = {
    1.0 / 12.0,       -1.0 / 360.0, 1.0 / 1260.0, -1.0 / 1680.0,
    1.0 / 1188.0,     -691.0 / 360360.0,          1.0 / 156.0,
    -3617.0 / 122400.0};
  const double inverseSq = 1.0 / (z * z);
  double sum = coefficients[7];
  for (int k = 6; k >= 0; --k) sum = coefficients[k] + inverseSq * sum;
  return sum / z;
}

} // namespace misc

#endif // MISC_STIRLING_HPP
