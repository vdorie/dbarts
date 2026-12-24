// The construction of the text (D1 to D6, C1 to C3), written from the text.
// Uniforms come from src(), in (0,1). Counts of tries are kept.
#pragma once
#include <cmath>
#include <cstdint>
#include <quadmath.h>
extern "C" double Rf_qnorm5(double, double, double, int, int);
extern "C" double dbarts_pnorm5(double, double, double, int, int);
struct Mut { int rate = 0, noReject = 0, samePiece = 0, freshSeries = 0; };
struct Counts { uint64_t outer = 0, inner = 0, tail = 0, formedP = 0, series = 0; };
inline double pexact(double z) {
  double t = 0.64, K = M_PI * M_PI / 8 + z * z / 2, lm = std::log(K) + K * t;
  double h = 4 / M_PI * (std::exp(lm - z + dbarts_pnorm5(1.25 * (t * z - 1), 0, 1, 1, 1)) +
                         std::exp(lm + z + dbarts_pnorm5(-1.25 * (t * z + 1), 0, 1, 1, 1)));
  return 1 / (1 + h);
}
inline double ptilde(double z) {
  static const double c[9] = {0.089383451025642824, -0.17156478980686871, 0.16060384545229592, -0.096965896397964213, 0.041932728627999356, -0.013568221274101958, 0.0032359123543702906, -0.00044821774410918881, -5.6800676937884823e-06};
  double x = z * z / 8 - 1, r = c[8];
  for (int j = 7; j >= 0; --j) r = r * x + c[j];
  return r;
}
inline bool choose(double u, double z, Counts& k) {        // C1
  if (z < 4) { double q = ptilde(z); if (std::fabs(u - q) > 1e-6) return u < q; }
  else if (u > 0.0127) return false;
  ++k.formedP;
  return u < pexact(z);
}
inline bool below(double u, double v) {                    // C2
  if (u <= 1 - v - 1e-12) return true;
  if (u > 1 - v + v * v / 2 + 1e-12) return false;
  return u <= std::exp(-v);
}
inline double coef(int n, double x) {
  double m = n + 0.5;
  return x <= 0.64 ? M_PI * m * std::pow(2 / (M_PI * x), 1.5) * std::exp(-2 * m * m / x)
                   : M_PI * m * std::exp(-m * m * M_PI * M_PI * x / 2);
}
template <class S> inline bool accept(double u, double x, S& src, Counts& k, const Mut& m) { // C3
  if (u <= 0.99) return true;
  ++k.series;
  if (m.noReject) return true;
  if (m.freshSeries) u = src();
  double s = coef(0, x), y = u * s;
  for (int n = 1;; ++n) {
    if (n & 1) { s -= coef(n, x); if (y <= s) return true; }
    else { s += coef(n, x); if (y > s) return false; }
  }
}
template <class S> inline double normal(S& src) {          // F4
  double k1 = std::floor(134217728.0 * src());
  double p = (k1 + src()) / 134217728.0;
  return Rf_qnorm5(p, 0, 1, 1, 0);
}
template <class S> inline double headSmall(double z, S& src, Counts& k, const Mut& m) { // D4
  const double lam = 1.8042472;
  for (;;) {
    ++k.inner;
    double n = 1.25 + -std::log(src()) / (m.rate ? 1.80 : lam);
    double x = 1 / (n * n), v = 0.5 * ((n - lam) * (n - lam) + z * z * x);
    if (below(src(), v)) return x;
  }
}
template <class S> inline double headLarge(double z, S& src, Counts& k) { // D5
  double mu = 1 / z;
  for (;;) {
    ++k.inner;
    double y = normal(src); y *= y;
    double my = mu * y;
    double x = mu + 0.5 * mu * my - 0.5 * mu * std::sqrt(4 * my + my * my);
    if (src() > mu / (mu + x)) x = mu * mu / x;
    if (x > 0 && x <= 0.64) return x;
  }
}
template <class S> inline double draw4(double psi, S& src, Counts& k, const Mut& m = Mut()) { // 4 omega
  if (!std::isfinite(psi)) return NAN;
  if (std::fabs(psi) > 1e154) return 2 / std::fabs(psi);
  double z = std::fabs(psi) / 2, K = M_PI * M_PI / 8 + z * z / 2;
  bool tail = false, have = false;
  for (;;) {
    ++k.outer;
    if (!have || !m.samePiece) { tail = choose(src(), z, k); have = true; }
    k.tail += tail;
    double x = tail ? 0.64 + -std::log(src()) / K : z < 1.5625 ? headSmall(z, src, k, m) : headLarge(z, src, k);
    if (accept(src(), x, src, k, m)) return x;
  }
}
struct Xo { // xoshiro256++ (Blackman and Vigna), seeded by splitmix64
  uint64_t s[4];
  explicit Xo(uint64_t seed) { for (auto& w : s) { seed += 0x9e3779b97f4a7c15ULL; uint64_t q = seed; q = (q ^ (q >> 30)) * 0xbf58476d1ce4e5b9ULL; q = (q ^ (q >> 27)) * 0x94d049bb133111ebULL; w = q ^ (q >> 31); } }
  static uint64_t rot(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
  uint64_t next() { uint64_t r = rot(s[0] + s[3], 23) + s[0], t = s[1] << 17; s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3]; s[2] ^= t; s[3] = rot(s[3], 45); return r; }
  double operator()() { return ((next() >> 12) + 0.5) * 0x1p-52; }
};
