#ifndef BARTCORE_PGDENSITY_HPP
#define BARTCORE_PGDENSITY_HPP

// Certified log densities of a Polya-Gamma variable PG(b, psi) (the target f)
// and of the proposal q that approximates it (K gammas Ga(b, r_k) plus one
// Ga(alpha, beta) for the remainder), and one row's independence
// Metropolis-Hastings step between them with a decision taken only when the
// enclosures certify it.
//
// Every density is the trapezoid sum on a parabolic contour through the
// saddle point, z = rho + i y in the variable whose square moves the Laplace
// argument, t = t0 + 2 (z^2 - rho^2):
//
//   p(x) = (2 / pi) exp(x t0) L(t0) S,   S = int Re G(y) dy,
//   G(y) = exp(2 x Delta + log(L(t) / L(t0))) (rho + i y),
//   Delta = z^2 - rho^2 = -y^2 + 2 i rho y.
//
// The sum's error is bounded a priori: discretization from two edge lines
// Re z = rho -+ a (their integrals of |G| bounded by cells), truncation by a
// monotone tail. Rounding is carried in midpoint-radius ball arithmetic in
// binary64: every operation's rounding is charged, library functions are
// assumed to return results within kLibRelErr relative error, and every
// radius is computed with its own rounding covered (up()). The lead
// x t0 + log L(t0) is formed in double-double (ddouble.hpp). A log density is
// returned as an Enclosure, the true value within [mid - rad, mid + rad]; a
// non-finite midpoint or radius means undecided.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

#include <external/random.h>

#include "ddouble.hpp"

namespace bartcore {

/// The component tests' access to engine state no production path reads.
struct TestPeer;

namespace pgdensity {

namespace dd = ddouble;

/// Unit roundoff of binary64.
inline constexpr double kU = 0x1p-53;
/// u_L, two ulps, and the assumption (A2s) on the math library: exp,
/// expm1, log, log1p, sinh, cosh, tanh and atan2 stay within u_L relative;
/// sin and cos within u_L absolutely on |x| <= kTrigLimit; sin on |x| <= 1/2
/// and cos and tan on [0, pi/2 - 2^-15] within u_L relative.
inline constexpr double kLibRelErr = 0x1p-51;
/// The largest |x| at which sin and cos are called. Past it the bounds use only
/// |sin x|, |cos x| <= 1, because a library may reduce its argument with a pi of
/// fixed precision, so that its error grows with |x|: the x87 instructions, which
/// mingw-w64 calls on x86, keep 66 bits, an error of up to 2^-69.3 |x|, past u_L
/// from |x| about 2^18.
inline constexpr double kTrigLimit = 0x1p16;
inline constexpr double kPi = 0x1.921fb54442d18p+1;
inline constexpr double kPiSquared = 0x1.3bd3cc9be45dep+3;
inline constexpr double kLog2 = 0x1.62e42fefa39efp-1;
/// log(2 / pi) rounded to a double (error below 2^-55).
inline constexpr double kLogTwoOverPi = -0x1.ce6bb25aa1316p-2;
inline constexpr double kInf = std::numeric_limits<double>::infinity();
inline constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();

// The second-order forms' tables, generated at 250 digits; regenerate rather than edit.
/// Q_k = sum_{j >= 2} (pi^2 (j - 1/2)^2)^-k, k = 1..64 (index 0 unused), each the double
/// nearest.
inline constexpr double kQ[65] = {
    0.0, 0x1.83f427774e381p-4, 0x1.3c0213e32c573p-9, 0x1.940c19cfeb8e5p-14,
    0x1.18f750f3681abp-18, 0x1.90295f68011dep-23, 0x1.1f27fa6346f4dp-27, 0x1.9d34e93057e6fp-32,
    0x1.299127573122bp-36, 0x1.acb84a3b48732p-41, 0x1.34e00cc683aa8p-45, 0x1.bd1522244f874p-50,
    0x1.40ae99b05ea3cp-54, 0x1.ce1afa3218c1ep-59, 0x1.4cf30d8cc9346p-63, 0x1.dfc8b811b6940p-68,
    0x1.59aff55a14072p-72, 0x1.f223c4183b8b7p-77, 0x1.66e9a964ff1d6p-81, 0x1.02994e563f036p-85,
    0x1.74a4e6e4ee993p-90, 0x1.0c7e0f09fb3e1p-94, 0x1.82e6a1555b07ap-99, 0x1.16c3b5ebe180dp-103,
    0x1.91b3fdbe073b7p-108, 0x1.216df7fc34aa1p-112, 0x1.a11253ae4565cp-117, 0x1.2c80ae934d343p-121,
    0x1.b1072f0c5f0a7p-126, 0x1.37ffd8bd63e76p-130, 0x1.c1985211f7b3cp-135, 0x1.43ef9caabc545p-139,
    0x1.d2cbb75f8d871p-144, 0x1.5054492ed8a77p-148, 0x1.e4a79424cdc4ap-153, 0x1.5d32574e77620p-157,
    0x1.f7325a5e1bde1p-162, 0x1.6a8e6bdccf774p-166, 0x1.05395d9406066p-170, 0x1.786d59289c483p-175,
    0x1.0f37d494d3352p-179, 0x1.86d420b993d93p-184, 0x1.19982d8b28b5fp-188, 0x1.95c7f51ee7f41p-193,
    0x1.245e272425b1bp-197, 0x1.a54e3bcf791fbp-202, 0x1.2f8da4ba51c53p-206, 0x1.b56c8f1c68ba6p-211,
    0x1.3b2aafbcd62b0p-215, 0x1.c628c036be26fp-220, 0x1.47397924752d5p-224, 0x1.d788d948d9dc8p-229,
    0x1.53be5af6c67aep-233, 0x1.e9931fa47851cp-238, 0x1.60bdd9d8441f9p-242, 0x1.fc4e16060e257p-247,
    0x1.6e3ca6adb93a5p-251, 0x1.07e03f77274e1p-255, 0x1.7c3fa04da917dp-260, 0x1.11f8af895ac4fp-264,
    0x1.8acbd5424b1aap-269, 0x1.1c73fff2fb06fp-273, 0x1.99e6859cbdd92p-278, 0x1.2755f91c9c123p-282,
    0x1.a99524da1a0c1p-287,
};
/// Q_k, k = 1..35 (index 0 unused), each the double-double nearest.
inline constexpr dd::DD kQdd[36] = {
    {0.0, 0.0}, {0x1.83f427774e381p-4, 0x1.2548c7c95d1eap-59},
    {0x1.3c0213e32c573p-9, 0x1.da45e62af298cp-63}, {0x1.940c19cfeb8e5p-14, -0x1.1148f16014e42p-69},
    {0x1.18f750f3681abp-18, 0x1.2e7fa5bce96c4p-72}, {0x1.90295f68011dep-23, 0x1.f125d2da6cfe0p-77},
    {0x1.1f27fa6346f4dp-27, 0x1.34d0e37f70452p-81}, {0x1.9d34e93057e6fp-32, -0x1.6ff7cd5f10601p-88},
    {0x1.299127573122bp-36, 0x1.c6b5d83560006p-90}, {0x1.acb84a3b48732p-41, -0x1.fa346e1ea4ca5p-95},
    {0x1.34e00cc683aa8p-45, -0x1.f8fbd0be74c38p-100}, {0x1.bd1522244f874p-50, 0x1.1128e8ed2baf2p-106},
    {0x1.40ae99b05ea3cp-54, -0x1.83ab1e8518a92p-108}, {0x1.ce1afa3218c1ep-59, 0x1.b297a8f13ad2cp-114},
    {0x1.4cf30d8cc9346p-63, 0x1.e8c9193cde8e9p-118}, {0x1.dfc8b811b6940p-68, -0x1.761a3b6c2ad7bp-125},
    {0x1.59aff55a14072p-72, -0x1.cae8d28e64660p-128}, {0x1.f223c4183b8b7p-77, 0x1.d49b7a0f7be1cp-131},
    {0x1.66e9a964ff1d6p-81, -0x1.3140248497b7ep-135}, {0x1.02994e563f036p-85, 0x1.f92ab7b970f03p-139},
    {0x1.74a4e6e4ee993p-90, -0x1.44a34f151bc46p-145}, {0x1.0c7e0f09fb3e1p-94, -0x1.53f984c0ab484p-150},
    {0x1.82e6a1555b07ap-99, 0x1.9721af807b989p-153}, {0x1.16c3b5ebe180dp-103, -0x1.edfdffb0ca309p-160},
    {0x1.91b3fdbe073b7p-108, -0x1.eb22a130f0733p-163}, {0x1.216df7fc34aa1p-112, 0x1.a50a212fe95b5p-167},
    {0x1.a11253ae4565cp-117, -0x1.927b0876db241p-171}, {0x1.2c80ae934d343p-121, 0x1.ab9494f3cb4dbp-178},
    {0x1.b1072f0c5f0a7p-126, 0x1.95779e5380878p-181}, {0x1.37ffd8bd63e76p-130, -0x1.75439375e0391p-185},
    {0x1.c1985211f7b3cp-135, -0x1.a6cef957b344dp-189}, {0x1.43ef9caabc545p-139, 0x1.2206c570db009p-193},
    {0x1.d2cbb75f8d871p-144, 0x1.0c05e337df56ap-198}, {0x1.5054492ed8a77p-148, -0x1.70d173bbe2d22p-209},
    {0x1.e4a79424cdc4ap-153, 0x1.ee792c44ee3e8p-208}, {0x1.5d32574e77620p-157, 0x1.aba8f1ab26f62p-211},
};
/// pi^2 / 4 as a double-double (error at most 2^-105).
inline constexpr dd::DD kPiSq4dd{0x1.3bd3cc9be45dep+1, 0x1.692b71366cc04p-53};
/// The double just below 9 pi^2 / 4 = c'_2, a lower bound on it.
inline constexpr double kC2Lo = 0x1.634e462f60e9ap+4;
/// 1 / (k + 2)!, k = 0..15, each the double nearest.
inline constexpr double kInvFact2[16] = {
    0x1.0000000000000p-1, 0x1.5555555555555p-3, 0x1.5555555555555p-5, 0x1.1111111111111p-7,
    0x1.6c16c16c16c17p-10, 0x1.a01a01a01a01ap-13, 0x1.a01a01a01a01ap-16, 0x1.71de3a556c734p-19,
    0x1.27e4fb7789f5cp-22, 0x1.ae64567f544e4p-26, 0x1.1eed8eff8d898p-29, 0x1.6124613a86d09p-33,
    0x1.93974a8c07c9dp-37, 0x1.ae7f3e733b81fp-41, 0x1.ae7f3e733b81fp-45, 0x1.952c77030ad4ap-49,
};
// End of the generated tables.

/// The second-order form's polynomial runs to S_n / n for n at most 20.
inline constexpr int kSecondNMax = 20;
/// The second-order form serves nodes with |Delta| <= a_2 / 8.
inline constexpr double kSecondTheta = 0.125;
/// The second-order forms are prepared only at shapes of at least this. Below
/// it the older forms alone hold a step's floor under 2.3e-11 (about 9.5e-12
/// just below it, at |psi| 0), so the second-order forms' cost is spent only
/// at the shapes that need them.
inline constexpr double kSecondOrderMinShape = 1e5;

/// A computed radius r grown to cover the rounding of the up to about 120
/// operations that formed it and any underflow.
inline double up(double r) { return r * (1.0 + 0x1p-46) + 0x1p-1020; }

/// An enclosure of a real value: within [mid - rad, mid + rad].
struct Enclosure {
  double mid = 0.0;
  double rad = kInf;

  bool finite() const { return std::isfinite(mid) && std::isfinite(rad); }
  double lower() const { return mid - rad; }
  double upper() const { return mid + rad; }
};

/// The intersection of two enclosures of the same value. Neither being
/// finite, or the two not meeting (only possible if one is invalid), returns
/// the other or an undecided enclosure.
inline Enclosure intersect(Enclosure a, Enclosure b) {
  if (!a.finite()) return b;
  if (!b.finite()) return a;
  double lo = std::max(a.lower(), b.lower());
  double hi = std::min(a.upper(), b.upper());
  if (!(lo <= hi)) return Enclosure{};
  double mid = 0.5 * (lo + hi);
  return Enclosure{mid, up(std::max(hi - mid, mid - lo) + kU * std::fabs(mid))};
}

// ---------------------------------------------------------------------------
// Ball arithmetic. A complex ball holds the midpoint (re, im) and a disk
// radius; a real ball a midpoint and a radius.

struct CBall {
  double re;
  double im;
  double r;
};

struct RBall {
  double m;
  double r;
};

inline double l1(double re, double im) { return std::fabs(re) + std::fabs(im); }
namespace detail {
/// |re + i im| times f, the components scaled by 2^600 or 2^-600 (exactly)
/// when |re| + |im| is below 2^-500 or above 2^500, so the squares neither
/// underflow nor overflow.
inline double modScaled(double re, double im, double f) {
  const double a = std::fabs(re) + std::fabs(im);
  int e = 0;
  if (a < 0x1p-500) e = 600;
  else if (a > 0x1p500) e = -600;
  if (e == 0) return std::sqrt(re * re + im * im) * f;
  re = std::ldexp(re, e);
  im = std::ldexp(im, e);
  return std::ldexp(std::sqrt(re * re + im * im) * f, -e);
}
}  // namespace detail

/// An upper bound on |re + i im| (the rounding of the sum of squares and the
/// root is at most 2.5 u relative).
inline double modUp(double re, double im) { return detail::modScaled(re, im, 1.0 + 4.0 * kU); }
inline double modDown(double re, double im) { return detail::modScaled(re, im, 1.0 - 4.0 * kU); }

inline CBall cadd(CBall a, CBall b) {
  double re = a.re + b.re;
  double im = a.im + b.im;
  return CBall{re, im, up(a.r + b.r + kU * l1(re, im))};
}

inline CBall csub(CBall a, CBall b) {
  double re = a.re - b.re;
  double im = a.im - b.im;
  return CBall{re, im, up(a.r + b.r + kU * l1(re, im))};
}

/// Product of two balls: |ab - m_a m_b| <= |m_a| r_b + |m_b| r_a + r_a r_b,
/// plus at most sqrt(5) u |m_a| |m_b| for the midpoint's rounding (Brent,
/// Percival and Zimmermann 2007; 2 u when the compiler contracts to fused
/// multiply-adds).
inline CBall cmul(CBall a, CBall b) {
  double re = a.re * b.re - a.im * b.im;
  double im = a.re * b.im + a.im * b.re;
  double ma = modUp(a.re, a.im);
  double mb = modUp(b.re, b.im);
  double r = ma * b.r + mb * a.r + a.r * b.r + 2.25 * kU * (ma * mb);
  return CBall{re, im, up(r)};
}

/// Product of a ball by a real ball.
inline CBall cmulReal(CBall a, RBall s) {
  double re = a.re * s.m;
  double im = a.im * s.m;
  double r = modUp(a.re, a.im) * s.r + std::fabs(s.m) * a.r + a.r * s.r +
             kU * l1(re, im);
  return CBall{re, im, up(r)};
}

namespace detail {
/// The ball times 2^e: the midpoint exactly while it stays normal, the radius
/// rounded up.
inline CBall scaleBall(CBall a, int e) {
  return CBall{std::ldexp(a.re, e), std::ldexp(a.im, e), std::ldexp(a.r, e) + 0x1p-1074};
}
}  // namespace detail

/// Quotient a / b for r_b < |m_b|; undecided otherwise. Operands whose
/// products could underflow (an absolute loss the quotient would magnify) or
/// overflow are first scaled by powers of two to near 1.
inline CBall cdiv(CBall a, CBall b) {
  const double la = l1(a.re, a.im), lb = l1(b.re, b.im);
  const bool aOut = la > 0.0 && !(la >= 0x1p-400 && la <= 0x1p400);
  const bool bOut = !(lb >= 0x1p-400 && lb <= 0x1p400);
  if ((aOut || bOut) && lb > 0.0 && la < kInf && lb < kInf) {
    int ea = 0, eb = 0;
    if (la > 0.0) std::frexp(la, &ea);
    std::frexp(lb, &eb);
    CBall o = cdiv(detail::scaleBall(a, -ea), detail::scaleBall(b, -eb));
    CBall r = detail::scaleBall(o, ea - eb);
    r.r = up(r.r);
    return r;
  }
  double n = b.re * b.re + b.im * b.im;
  double re = (a.re * b.re + a.im * b.im) / n;
  double im = (a.im * b.re - a.re * b.im) / n;
  double mb = modDown(b.re, b.im);
  if (!(b.r < mb)) return CBall{re, im, kInf};
  double ma = modUp(a.re, a.im);
  double prop = (ma * b.r + modUp(b.re, b.im) * a.r) / (mb * (mb - b.r));
  // the numerator's products (sqrt(5) u |a| |b|), |b|^2 (2 u) and the two
  // divisions (u)
  double mid = 5.5 * kU * ma / mb;
  return CBall{re, im, up(prop + mid)};
}

/// exp(z): |e^z - e^m| <= |e^m| expm1(r); the midpoint's error is at most
/// ((1 + sqrt 2) u_L + u) |e^m|: exp relative, cos and sin each within u_L
/// absolutely (which is all (A2s) gives past 1/2), then the products. Past
/// kTrigLimit the ball is the disk of radius e^(Re m + r) about 0.
inline CBall cexp(CBall z) {
  double ex = std::exp(z.re);
  double exu = ex * (1.0 + kLibRelErr);
  if (std::fabs(z.im) > kTrigLimit)
    return CBall{0.0, 0.0, up(exu * (std::exp(z.r) * (1.0 + kLibRelErr)))};
  double c = std::cos(z.im);
  double s = std::sin(z.im);
  double re = ex * c;
  double im = ex * s;
  double r = exu * (std::expm1(z.r) * (1.0 + kLibRelErr) + 2.5 * kLibRelErr + kU);
  return CBall{re, im, up(r)};
}

/// expm1(z) for |z| below 1/2 by expm1(a) cos b - 2 sin^2(b/2) +
/// i e^a sin b (relative accuracy at small |z|: (A2s) gives sin on |b| <=
/// 1/2 and cos on [0, pi/2 - 2^-15] relative), else e^z - 1.
inline CBall cexpm1(CBall z) {
  if (l1(z.re, z.im) >= 0.5) {
    CBall e = cexp(z);
    double re = e.re - 1.0;
    return CBall{re, e.im, up(e.r + kU * std::fabs(re))};
  }
  double em = std::expm1(z.re);
  double c = std::cos(std::fabs(z.im));
  double s = std::sin(z.im);
  double sh = std::sin(0.5 * z.im);
  double t1 = em * c;
  double t2 = 2.0 * sh * sh;
  double ex = 1.0 + em;
  double re = t1 - t2;
  double im = ex * s;
  double mid = (2.0 * kLibRelErr + 2.0 * kU) * (std::fabs(t1) + t2 + std::fabs(im)) +
               kU * (std::fabs(re) + std::fabs(im));
  double r = ex * (1.0 + kLibRelErr) * std::expm1(z.r) * (1.0 + kLibRelErr) + mid;
  return CBall{re, im, up(r)};
}

/// log1p(z), principal branch, when the disk of 1 + z misses the closed
/// negative real axis; undecided otherwise. |log1p(z) - log1p(m)| <=
/// -log1p(-r / |1 + m|) for r < |1 + m|.
inline CBall clog1p(CBall z) {
  double opre = 1.0 + z.re;
  if (!(opre > z.r || std::fabs(z.im) > z.r)) return CBall{0.0, 0.0, kInf};
  double m2 = z.re * (2.0 + z.re) + z.im * z.im;  // |1 + z|^2 - 1
  double em2 = 3.0 * kU * (std::fabs(z.re) * std::fabs(2.0 + z.re) + z.im * z.im);
  double l = std::log1p(m2);
  double re = 0.5 * l;
  double im = std::atan2(z.im, opre);
  double onep = 1.0 + m2 - em2;  // a lower bound on |1 + z|^2
  if (!(onep > 0.0)) return CBall{re, im, kInf};
  double mod = std::sqrt(onep) * (1.0 - 2.0 * kU);
  if (!(z.r < mod)) return CBall{re, im, kInf};
  // atan2's argument 1 + re carries u |1 + re|, moving the angle by at most
  // u |im z| / |1 + z|
  double mid = 0.5 * (em2 / onep + kLibRelErr * std::fabs(l)) + kU * std::fabs(re) +
               kLibRelErr * std::fabs(im) + 2.0 * kU * std::fabs(z.im) / mod;
  // -log1p(-e) <= e / (1 - e)
  double e = z.r / mod;
  double prop = e / (1.0 - e) * (1.0 + 4.0 * kU);
  return CBall{re, im, up(mid + prop)};
}

/// Principal square root of a ball whose midpoint and true value are known to
/// lie in the closed upper half plane (so the branch is continuous there):
/// |sqrt(W) - sqrt(m)| <= r / (sqrt(2) sqrt(|m| - r)) for r < |m|.
inline CBall csqrtUpper(CBall w) {
  double a = w.re;
  double c = w.im;
  double mod = std::sqrt(a * a + c * c);
  double p, q;
  if (a >= 0.0) {
    p = std::sqrt(0.5 * (mod + a));
    q = (p > 0.0) ? c / (2.0 * p) : 0.0;
  } else {
    q = std::sqrt(0.5 * (mod - a));
    if (c < 0.0) q = -q;
    p = std::fabs(c) / (2.0 * std::fabs(q));
  }
  double modLo = mod * (1.0 - 4.0 * kU);
  if (!(w.r < modLo)) return CBall{p, q, kInf};
  // both roots in the closed first quadrant: |sqrt(W) + sqrt(m)| >=
  // sqrt(2) sqrt(|m| - r)
  double prop = w.r / (0x1.6a09e667f3bccp+0 * std::sqrt(modLo - w.r) * (1.0 - 2.0 * kU));
  // |a + i c| to 1.5 u, p to 2.25 u, q = c / (2 p) to 3.25 u (or the
  // reverse for a < 0)
  double mid = 3.5 * kU * (std::fabs(p) + std::fabs(q));
  return CBall{p, q, up(prop + mid)};
}

/// log1p(z) - z. For |z| <= 1/4 by the series -z^2 sum_k (-z)^k / (k + 2),
/// with n terms where |z| <= 2^-e gives |z|^n <= 2^-54: the truncation is
/// below 2^-54 |z|^2 / 1.5 and Horner's rounding below 16 u |z|^2; the
/// input's radius passes through |d/dz| = |z| / |1 + z| <= m / (1 - m) on the
/// disk, m = |z| + r. Beyond, log1p(z) - z directly.
inline CBall clog1pMinus(CBall z) {
  const double m = modUp(z.re, z.im) + z.r;
  if (m <= 0.25) {
    if (m == 0.0) return CBall{0.0, 0.0, 0.0};
    int e;
    std::frexp(m, &e);  // m < 2^e; e <= -2, or -1 at m = 1/4
    const int n = (54 + (-e) - 1) / (-e);
    double pr = 1.0 / (n + 1), pi = 0.0;
    for (int k = n - 1; k >= 0; --k) {
      // p <- 1 / (k + 2) - z p
      double tr = z.re * pr - z.im * pi;
      double ti = z.re * pi + z.im * pr;
      pr = 1.0 / (k + 2) - tr;
      pi = -ti;
    }
    double z2r = z.re * z.re - z.im * z.im;
    double z2i = 2.0 * z.re * z.im;
    double re = -(z2r * pr - z2i * pi);
    double im = -(z2r * pi + z2i * pr);
    double m2 = m * m;
    double r = m2 * (16.0 * kU + 0x1p-54) + z.r * m / (1.0 - m) * (1.0 + 4.0 * kU);
    return CBall{re, im, up(r)};
  }
  CBall L = clog1p(z);
  double re = L.re - z.re;
  double im = L.im - z.im;
  return CBall{re, im, up(L.r + z.r + kU * (l1(L.re, L.im) + l1(re, im)))};
}

/// An upper bound on m^2 m^n / ((n + 2)! (1 - m / (n + 3))), the truncation of
/// expm1(z) - z after n terms of z^2 sum_k z^k / (k + 2)! for |z| <= m; m^n is
/// a running product, its roundings inside the factor 1 + 8 u. Requires
/// 1 <= n <= 15 and m <= 1/2.
inline double expm1mxTruncation(double m, int n) {
  double mn = m;
  for (int k = 1; k < n; ++k) mn *= m;
  return m * m * mn * kInvFact2[n] / (1.0 - m / (n + 3)) * (1.0 + 8.0 * kU);
}

/// expm1(z) - z for m = |z| + r <= 1/2, as z^2 sum_k z^k / (k + 2)! by Horner
/// in n terms (15 for m >= 2^-5, else ceil(60 / e) for m < 2^-e): the
/// truncation by expm1mxTruncation, Horner's rounding below 8 u m^2, the
/// input's radius through |g'(z)| = |e^z - 1| <= m e^m <= 1.6488 m.
inline CBall cexpm1mx(CBall z) {
  const double m = modUp(z.re, z.im) + z.r;
  if (m == 0.0) return CBall{0.0, 0.0, 0.0};
  int e;
  std::frexp(m, &e);  // m < 2^e, e <= 0
  const int n = (-e <= 4) ? 15 : (60 + (-e) - 1) / (-e);
  double pr = kInvFact2[n - 1], pi = 0.0;
  for (int k = n - 2; k >= 0; --k) {
    // p <- 1 / (k + 2)! + z p
    double tr = z.re * pr - z.im * pi;
    double ti = z.re * pi + z.im * pr;
    pr = kInvFact2[k] + tr;
    pi = ti;
  }
  double z2r = z.re * z.re - z.im * z.im;
  double z2i = 2.0 * z.re * z.im;
  double r = m * m * 8.0 * kU + expm1mxTruncation(m, n) + z.r * m * 1.6488 * (1.0 + 4.0 * kU);
  return CBall{z2r * pr - z2i * pi, z2r * pi + z2i * pr, up(r)};
}

/// An upper bound on s2 r^(N-1) / ((N + 1) (1 - r)), the truncation of the
/// second-order form's polynomial P after its S_N / N term at |Delta| / a_2
/// <= r, given s2 >= S_2; r^(N-1) is a running product, its roundings inside
/// the factor 1 + 8 u and up(). Requires r < 1 and N >= 2.
inline double secondOrderTailBound(double r, int N, double s2) {
  double rp = r;
  for (int k = 2; k < N; ++k) rp *= r;
  return up(s2 * rp / ((N + 1) * (1.0 - r)) * (1.0 + 8.0 * kU));
}

/// An upper bound on the log of a sum of exp(v_i), each v_i an upper bound.
class LogSumExpUpper {
 public:
  void add(double v) {
    if (std::isnan(v) || v == kInf) {
      bad_ = true;
      return;
    }
    if (v == -kInf) return;
    if (v > max_) {
      sum_ = sum_ * std::exp(max_ - v) * (1.0 + kLibRelErr) + 1.0;
      max_ = v;
    } else {
      sum_ += std::exp(v - max_) * (1.0 + kLibRelErr);
    }
    ++n_;
  }
  double value() const {
    if (bad_) return kInf;
    if (n_ == 0) return -kInf;
    double s = sum_ * (1.0 + (2.0 * n_ + 4.0) * kU);
    double l = std::log(s);
    return max_ + l + kLibRelErr * std::fabs(l) + kU * std::fabs(max_) + 0x1p-1000;
  }

 private:
  double max_ = -kInf;
  double sum_ = 0.0;
  std::size_t n_ = 0;
  bool bad_ = false;
};

/// log(a) + log(b) style accumulation in the log domain with the sum rule:
/// returns an upper bound of v given a computed value and the sum of
/// magnitudes of the terms that formed it.
inline double logUpper(double value, double magnitude) {
  return value + 4.0 * kLibRelErr * magnitude + 0x1p-1000;
}

/// Rounds rho down to 24 significant bits: then rho y and y^2 are exact for
/// the nodes' y = k h (h with 4 significant bits, k < 2^22).
inline double roundDown24(double v) {
  int e;
  double f = std::frexp(v, &e);
  return std::ldexp(std::floor(std::ldexp(f, 24)), e - 24);
}

/// Rounds a positive step down to the ladder m 2^-j, m in 8..15, so every
/// node k h is exact.
inline double roundDownStep(double h) {
  int e;
  double f = std::frexp(h, &e);  // h = f 2^e, f in [0.5, 1)
  double m = std::floor(f * 16.0);  // 8..15
  return std::ldexp(m, e - 4);
}

// ---------------------------------------------------------------------------
// The settings a refinement level evaluates with, fixed before any
// evaluation: the edge lines (a_+ as fractions of rho, a_- as absolute
// distances, negative values meaning that multiple of rho), the cell counts
// per line, the depth of splitting, and the target of the discretization
// bound as a power of two relative to the estimated sum.

struct LevelSettings {
  double fracPlus[4];
  int numPlus;
  double aMinus[6];
  int numMinus;
  int cellsMin;
  int cellsMax;
  int maxDepth;
  int targetBits;
  long maxNodes;  // the main sum's and the node-by-node tail's limit, at most 2^22
};

/// Level 0, one line each side at rho/2, 10 to 40 cells, no splitting;
/// level 1, two lines each side, 32 cells, two levels of splitting; level 2,
/// the full default, its node limit raised to 2^22, the largest at which the
/// nodes stay exact (roundDown24). The q family's default uses fewer lines
/// and cells.
inline constexpr int kNumLevels = 3;
inline constexpr LevelSettings kLevelsF[kNumLevels] = {
  {{0.5}, 1, {-0.5}, 1, 10, 40, 0, 56, 1L << 20},
  {{0.5, 0.2}, 2, {-0.5, 1.0}, 2, 32, 32, 2, 60, 1L << 20},
  {{0.5, 0.2, 0.05, 0.01}, 4, {-0.5, -1.0, -0.1, 0.25, 1.0, 4.0}, 6, 200, 3000, 3, 64, 1L << 22},
};
inline constexpr LevelSettings kLevelsQ[kNumLevels] = {
  {{0.5}, 1, {-0.5}, 1, 10, 40, 0, 56, 1L << 20},
  {{0.5, 0.2}, 2, {-0.5, 1.0}, 2, 32, 32, 2, 60, 1L << 20},
  {{0.5, 0.2, 0.05}, 3, {-0.5, -0.1, 0.25, 1.0}, 4, 100, 600, 3, 64, 1L << 22},
};

/// Counts of the work an evaluation did, for the timing harness and the
/// cost record.
struct EvalCounts {
  std::size_t nodes = 0;
  std::size_t truncationNodes = 0;
  std::size_t cells = 0;
  int tailPath = 0;  // 1 monotone tail, 2 node by node
  double h = 0.0;
};

/// The aggregated majorant's quantities on one line Re z = u (Lemma
/// "Aggregated majorant on a line", with J0 = {1..n0}, every j with
/// A_j(u) <= 2 u^2, so each J1 term has k_j > 0): kappa = max over J1 of k_j,
/// s = sum over J1 of a_j k_j (both upper bounds), and c an upper bound of
/// sum_j a_j log(A_j(rho) / A_j(u)).
struct LineAgg {
  double u = 0.0;
  int n0 = 0;
  double kappa = kInf;
  double s = kInf;
  double c = kInf;
  bool valid = false;
};

// ---------------------------------------------------------------------------
// T1(W) = sum_j 1 / (W + c'_j) = tanh(r) / (2 r) and T2(W) = sum_j
// 1 / (W + c'_j)^2 = (tanh r - r sech^2 r) / (4 r^3), r = sqrt(W),
// c'_j = pi^2 (j - 1/2)^2, continued to -pi^2/4 < W < 0; series in W for
// |W| <= 0.1. Returned values carry relative error below kTRelErr.

inline constexpr double kTRelErr = 0x1p-40;

namespace detail {
// P_m = sum_j c'_j^-m, m = 1..15.
inline constexpr double kPowerSum[15] = {
  0x1.0000000000000p-1, 0x1.5555555555555p-3, 0x1.1111111111111p-4,
  0x1.ba1ba1ba1ba1cp-6, 0x1.664f4882c10fap-7, 0x1.226e355e6c23dp-8,
  0x1.d6d3d0e157de0p-10, 0x1.7da36452b75e3p-11, 0x1.3558248036744p-12,
  0x1.f57d7734d1664p-14, 0x1.967e18afcafadp-15, 0x1.497d8eea25259p-16,
  0x1.0b132d39a6050p-17, 0x1.b0f72d3ee24e9p-19, 0x1.5ef2da474e5b7p-20,
};
}  // namespace detail

inline bool sumsT(double W, double& t1, double& t2) {
  if (std::fabs(W) <= 0.1) {
    // T1 = sum_n (-W)^n P_{n+1}, T2 = sum_n (n + 1) (-W)^n P_{n+2}; the
    // terms decrease by at least |W| / c'_1 <= 0.0406, so 13 terms leave a
    // relative error below 2^-60.
    double a = 0.0, b = 0.0;
    for (int n = 12; n >= 0; --n) {
      a = detail::kPowerSum[n] - W * a;
      b = (n + 1) * detail::kPowerSum[n + 1] - W * b;
    }
    t1 = a;
    t2 = b;
    return true;
  }
  if (W > 0.0) {
    double r = std::sqrt(W);
    double th = std::tanh(r);
    double ch = std::cosh(r);
    t1 = th / (2.0 * r);
    t2 = (th - r / (ch * ch)) / (4.0 * r * W);
    return std::isfinite(t1) && std::isfinite(t2);
  }
  double v = std::sqrt(-W);
  // v's rounding (u v) moves tan v by u v / (sin v cos v) and sec^2 v by
  // 2 u v tan v, relative; with pi/2 - v > 2^-11, tan v < 2^11 and these are
  // below 6434 u, which leaves kTRelErr room for the functions' and
  // operations' roundings, and tan and cos stay where (A2s) makes them
  // relative ([0, pi/2 - 2^-15])
  if (!(0.5 * kPi - v > 0x1p-11)) return false;
  double tn = std::tan(v);
  double cs = std::cos(v);
  t1 = tn / (2.0 * v);
  t2 = (v / (cs * cs) - tn) / (4.0 * v * (-W));
  return true;
}

/// log cosh sqrt(W) for W >= 0 (lambda(sqrt W)) and log cos sqrt(-W) for
/// -pi^2/4 < W < 0, with an absolute error bound returned in err. For W < 0
/// the callers pass only W that sumsT accepts (pi/2 - sqrt(-W) > 2^-11).
inline double logCoshSqrt(double W, double& err) {
  if (W >= 0.0) {
    double w = std::sqrt(W);
    double e = std::exp(-2.0 * w);
    double l = std::log1p(e);
    double v = w - kLog2 + l;
    err = 8.0 * kLibRelErr * (w + kLog2 + l) + 0x1p-1000;
    return v;
  }
  double v = std::sqrt(-W);
  double c = std::cos(v);
  double l = std::log(c);
  // cos at v near pi/2 loses only relative accuracy kLibRelErr plus the
  // root's rounding times tan(v) v
  err = 4.0 * kLibRelErr * (std::fabs(l) + 1.0 + std::tan(v) * v) + 0x1p-1000;
  return l;
}

// ---------------------------------------------------------------------------
// The target f = PG(b, psi): its Laplace transform is
// L(t) = cosh^b(A) / cosh^b sqrt(A^2 + t / 2), A = |psi| / 2. In the frame of
// the contour, W = A^2 + t / 2 = W0 + Delta, and a node's log ratio is
// -b D with D = log cosh w - log cosh w0 in the cancellation-free form
// log1p(expm1(delta) (1 - e^{-(w + w0)}) / (1 + e^{-2 w0})),
// delta = Delta / (w + w0).
//
// Near the saddle two second-order forms remove the first-order term exactly,
// so the node's rounding scales with |E| rather than with b |Delta|. For
// W0 < 1, with a_j = pi^2 (j - 1/2)^2 + W0, T1 = sum_j 1 / a_j and
// S_n = sum_{j >= 2} a_j^-n,
//
//   E = c Delta - b [l(Delta / a_1) - Delta^2 P(-Delta)],  c = 2 x - b T1,
//   l(z) = log1p(z) - z,  P(s) = sum_{n >= 2} (S_n / n) s^(n - 2),
//
// at |Delta| <= a_2 / 8; for w0 >= 1, with sigma0 = 1 / (1 + e^{2 w0}),
//
//   E = 2 x delta^2 + ct delta - b l(sigma0 m) - b sigma0 g(-2 delta),
//   m = expm1(-2 delta),  g(z) = expm1(z) - z,  ct = 4 x w0 - b tanh w0,
//
// at |delta| <= 1/4. Both are on the branch continuous from y = 0, and both
// serve only shapes of at least kSecondOrderMinShape; each form carries its
// own enclosure, so the shape that chooses between them is free.

/// The form a target's node exponent was formed by.
enum class NodeForm { kSecondOrder, kLeanSecondOrder, kLean, kDirect };

class TargetDensity {
 public:
  TargetDensity() = default;
  TargetDensity(double b, double psi) { setParameters(b, psi); }

  void setParameters(double b, double psi) {
    b_ = b;
    a_ = 0.5 * std::fabs(psi);
    prepared_ = false;
  }

  double shape() const { return b_; }
  double halfPsi() const { return a_; }

  /// Chooses the saddle and contour for point x and forms the lead.
  void prepare(double x);

  double point() const { return x_; }
  double rho() const { return rho_; }
  double w0Squared() const { return W0_; }
  double tiltedVariance() const { return vt_; }
  Enclosure lead() const { return lead_; }

  /// The node exponent 2 x Delta + log(L(t) / L(t0)) at y > 0.
  CBall nodeExponent(double y) const { return formNodeExponent(y, nullptr); }
  /// The direct form's D, for the branch and as a fallback.
  CBall directD(CBall w) const;

  void lineSetup(double u, LineAgg& agg) const;
  double cellLogMajor(double u, double ya, double yb, const LineAgg& agg) const;
  double tailLogMajor(double u, double Y) const;
  /// An upper bound on the log of the J0 terms of the aggregated majorant on
  /// the contour line at y^2 = Y (each term at its value, not its minimum).
  double j0TermsAt(double Y, const LineAgg& agg) const;
  /// An upper bound on sum_{k h >= y0} |G(k h)| on the contour line, for
  /// y0 >= (-rho + sqrt(rho^2 + 1 / x)) / 2: the monotone tail.
  double farTail(double y0, double h) const;
  /// log |G| at u + i y on its midpoint only (a splitting heuristic).
  double pointLog(double u, double y) const;

 private:
  friend struct bartcore::TestPeer;

  /// nodeExponent, storing the form that formed it in *form when form is not
  /// null.
  CBall formNodeExponent(double y, NodeForm* form) const;
  double cellLogMajorDirect(double u, double ya, double yb) const;
  double sPrime() const { return rho2_ - W0_; }
  /// Forms c, a_1, a_2's lower bound and the S_n / n balls; leaves second_
  /// false when an input is out of range or a value is not finite.
  void prepareSecondOrder();
  /// Forms ct; leaves leanSecond_ false likewise.
  void prepareLeanSecondOrder();
  CBall nodeSecond(double dre, double dim) const;
  CBall nodeLeanSecond(CBall delta) const;

  double b_ = 1.0;
  double a_ = 0.0;
  double x_ = 0.0;
  double W0_ = 0.0;   // exact: +w0^2 or -v^2
  double w0_ = 0.0;   // sqrt(W0) when W0 >= 0
  double v_ = 0.0;    // sqrt(-W0) when W0 < 0
  double rho_ = 0.0;  // 24 bits
  double rho2_ = 0.0; // exact
  double vt_ = 0.0;
  CBall invDen_{1.0, 0.0, 0.0};  // 1 / (1 + e^{-2 w0})
  RBall sigma0_{0.0, 0.0};       // 1 / (1 + e^{2 w0}), for w0 >= 1
  RBall c1_{0.0, 0.0};           // 4 x w0 - b, for w0 >= 1
  bool lean_ = false;
  bool second_ = false;          // the second-order form's coefficients formed
  RBall c_{0.0, 0.0};            // 2 x - b T1(W0)
  double a1hi_ = 0.0;            // the high word of a_1 = pi^2 / 4 + W0
  double a2lo_ = 0.0;            // a lower bound on a_2 = 9 pi^2 / 4 + W0
  RBall sigma_[kSecondNMax + 1] = {};  // S_n / n, 2 <= n <= kSecondNMax
  double s2up_ = 0.0;            // an upper bound on S_2
  bool leanSecond_ = false;      // the lean second-order form's coefficient formed
  RBall ct_{0.0, 0.0};           // 4 x w0 - b tanh w0
  CBall lambda0_{0.0, 0.0, 0.0}; // log cosh w0, real
  double logCosh0_ = 0.0;        // an upper bound of log cosh w0
  double logCosh0Err_ = 0.0;
  Enclosure lead_;
  bool prepared_ = false;
};

// ---------------------------------------------------------------------------
// A sum of independent gammas, X = sum_j Ga(a_j, mu_j) with rates ascending
// (the proposal: a_j = b at the K rates r_k and alpha at beta). Its Laplace
// transform is prod_j (1 + t / mu_j)^-a_j; a node's log ratio is
// -sum_j a_j log1p(2 Delta / (mu_j + t0)).

class GammaSumDensity {
 public:
  GammaSumDensity() = default;

  /// The shapes and rates are copied; rates must be positive and ascending.
  void setParameters(const double* shapes, const double* rates, std::size_t n) {
    shape_.assign(shapes, shapes + n);
    rate_.assign(rates, rates + n);
    inv_.resize(n);
    invRad_.resize(n);
    logA_.resize(n);
    tau2_.resize(n);
    tau2Err_.resize(n);
    prepared_ = false;
  }

  std::size_t numTerms() const { return shape_.size(); }

  void prepare(double x);

  double point() const { return x_; }
  double rho() const { return rho_; }
  double saddle() const { return t0_; }
  /// The residual c0 = x - sum_j a_j / (mu_j + t0) and its radius.
  RBall residual() const { return c0_; }
  double tiltedVariance() const { return vt_; }
  Enclosure lead() const { return lead_; }

  CBall nodeExponent(double y) const;

  void lineSetup(double u, LineAgg& agg) const;
  double cellLogMajor(double u, double ya, double yb, const LineAgg& agg) const;
  double tailLogMajor(double u, double Y) const;
  double j0TermsAt(double Y, const LineAgg& agg) const;
  double pointLog(double u, double y) const;
  /// An upper bound on sum_{k h >= y0} |G(k h)| on the contour line, for
  /// y0 >= (-rho + sqrt(rho^2 + 1 / x)) / 2, by blocks [Y, 2Y] in y^2: on
  /// each, a bound linear in Y, -2 x Y plus, per factor, (4/7) a_j k_j Y while
  /// k_j Y_hi <= 1/8 (-log(1 - c) / 2 <= c / (2 (1 - c))), else its minimum
  /// over the block, taken at the block's worse end and times its node count
  /// and largest |z|; past
  /// Y >= 2 max_j (A_j - 2 rho^2) every factor is at most 1 and the monotone
  /// tail closes the sum.
  double farTail(double y0, double h) const;

  /// A lower bound on the minimum over Y' in [ylo, yhi] (yhi infinite
  /// allowed) of (A - Y')^2 + 4 u^2 Y', A = u^2 + tau2, given tau2 within
  /// tau2Err: the convex function's ends and, when its vertex
  /// V = tau2 - u^2 may lie inside, its vertex value 4 u^2 tau2.
  static double termMin(double u2, double ylo, double yhi, double tau2, double tau2Err);

 private:
  /// An upper bound on sum_j a_j [log A_j(rho) - log(min |z^2 + tau_j'^2|) ]
  /// over Re z = u, y^2 in [ylo, yhi], by each term's minimum.
  double perTermLogMajor(double u2, double ylo, double yhi) const;

  std::vector<double> shape_;
  std::vector<double> rate_;
  std::vector<double> inv_;      // 1 / (mu_j + t0)
  std::vector<double> invRad_;   // its absolute radius
  std::vector<double> logA_;     // an upper bound of log((mu_j + t0) / 2)
  std::vector<double> tau2_;     // (mu_j + t0) / 2 - rho^2
  std::vector<double> tau2Err_;  // its absolute error
  std::size_t runEnd_ = 0;       // terms [0, runEnd_) share shape_[0]
  RBall c0_{0.0, 0.0};           // x - sum_j a_j / (mu_j + t0)
  double x_ = 0.0;
  double t0_ = 0.0;
  double rho_ = 0.0;
  double rho2_ = 0.0;
  double vt_ = 0.0;
  Enclosure lead_;
  bool prepared_ = false;
};

// ---------------------------------------------------------------------------
// TargetDensity implementation.

inline void TargetDensity::prepare(double x) {
  x_ = x;
  // Saddle: x = (b / 4) g(W0), g(W) = tanh(sqrt W) / sqrt W, decreasing from
  // infinity at -pi^2/4 to 0; any W0 is valid (double precision suffices),
  // and it is then rounded to 26 bits of sqrt so W0 = +-w0^2 exactly.
  double c = 4.0 * x / b_;
  if (c < 1.0) {
    // tanh(w) / w = c on w in (0, 1/c]
    double lo = 0.0, hi = 1.0 / c;
    double w = (c > 0.99) ? std::sqrt(3.0 * (1.0 - c)) : std::min(hi, 1.0 / c);
    for (int it = 0; it < 100; ++it) {
      double th = std::tanh(w);
      double f = th - c * w;  // decreasing through the root
      if (f > 0.0) lo = w; else hi = w;
      double ch = std::cosh(w);
      double fp = 1.0 / (ch * ch) - c;
      double wn = w - f / fp;
      if (!(wn > lo && wn < hi)) wn = 0.5 * (lo + hi);
      if (std::fabs(wn - w) <= 1e-15 * w) { w = wn; break; }
      w = wn;
    }
    int e;
    double f = std::frexp(w, &e);
    w0_ = std::ldexp(std::nearbyint(std::ldexp(f, 26)), e - 26);
    v_ = 0.0;
    W0_ = w0_ * w0_;
  } else if (c > 1.0) {
    // tan(v) / v = c on v in (0, pi/2)
    double lo = 0.0, hi = 0.5 * kPi;
    double v = (c < 1.01) ? std::sqrt(3.0 * (c - 1.0)) : 0.5 * kPi * (1.0 - 1.0 / c);
    for (int it = 0; it < 100; ++it) {
      double f = std::tan(v) - c * v;  // increasing through the root
      if (f < 0.0) lo = v; else hi = v;
      double cs = std::cos(v);
      double fp = 1.0 / (cs * cs) - c;
      double vn = v - f / fp;
      if (!(vn > lo && vn < hi)) vn = 0.5 * (lo + hi);
      if (std::fabs(vn - v) <= 1e-15 * v) { v = vn; break; }
      v = vn;
    }
    int e;
    double f = std::frexp(v, &e);
    v_ = std::ldexp(std::floor(std::ldexp(f, 26)), e - 26);
    // capped at 0x1.91ffp+0 < pi/2 - 2^-11 (x about 320 b and past), so W0
    // passes sumsT's guard; a non-saddle W0 is still valid
    if (!(v_ < 0x1.91ffp+0)) v_ = 0x1.91ffp+0;
    w0_ = 0.0;
    W0_ = -v_ * v_;
  } else {
    w0_ = v_ = W0_ = 0.0;
  }

  // Contour: T1 = W0 + pi^2/4 (> 0); rho^2 = max(W0, T1 / 2) < T1.
  double T1 = W0_ + 0.25 * kPiSquared;
  double target = std::max(W0_, 0.5 * T1);
  rho_ = roundDown24(std::sqrt(target) * (1.0 - 4.0 * kU));
  rho2_ = rho_ * rho_;

  double t1, t2;
  if (!sumsT(W0_, t1, t2)) t2 = 0.0;  // never at the capped v_; undecided if so
  vt_ = 0.25 * b_ * t2;

  // 1 / (1 + e^{-2 w0}) and log cosh w0
  if (W0_ >= 0.0) {
    double e = std::exp(-2.0 * w0_);
    double d = 1.0 / (1.0 + e);
    invDen_ = CBall{d, 0.0, up(d * (2.0 * kU + kLibRelErr * e))};
    lean_ = w0_ >= 1.0;
    if (lean_) {
      // e / (1 + e): exp, sum and quotient; an underflowed e leaves 2^-1074
      double sg = e * d;
      sigma0_ = RBall{sg, up(sg * (kLibRelErr + 3.0 * kU) + 0x1p-1074)};
      double c1 = std::fma(4.0 * x, w0_, -b_);
      c1_ = RBall{c1, up(kU * std::fabs(c1))};
    }
  } else {
    double t = std::tan(v_);
    invDen_ = CBall{0.5, 0.5 * t, up(0.5 * std::fabs(t) * (kLibRelErr + kU))};
    lean_ = false;
  }
  second_ = leanSecond_ = false;
  if (b_ >= kSecondOrderMinShape) {
    if (lean_) prepareLeanSecondOrder();
    else prepareSecondOrder();
  }
  double lerr;
  double lc = logCoshSqrt(W0_, lerr);
  lambda0_ = CBall{lc, 0.0, lerr};
  logCosh0_ = lc;
  logCosh0Err_ = lerr;

  // The lead x t0 - b [lambda(w0) - lambda(A)] in double-double, t0 =
  // 2 (W0 - A^2) within 3 u^2 of itself (one AccurateDWPlusDW), charged with
  // the products in the 16 kU2 mag term below.
  dd::DD A2 = dd::twoProd(a_, a_);
  dd::DD t0 = dd::ldexp(dd::sub(dd::fromDouble(W0_), A2), 1);
  dd::DD xt0 = dd::mul(t0, x);
  double dropped = 0.0;  // the log1p terms left out, each below e^-650 < 2^-937
  auto lambdaDD = [&dropped](double w, double& mag) {
    // w - log 2 + log1p(e^{-2w}); past w = 325 the last term is below e^-650
    dd::DD v = dd::sub(dd::fromDouble(w), dd::kLn2);
    double l = 0.0;
    if (w > 325.0) dropped += 0x1p-937;
    if (w <= 325.0) {
      dd::DD e = dd::exp(dd::fromDouble(-2.0 * w));
      dd::DD lp = dd::log1p(e);
      v = dd::add(v, lp);
      l = lp.hi;
    }
    mag = w + kLog2 + l;
    return v;
  };
  double magA, mag0;
  dd::DD lamA = lambdaDD(a_, magA);
  dd::DD lam0;
  double extra = 0.0;
  if (W0_ >= 0.0) {
    lam0 = lambdaDD(w0_, mag0);
  } else {
    // log cos v = log sin(pi/2 - v), pi/2 in double-double; the argument's
    // error (pi/2's rounding, the subtraction) passes through cot(arg)
    dd::DD arg = dd::sub(dd::kPiOver2, dd::fromDouble(v_));
    dd::DD s = dd::sin(arg);
    lam0 = dd::log(s);
    mag0 = std::fabs(lam0.hi) + 1.0;
    extra = (0x1p-104 + dd::kU2 * arg.hi) / arg.hi;
  }
  dd::DD diff = dd::sub(lam0, lamA);
  dd::DD bdiff = dd::mul(diff, b_);
  dd::DD lead = dd::sub(xt0, bdiff);
  double ulf = dd::kLogRelErr;  // the largest of the functions' bounds
  double mag = std::fabs(xt0.hi) + b_ * (mag0 + magA + 2.0);
  double rad = (16.0 * dd::kU2 + 3.0 * ulf) * mag + b_ * extra * 2.0 + b_ * dropped;
  // The lead plus log(2 / pi): the double midpoint's rounding is charged.
  double mid = lead.hi + (lead.lo + kLogTwoOverPi);
  rad += kU * std::fabs(mid) + 0x1p-55 + kU * std::fabs(lead.lo + kLogTwoOverPi);
  lead_ = Enclosure{mid, up(rad)};
  prepared_ = true;
}

inline void TargetDensity::prepareSecondOrder() {
  if (!(2.0 * x_ < 0x1p900 && b_ < 0x1p900)) return;
  const dd::DD a1 = dd::add(kPiSq4dd, W0_);
  // q >= |W0| / c'_2, at most 0.11105 over the saddle's range; below 1/8 the
  // series for S_1 needs M1 <= 35 terms of kQdd for q^M1 <= 2^-105
  const double q = std::fabs(W0_) / kC2Lo * (1.0 + 4.0 * kU);
  if (!(q < 0.125)) return;
  int M1 = 1;
  if (q > 0.0) {
    int e;
    std::frexp(q, &e);  // q < 2^e, e <= -3
    M1 = (105 + (-e) - 1) / (-e);
  }
  // S_1 = sum_m Q_{m+1} (-W0)^m by Horner in double-double
  dd::DD p = kQdd[M1];
  for (int m = M1 - 2; m >= 0; --m) p = dd::add(kQdd[m + 1], dd::mul(p, -W0_));
  // b T1 = b / a_1 + b S_1, and c = 2 x - b T1
  const dd::DD BT = dd::add(dd::div(dd::DD{b_, 0.0}, a1), dd::mul(p, b_));
  const dd::DD C = dd::add(dd::neg(BT), 2.0 * x_);
  const double cm = C.hi + C.lo;
  const double cr = up(kU * std::fabs(cm) + 0x1p-94 * (2.0 * x_ + std::fabs(BT.hi)) + 0x1p-1000);
  a1hi_ = a1.hi;
  a2lo_ = (kC2Lo + W0_) * (1.0 - 2.0 * kU);
  // S_n = sum_m binom(n + m - 1, m) (-W0)^m Q_{n+m}: each later term at most
  // rho_m = q (n + m) / (m + 1) times the last, so the rest after the last
  // term t is at most |t| rho / (1 - rho); the sum's rounding at most
  // (8 M + 8) u of the terms' magnitudes over M terms
  for (int n = 2; n <= kSecondNMax; ++n) {
    double v = 1.0, s = 0.0, mag = 0.0, rest = 0.0;
    int m = 0;
    for (;;) {
      const double t = v * kQ[n + m];
      s += t;
      mag += std::fabs(t);
      if (t == 0.0) break;
      const double rho = q * (n + m) / (m + 1) * (1.0 + 4.0 * kU);
      if (rho < 0.5 && std::fabs(t) * rho / (1.0 - rho) <= 0x1p-60 * mag) {
        rest = 2.0 * std::fabs(t) * rho / (1.0 - rho);
        break;
      }
      if (++m + n > 64) return;
      v = v * (-W0_) * (n + m - 1) / m;
    }
    const double rS = up((8.0 * (m + 1) + 8.0) * kU * mag + rest);
    if (!std::isfinite(rS)) return;
    const double sn = s / n;
    sigma_[n] = RBall{sn, up(rS / n + kU * std::fabs(sn))};
    if (n == 2) s2up_ = s + rS;
  }
  if (!(std::isfinite(cm) && std::isfinite(cr))) return;
  c_ = RBall{cm, cr};
  second_ = true;
}

inline void TargetDensity::prepareLeanSecondOrder() {
  if (!(4.0 * x_ * w0_ < 0x1p900 && b_ < 0x1p900)) return;
  // ct = 4 x w0 - b + 2 b sigma0; past w0 = 325, 0 < 2 b sigma0 < 2 b 2^-937
  // is dropped and charged
  dd::DD C = dd::add(dd::twoProd(4.0 * x_, w0_), -b_);
  double extra = 0.0;
  if (w0_ <= 325.0) {
    const dd::DD e = dd::exp(dd::DD{-2.0 * w0_, 0.0});
    const dd::DD s0 = dd::div(e, dd::add(e, 1.0));
    C = dd::add(C, dd::mul(s0, 2.0 * b_));
  } else {
    extra = 2.0 * b_ * 0x1p-937;
  }
  const double m = C.hi + C.lo;
  const double r = up(kU * std::fabs(m) + 0x1p-94 * (4.0 * x_ * w0_ + b_) + extra + 0x1p-1000);
  if (!(std::isfinite(m) && std::isfinite(r))) return;
  ct_ = RBall{m, r};
  leanSecond_ = true;
}

inline CBall TargetDensity::nodeSecond(double dre, double dim) const {
  // l(Delta / a_1), the head j = 1, by the quotient by a_1's high word
  const double zr = dre / a1hi_, zi = dim / a1hi_;
  const CBall H = clog1pMinus(CBall{zr, zi, up(2.25 * kU * modUp(zr, zi))});
  // the tail P(-Delta) to the least N whose truncation is below 2^-60 of S_2
  const double r = modUp(dre, dim) / a2lo_ * (1.0 + 4.0 * kU);  // >= |Delta| / a_2
  int N = 2;
  double rp = r;  // r^(N - 1)
  while (N < kSecondNMax && rp / ((N + 1) * (1.0 - r)) > 0x1p-60) {
    ++N;
    rp *= r;
  }
  const CBall s{-dre, -dim, 0.0};
  CBall p{sigma_[N].m, 0.0, sigma_[N].r};
  for (int n = N - 1; n >= 2; --n) p = cadd(CBall{sigma_[n].m, 0.0, sigma_[n].r}, cmul(s, p));
  p.r = up(p.r + secondOrderTailBound(r, N, s2up_));
  const CBall D{dre, dim, 0.0};
  const CBall R = csub(H, cmul(cmul(D, D), p));
  return csub(cmulReal(D, c_), cmulReal(R, RBall{b_, 0.0}));
}

inline CBall TargetDensity::nodeLeanSecond(CBall delta) const {
  const CBall z{-2.0 * delta.re, -2.0 * delta.im, 2.0 * delta.r};
  const CBall L = clog1pMinus(cmulReal(cexpm1(z), sigma0_));
  const CBall g = cexpm1mx(z);
  const CBall t1 = cmulReal(cmul(delta, delta), RBall{2.0 * x_, 0.0});
  const CBall t2 = cmulReal(delta, ct_);
  const CBall t3 = cmulReal(L, RBall{b_, 0.0});
  const CBall t4 = cmulReal(cmulReal(g, sigma0_), RBall{b_, 0.0});
  return csub(csub(cadd(t1, t2), t3), t4);
}

inline CBall TargetDensity::directD(CBall w) const {
  // lambda(w) - lambda(w0), lambda(w) = w - log 2 + log1p(e^{-2w})
  CBall m2w{-2.0 * w.re, -2.0 * w.im, 2.0 * w.r};
  CBall e = cexp(m2w);
  CBall l = clog1p(e);
  CBall lw{w.re - kLog2 + l.re, w.im + l.im,
           up(w.r + l.r + kU * (std::fabs(w.re) + kLog2 + std::fabs(l.re)) * 2.0 +
              kU * std::fabs(w.im + l.im) + 0x1p-54)};
  return csub(lw, lambda0_);
}

inline CBall TargetDensity::formNodeExponent(double y, NodeForm* form) const {
  // Delta = -y^2 + 2 i rho y, exact; W = W0 + Delta, real part rounded.
  double dre = -y * y;
  double dim = 2.0 * rho_ * y;
  if (second_ && modUp(dre, dim) <= kSecondTheta * a2lo_) {
    if (form) *form = NodeForm::kSecondOrder;
    return nodeSecond(dre, dim);
  }
  double wre = W0_ + dre;
  CBall W{wre, dim, kU * std::fabs(wre)};
  CBall w = csqrtUpper(W);
  CBall s = (W0_ >= 0.0) ? CBall{w.re + w0_, w.im, 0.0} : CBall{w.re, w.im + v_, 0.0};
  s.r = up(w.r + kU * l1(s.re, s.im));
  CBall delta = cdiv(CBall{dre, dim, 0.0}, s);
  if (lean_) {
    if (leanSecond_ && modUp(delta.re, delta.im) + delta.r <= 0.25) {
      if (form) *form = NodeForm::kLeanSecondOrder;
      return nodeLeanSecond(delta);
    }
    if (form) *form = NodeForm::kLean;
    // D = delta + log1p(sigma0 expm1(-2 delta)), delta = w - w0, and
    // 2 x Delta - b delta = delta (2 x delta + 4 x w0 - b), so
    // E = 2 x delta^2 + c1 delta - b log1p(sigma0 expm1(-2 delta)); the
    // principal log1p is the continuous branch (1 + e^{-2w} has positive real
    // part on Re w > 0).
    CBall em = cexpm1(CBall{-2.0 * delta.re, -2.0 * delta.im, 2.0 * delta.r});
    CBall L = clog1p(cmulReal(em, sigma0_));
    CBall d2 = cmul(delta, delta);
    CBall t1 = cmulReal(d2, RBall{2.0 * x_, 0.0});
    CBall t2 = cmulReal(delta, c1_);
    CBall t3 = cmulReal(L, RBall{b_, 0.0});
    return csub(cadd(t1, t2), t3);
  }
  if (form) *form = NodeForm::kDirect;
  CBall em = cexpm1(delta);
  CBall ems = cexpm1(CBall{-s.re, -s.im, s.r});
  CBall om{-ems.re, -ems.im, ems.r};  // 1 - e^{-s}
  CBall arg = cmul(cmul(em, om), invDen_);
  CBall D = clog1p(arg);
  bool useDirect = !(std::isfinite(D.r) && D.r < 0.25);
  if (!useDirect) {
    // The principal log1p is the continuous branch while Im w <= pi/2 (then
    // Im D lies in (Im w - pi/2, Im w + pi/2)); otherwise fix the branch
    // integer from the direct form.
    if (w.im + w.r >= 0.5 * kPi - 0.01) {
      CBall Dd = directD(w);
      if (!std::isfinite(Dd.r) || Dd.r > 1.0) {
        D.r = kInf;
      } else {
        double k = std::nearbyint((Dd.im - D.im) / (2.0 * kPi));
        double res = Dd.im - D.im - k * 2.0 * kPi;
        if (std::fabs(res) > 1.0) {
          D.r = kInf;
        } else if (k != 0.0) {
          double shift = k * 2.0 * kPi;
          D.im += shift;
          D.r = up(D.r + std::fabs(k) * 2.0 * 0x1p-52 + kU * std::fabs(D.im));
        }
      }
    }
  } else {
    D = directD(w);
  }
  // E = 2 x Delta - b D
  double ere2 = 2.0 * x_ * dre;
  double eim2 = 2.0 * x_ * dim;
  double bre = b_ * D.re;
  double bim = b_ * D.im;
  double ere = ere2 - bre;
  double eim = eim2 - bim;
  double r = b_ * D.r + kU * (l1(ere2, eim2) + l1(bre, bim) + l1(ere, eim));
  return CBall{ere, eim, up(r)};
}

inline void TargetDensity::lineSetup(double u, LineAgg& agg) const {
  agg = LineAgg{};
  agg.u = u;
  double u2 = u * u;
  // W_u = W0 + u^2 - rho^2 and A_j(u) = c'_j + W_u
  double Wu = W0_ + (u2 - rho2_);
  double eWu = 4.0 * kU * (std::fabs(W0_) + u2 + rho2_);
  if (!(Wu - eWu > -0.25 * kPiSquared)) return;
  auto Aj = [&](int j) { double h = j - 0.5; return kPiSquared * h * h + Wu; };
  auto kj = [&](double A) { return 2.0 * (A - 2.0 * u2) / (A * A); };
  double eA = eWu + 8.0 * kU * (std::fabs(Wu) + kPiSquared);
  int n0 = 0;
  double sumJ0 = 0.0, magJ0 = 0.0, errJ0 = 0.0;
  while (Aj(n0 + 1) - eA * (n0 + 1) * (n0 + 1) <= 2.0 * u2 * (1.0 + 4.0 * kU)) {
    double A = Aj(n0 + 1);
    double eAj = eA * (n0 + 1) * (n0 + 1);
    double Alo = A - eAj;
    if (!(Alo > 0.0)) return;
    double k = kj(A);
    sumJ0 += b_ * k;
    magJ0 += b_ * std::fabs(k);
    // |dk / dA| = |8 u^2 - 2 A| / A^3
    errJ0 += b_ * eAj * (8.0 * u2 + 2.0 * A + 2.0 * eAj) / (Alo * Alo * Alo);
    ++n0;
    if (n0 > 100000) return;
  }
  // kappa: g(A) = 2 (A - 2u^2) / A^2 rises on (2u^2, 4u^2) and falls past
  // 4u^2; take the max over J1's terms up to the first past 4u^2.
  double kappa = 0.0;
  for (int j = n0 + 1;; ++j) {
    double A = Aj(j);
    double Alo = A - eA * j * j;
    double Ahi = A + eA * j * j;
    // an upper bound of g on [Alo, Ahi]
    double g = 2.0 * (Ahi - 2.0 * u2) / (Alo * Alo) * (1.0 + 8.0 * kU);
    if (Alo <= 4.0 * u2 && Ahi >= 4.0 * u2) g = std::max(g, 0.25 / u2 * (1.0 + 4.0 * kU));
    kappa = std::max(kappa, g);
    if (Alo > 4.0 * u2) break;
    if (j > n0 + 100000) return;
  }
  double t1, t2;
  if (!sumsT(Wu, t1, t2)) return;
  // sum_J b k_j = 2b [T1 - 2 u^2 T2]; S = that minus J0's
  double tot = 2.0 * b_ * (t1 - 2.0 * u2 * t2);
  double totErr = 2.0 * b_ * (kTRelErr * (t1 + 2.0 * u2 * t2) +
                              (eWu + eA) * (t2 + 4.0 * u2 * t2 / (Wu + 0.25 * kPiSquared)));
  double S = tot - sumJ0;
  double SErr = totErr + 4.0 * kU * (std::fabs(tot) + magJ0) + errJ0;
  // C = b [log cosh sqrt(W0) - log cosh sqrt(W_u)]
  double eu;
  double lu = logCoshSqrt(Wu, eu);
  // W_u's own error moves log cosh sqrt by at most eWu T1-like: bound the
  // derivative tanh(r) / (2r) <= T1(W) <= T1 at Wu - eWu
  double d1, d2;
  if (!sumsT(Wu - eWu, d1, d2)) return;
  double C = b_ * (logCosh0_ - lu);
  double CErr = b_ * (logCosh0Err_ + eu + eWu * d1 * (1.0 + kTRelErr)) +
                4.0 * kU * b_ * (std::fabs(logCosh0_) + std::fabs(lu));
  agg.n0 = n0;
  agg.kappa = kappa;
  agg.s = std::max(0.0, S + SErr);
  agg.c = C + CErr;
  agg.valid = std::isfinite(agg.s) && std::isfinite(agg.c) && kappa > 0.0;
}

namespace detail {

/// |cosh w|^2 lower bound pieces for the target's line majorant: w =
/// sqrt(W(y)), W(y) = W0 + u^2 - rho^2 - y^2 + 2 i u y. Returns p - r and
/// q -+ r with r the root's ball radius.
struct PQ {
  double plo, qlo, qhi, reW, reWErr;
  bool ok;
};

/// log sinh(p) for p > 0, from below up to the final log's own rounding,
/// which the caller charges; past p = 20 as p - log 2 + log1p(-e^{-2p}), so
/// it holds beyond sinh's range of a double.
inline double logSinhLower(double p) {
  if (p <= 20.0) return std::log(std::sinh(p) * (1.0 - 2.0 * kLibRelErr));
  double v = (p - kLog2) + std::log1p(-std::exp(-2.0 * p));
  return v - 4.0 * kU * (p + 1.0);
}

inline PQ pqAt(double W0, double rho2, double u, double y) {
  double u2 = u * u;
  double reW = W0 + (u2 - rho2) - y * y;
  double reWErr = 4.0 * kU * (std::fabs(W0) + u2 + rho2 + y * y);
  double imW = 2.0 * u * y;
  if (y == 0.0 && reW - reWErr < 0.0) {
    // the root on the cut's side: p = 0, q = sqrt(-reW)
    double q = std::sqrt(std::max(0.0, -reW));
    double qe = std::sqrt(reWErr) + 4.0 * kU * q;
    return PQ{0.0, std::max(0.0, q - qe), q + qe, reW, reWErr, true};
  }
  CBall w = csqrtUpper(CBall{reW, imW, reWErr + kU * imW});
  if (!std::isfinite(w.r)) return PQ{0, 0, 0, reW, reWErr, false};
  return PQ{std::max(0.0, w.re - w.r), std::max(0.0, w.im - w.r), w.im + w.r, reW, reWErr, true};
}

}  // namespace detail

inline double TargetDensity::cellLogMajorDirect(double u, double ya, double yb) const {
  detail::PQ a = detail::pqAt(W0_, rho2_, u, ya);
  detail::PQ c = detail::pqAt(W0_, rho2_, u, yb);
  if (!a.ok || !c.ok) return kInf;
  double plo = std::min(a.plo, c.plo);
  double qlo = a.qlo;
  double qhi = c.qhi;
  double c2 = 0.0;  // past kTrigLimit too, where cos is not called
  if (qhi <= kTrigLimit && qhi - qlo < kPi) {
    // a zero of cos, (j + 1/2) pi, inside [qlo, qhi] puts the minimum at 0
    double j = std::ceil(qlo / kPi - 0.5 - 1e-12);
    bool hit = (j + 0.5) * kPi <= qhi * (1.0 + 1e-12) + 1e-12;
    if (!hit) {
      // (|cos| - u_L)_+^2: (A2s) bounds cos only absolutely past pi/2
      double ca = std::fabs(std::cos(qlo)) - kLibRelErr;
      double cb = std::fabs(std::cos(qhi)) - kLibRelErr;
      double cm = std::max(0.0, std::min(ca, cb));
      c2 = cm * cm * (1.0 - 4.0 * kU) - 1e-300;
      if (c2 < 0.0) c2 = 0.0;
    }
  }
  double m2c = 1.0 + c.reW - c.reWErr;
  double lm;
  if (plo > 20.0) {
    // |cosh w|^2 >= sinh^2 p, in logs: sinh^2 p leaves a double's range
    lm = 2.0 * detail::logSinhLower(plo);
    if (m2c > 0.0) lm = std::max(lm, std::log(m2c * (1.0 - 2.0 * kU)));
  } else {
    double sp = std::sinh(plo);
    double m2 = sp * sp * (1.0 - 4.0 * kLibRelErr) + c2;
    m2 = std::max(m2, m2c * (1.0 - 2.0 * kU));
    if (!(m2 > 0.0)) return kInf;
    lm = std::log(m2);
  }
  double v = b_ * (logCosh0_ - 0.5 * lm);
  return v + b_ * (logCosh0Err_ + kLibRelErr * std::fabs(lm)) +
         4.0 * kU * b_ * (std::fabs(logCosh0_) + 0.5 * std::fabs(lm)) + 0x1p-1000;
}

inline double TargetDensity::cellLogMajor(double u, double ya, double yb,
                                          const LineAgg& agg) const {
  double direct = cellLogMajorDirect(u, ya, yb);
  if (!agg.valid) return direct;
  double Yb = yb * yb;
  if (!(agg.kappa * Yb <= 0.5)) return direct;
  // Aggregated: C - sum_J0 (b/2) log(|z^2 + tau'^2|^2 / A_j^2) + (S/2) Y / (1 - kappa Y)
  double u2 = u * u;
  double Wu = W0_ + (u2 - rho2_);
  double tauBase = W0_ - rho2_;  // tau_j'^2 = c'_j + W0 - rho^2
  double eTau = 4.0 * kU * (std::fabs(W0_) + rho2_);
  double v = agg.c + 0.5 * agg.s * Yb / (1.0 - agg.kappa * Yb) * (1.0 + 8.0 * kU);
  double Ya = ya * ya;
  for (int j = 1; j <= agg.n0; ++j) {
    double h = j - 0.5;
    double cj = kPiSquared * h * h;
    double tau2 = cj + tauBase;
    double A = cj + Wu;
    double e = eTau + 8.0 * kU * (cj + std::fabs(tauBase));
    double m = GammaSumDensity::termMin(u2, Ya, Yb, tau2, e);
    if (!(m > 0.0)) return direct;
    double Ahi = A + e + 4.0 * kU * std::fabs(A);
    double lv = 2.0 * std::log(Ahi) - std::log(m);
    v += 0.5 * b_ * lv + b_ * kLibRelErr * (2.0 * std::fabs(std::log(Ahi)) + std::fabs(std::log(m)));
  }
  return std::min(direct, v + 4.0 * kU * std::fabs(v) + 0x1p-1000);
}

inline double TargetDensity::tailLogMajor(double u, double Y) const {
  // y >= Y on Re z = u: |cosh w| >= sinh p, p >= u Y / sqrt(Y^2 + s') when
  // s' > 0, p >= u when s' <= 0
  double sp = sPrime();
  double spUp = sp + 4.0 * kU * (rho2_ + std::fabs(W0_));
  double plo;
  if (spUp <= 0.0) {
    plo = u;
  } else {
    plo = u * Y / std::sqrt(Y * Y + spUp) * (1.0 - 4.0 * kU);
  }
  if (!(plo > 0.0)) return kInf;
  double ls = detail::logSinhLower(plo);
  double v = b_ * (logCosh0_ - ls);
  return v + b_ * (logCosh0Err_ + 2.0 * kLibRelErr * std::fabs(ls)) +
         4.0 * kU * b_ * (std::fabs(logCosh0_) + std::fabs(ls)) + 0x1p-1000;
}

inline double TargetDensity::j0TermsAt(double Y, const LineAgg& agg) const {
  // On the contour line every J0 term has A_j <= 2 rho^2 and so is at most 0;
  // its value -(b/2) log(((A - Y)^2 + 4 rho^2 Y) / A^2) bounded above.
  double tauBase = W0_ - rho2_;
  double eTau = 4.0 * kU * (std::fabs(W0_) + rho2_);
  double v = 0.0;
  for (int j = 1; j <= agg.n0; ++j) {
    double h = j - 0.5;
    double cj = kPiSquared * h * h;
    double tau2 = cj + tauBase;
    double A = cj + W0_;
    double e = eTau + 8.0 * kU * (cj + std::fabs(tauBase));
    double m = GammaSumDensity::termMin(rho2_, Y, Y, tau2, e);
    if (!(m > 0.0)) return 0.0;
    double Ahi = A + e + 4.0 * kU * std::fabs(A);
    double lv = 2.0 * std::log(Ahi) - std::log(m);
    double t = 0.5 * b_ * lv + b_ * kLibRelErr * (2.0 * std::fabs(std::log(Ahi)) + std::fabs(std::log(m)));
    v += std::min(0.0, t);
  }
  return v;
}

inline double TargetDensity::pointLog(double u, double y) const {
  // midpoint only: Re[2 x Delta_u - b D] + log |z|, Delta_u = u^2 - rho^2 - y^2 + 2 i u y
  double dre = u * u - rho2_ - y * y;
  double dim = 2.0 * u * y;
  CBall W{W0_ + dre, dim, 0.0};
  CBall w = csqrtUpper(W);
  CBall s = (W0_ >= 0.0) ? CBall{w.re + w0_, w.im, 0.0} : CBall{w.re, w.im + v_, 0.0};
  CBall delta = cdiv(CBall{dre, dim, 0.0}, CBall{s.re, s.im, 0.0});
  CBall em = cexpm1(CBall{delta.re, delta.im, 0.0});
  CBall ems = cexpm1(CBall{-s.re, -s.im, 0.0});
  CBall arg = cmul(cmul(em, CBall{-ems.re, -ems.im, 0.0}), CBall{invDen_.re, invDen_.im, 0.0});
  CBall D = clog1p(CBall{arg.re, arg.im, 0.0});
  if (!std::isfinite(D.r)) D = directD(CBall{w.re, w.im, 0.0});
  return 2.0 * x_ * dre - b_ * D.re + 0.5 * std::log(u * u + y * y);
}


inline double TargetDensity::farTail(double y0, double h) const {
  double lt = tailLogMajor(rho_, y0);
  if (!std::isfinite(lt)) return kInf;
  double g = -2.0 * x_ * y0 * y0;
  double e = lt + g + 4.0 * kLibRelErr * (std::fabs(lt) + std::fabs(g)) + 0x1p-1000;
  double f = (rho_ + y0) + (rho_ / y0 + 1.0) / (4.0 * x_ * h);
  return std::exp(e) * f * (1.0 + 2.0 * kLibRelErr + 8.0 * kU);
}

// ---------------------------------------------------------------------------
// GammaSumDensity implementation.

inline double GammaSumDensity::farTail(double y0, double h) const {
  const std::size_t n = shape_.size();
  double Amax = 0.0;
  for (std::size_t j = 0; j < n; ++j) Amax = std::max(Amax, tau2_[j] + tau2Err_[j] + rho2_);
  const double Yend = 2.0 * (Amax - 2.0 * rho2_) * (1.0 + 8.0 * kU);
  double Ya = y0 * y0 * (1.0 - 2.0 * kU);
  LogSumExpUpper acc;
  for (int blk = 0; blk < 2100; ++blk) {
    if (Ya >= Yend) {
      double ya = std::sqrt(Ya) * (1.0 - 2.0 * kU);
      double g = -2.0 * x_ * Ya;
      double lf = std::log((rho_ + ya) + (rho_ / ya + 1.0) / (4.0 * x_ * h));
      acc.add(g + lf + 4.0 * kLibRelErr * (std::fabs(g) + std::fabs(lf)) + 0x1p-1000);
      double v = acc.value();
      return std::exp(v) * (1.0 + 2.0 * kLibRelErr);
    }
    double Yb = std::min(2.0 * Ya, Yend);
    if (!(Yb > Ya)) Yb = Yend;
    // B(Y) <= Csw + slope Y on the block: switched factors (k_j Y_hi > 1/8)
    // at their minimum over the block, the others by
    // -log(1 - c) / 2 <= c / (2 (1 - 1/8)), c = k_j Y
    double Csw = 0.0, slope = 0.0, mag = 0.0;
    for (std::size_t j = 0; j < n; ++j) {
      double A = tau2_[j] + rho2_;
      double eA = tau2Err_[j] + kU * A;
      if (A + eA <= 2.0 * rho2_) continue;  // k_j <= 0: the factor is at most 1
      double Alo = A - eA;
      double kUp = 2.0 * (A + eA - 2.0 * rho2_) / (Alo * Alo) * (1.0 + 8.0 * kU);
      if (kUp * Yb <= 0.125) {
        slope += shape_[j] * kUp * (4.0 / 7.0) * (1.0 + 4.0 * kU);
      } else {
        double m = termMin(rho2_, Ya, Yb, tau2_[j], tau2Err_[j]);
        if (!(m > 0.0)) return kInf;
        double lm = std::log(m);
        double t = shape_[j] * (logA_[j] - 0.5 * lm + 0.5 * kLibRelErr * std::fabs(lm));
        Csw += t;
        mag += std::fabs(t);
      }
    }
    slope = slope * (1.0 + 2.0 * n * kU) - 2.0 * x_ * (1.0 - 2.0 * kU);
    double B = Csw + slope * (slope < 0.0 ? Ya : Yb);
    mag += std::fabs(slope) * Yb;
    double cnt = (std::sqrt(Yb) - std::sqrt(Ya)) / h + 2.0;
    double lc = std::log(cnt * (rho_ + std::sqrt(Yb)) * (1.0 + 8.0 * kU));
    acc.add(B + lc + 4.0 * kU * mag + kLibRelErr * std::fabs(lc) + 0x1p-1000);
    Ya = Yb;
  }
  return kInf;
}

inline double GammaSumDensity::termMin(double u2, double ylo, double yhi, double tau2,
                                       double tau2Err) {
  double A = u2 + tau2;
  double eA = tau2Err + 2.0 * kU * std::fabs(A);
  auto fLow = [&](double Y) {
    double d = std::fabs(A - Y);
    double dlo = std::max(0.0, d - eA - 2.0 * kU * (std::fabs(A) + Y));
    return (dlo * dlo + 4.0 * u2 * Y) * (1.0 - 8.0 * kU);
  };
  double V = tau2 - u2;
  double eV = tau2Err + 2.0 * kU * (std::fabs(tau2) + u2);
  bool finiteHi = std::isfinite(yhi);
  if (V + eV <= ylo) return fLow(ylo);
  if (finiteHi && V - eV >= yhi) return fLow(yhi);
  double m = fLow(ylo);
  if (finiteHi) m = std::min(m, fLow(yhi));
  return std::min(m, 4.0 * u2 * std::max(0.0, tau2 - tau2Err) * (1.0 - 4.0 * kU));
}

inline void GammaSumDensity::prepare(double x) {
  x_ = x;
  prepared_ = false;
  lead_ = Enclosure{};
  const std::size_t n = shape_.size();
  if (n == 0 || !(x > 0.0)) return;
  runEnd_ = 1;
  while (runEnd_ < n && shape_[runEnd_] == shape_[0]) ++runEnd_;

  // Saddle: g(t) = sum_j a_j / (mu_j + t) - x is convex and decreasing on
  // (-mu_1, inf); Newton from a point with g >= 0 rises monotonically to the
  // root. Any t0 > -mu_1 gives a valid contour.
  const double mu1 = rate_[0];
  double t = -mu1 + shape_[0] / x;
  if (!(mu1 + t > 0.0)) t = -mu1 * (1.0 - 0x1p-50);
  for (int it = 0; it < 100; ++it) {
    double g = -x, gp = 0.0;
    for (std::size_t j = 0; j < n; ++j) {
      double iv = 1.0 / (rate_[j] + t);
      g += shape_[j] * iv;
      gp -= shape_[j] * iv * iv;
    }
    double tn = t - g / gp;
    if (!(tn >= t)) break;
    bool done = tn - t <= 1e-13 * (mu1 + t);
    t = tn;
    if (done) break;
  }
  if (!(mu1 + t > 0.0)) return;
  t0_ = t;

  // Contour: T1 = (mu_1 + t0) / 2 = A_1(rho); rho^2 below it.
  double T1 = 0.5 * (mu1 + t0_);
  double target = std::max(T1 - 0.25 * kPiSquared, 0.5 * T1);
  rho_ = roundDown24(std::sqrt(target) * (1.0 - 4.0 * kU));
  rho2_ = rho_ * rho_;
  if (!(rho_ > 0.0)) return;

  vt_ = 0.0;
  for (std::size_t j = 0; j < n; ++j) {
    double s = rate_[j] + t0_;  // relative error at most u
    double iv = 1.0 / s;
    inv_[j] = iv;
    invRad_[j] = iv * (2.0 * kU + 0x1p-100);
    double la = std::log(0.5 * s);
    logA_[j] = la + kLibRelErr * std::fabs(la) + 1.01 * kU + 0x1p-1000;
    double tau2 = 0.5 * s - rho2_;
    tau2_[j] = tau2;
    tau2Err_[j] = kU * (0.5 * s) + kU * std::fabs(tau2) + 0x1p-1060;
    vt_ += shape_[j] * iv * iv;
  }

  // c0 = x - sum_j a_j / (mu_j + t0) in double-double: mu_j + t0 exact, each
  // quotient and product 15 u^2 + 2 u^2 of its term, the first addition
  // exact and each later one 3 u^2 of the partial sum (at most the whole, the
  // terms being positive), the final subtraction 3 u^2 of sum + x:
  // (17 + 3 n) u^2 (sum + x) in all, the factor (1 + n 2^-50) covering the
  // rounding of mag, the sum in double
  {
    dd::DD acc{0.0, 0.0};
    double mag = 0.0;
    for (std::size_t j = 0; j < n; ++j) {
      dd::DD sj = dd::twoSum(rate_[j], t0_);
      dd::DD q = dd::mul(dd::div(dd::DD{1.0, 0.0}, sj), shape_[j]);
      acc = dd::add(acc, q);
      mag += q.hi;
    }
    dd::DD c = dd::sub(dd::DD{x, 0.0}, acc);
    double c0 = c.hi + c.lo;
    const double ddErr = (17.0 + 3.0 * n) * 0x1p-106 * (mag + x) * (1.0 + n * 0x1p-50);
    c0_ = RBall{c0, up(kU * std::fabs(c0) + ddErr)};
  }

  // The lead x t0 - sum_j a_j log(1 + t0 / mu_j), each run of equal shapes as
  // a log of a double-double product rescaled by powers of two.
  dd::DD lead = dd::twoProd(x, t0_);
  double mag = std::fabs(lead.hi);
  double rad = 0.0;
  for (std::size_t from = 0; from < n;) {
    std::size_t to = from + 1;
    while (to < n && shape_[to] == shape_[from]) ++to;
    dd::DD p{1.0, 0.0};
    int e = 0;
    for (std::size_t j = from; j < to; ++j) {
      dd::DD num = dd::twoSum(rate_[j], t0_);
      p = dd::mul(p, dd::div(num, rate_[j]));
      int k;
      std::frexp(p.hi, &k);
      if (k > 256 || k < -256) {
        p = dd::ldexp(p, -k);
        e += k;
      }
    }
    dd::DD l = dd::log(p);
    if (e != 0) l = dd::add(l, dd::mul(dd::kLn2, static_cast<double>(e)));
    double a = shape_[from];
    lead = dd::sub(lead, dd::mul(l, a));
    double cnt = static_cast<double>(to - from);
    // each factor's division and product, 7 u^2; the log's bound; ln 2
    rad += a * (cnt * 8.0 * 0x1p-106 + dd::kLogRelErr * std::fabs(l.hi) +
                std::fabs(static_cast<double>(e)) * 0x1p-105);
    mag += a * std::fabs(l.hi);
    from = to;
  }
  rad += 16.0 * dd::kU2 * mag;
  double mid = lead.hi + (lead.lo + kLogTwoOverPi);
  rad += kU * std::fabs(mid) + 0x1p-55 + kU * std::fabs(lead.lo + kLogTwoOverPi);
  lead_ = Enclosure{mid, up(rad)};
  prepared_ = true;
}

inline CBall GammaSumDensity::nodeExponent(double y) const {
  // zeta_j = 2 Delta / (mu_j + t0), Delta exact; E = 2 x Delta - sum_j a_j
  // log1p(zeta_j) = 2 Delta c0 - sum_j a_j (log1p(zeta_j) - zeta_j), the
  // first-order terms summed exactly into c0.
  const double dre = -y * y;
  const double dim = 2.0 * rho_ * y;
  const double tre = 2.0 * dre;
  const double tim = 2.0 * dim;
  const double tmod = modUp(tre, tim);
  double ere = tre * c0_.m;
  double eim = tim * c0_.m;
  double r = tmod * c0_.r + kU * l1(ere, eim);
  const std::size_t n = shape_.size();
  for (std::size_t from = 0; from < n;) {
    std::size_t to = (from == 0) ? runEnd_ : from + 1;
    double lre = 0.0, lim = 0.0, lr = 0.0;
    for (std::size_t j = from; j < to; ++j) {
      double iv = inv_[j];
      CBall z{tre * iv, tim * iv, 0.0};
      z.r = tmod * invRad_[j] + kU * l1(z.re, z.im);
      CBall L = clog1pMinus(z);
      lre += L.re;
      lim += L.im;
      lr += L.r + kU * l1(lre, lim);
    }
    double a = shape_[from];
    double are = a * lre;
    double aim = a * lim;
    ere -= are;
    eim -= aim;
    // lr sums a run's terms (up to K of them): 1 + (n + 4) u for its rounding
    r += a * lr * (1.0 + (static_cast<double>(to - from) + 4.0) * kU) + kU * (l1(are, aim) + l1(ere, eim));
    from = to;
  }
  // r sums one term per run: 1 + (n + 4) u for its rounding
  return CBall{ere, eim, up(r * (1.0 + (static_cast<double>(n) + 4.0) * kU))};
}

inline void GammaSumDensity::lineSetup(double u, LineAgg& agg) const {
  agg = LineAgg{};
  agg.u = u;
  const double u2 = u * u;
  const double dlt = rho2_ - u2;  // A_j(rho) - A_j(u)
  const double edlt = kU * (std::fabs(dlt) + u2);
  const std::size_t n = shape_.size();
  int n0 = 0;
  double kappa = 0.0, S = 0.0, C = 0.0;
  for (std::size_t j = 0; j < n; ++j) {
    double a = shape_[j];
    double A = tau2_[j] + u2;
    double eA = tau2Err_[j] + kU * (std::fabs(A) + u2);
    double Alo = A - eA;
    if (!(Alo > 0.0)) return;
    double Ahi = A + eA;
    if (Alo <= 2.0 * u2 * (1.0 + 4.0 * kU)) {
      if (static_cast<int>(j) != n0) return;  // J0 must be a prefix
      ++n0;
    } else {
      double g = 2.0 * (Ahi - 2.0 * u2) / (Alo * Alo) * (1.0 + 8.0 * kU);
      if (Alo <= 4.0 * u2 && Ahi >= 4.0 * u2) g = std::max(g, 0.25 / u2 * (1.0 + 4.0 * kU));
      kappa = std::max(kappa, g);
      S += a * g * (1.0 + 2.0 * kU);
    }
    // log(A_j(rho) / A_j(u)) = log1p(dlt / A_j(u)), bounded above
    double arg = dlt / A;
    double argUp = (dlt + edlt) / Alo;
    if (argUp < 0.0) argUp = (dlt + edlt) / Ahi;
    argUp = argUp + kU * std::fabs(argUp);
    if (!(argUp > -1.0)) return;
    double lp = std::log1p(argUp);
    C += a * (lp + kLibRelErr * std::fabs(lp)) + kU * (std::fabs(C) + a * std::fabs(lp));
    (void) arg;
  }
  agg.n0 = n0;
  agg.kappa = kappa;
  agg.s = S * (1.0 + 2.0 * n * kU);
  agg.c = C + 0x1p-1000;
  agg.valid = std::isfinite(agg.s) && std::isfinite(agg.c) && kappa > 0.0;
}

inline double GammaSumDensity::perTermLogMajor(double u2, double ylo, double yhi) const {
  const std::size_t n = shape_.size();
  double v = 0.0, mag = 0.0;
  for (std::size_t j = 0; j < n; ++j) {
    double m = termMin(u2, ylo, yhi, tau2_[j], tau2Err_[j]);
    if (!(m > 0.0)) return kInf;
    double lm = std::log(m);
    double t = shape_[j] * (logA_[j] - 0.5 * lm + 0.5 * kLibRelErr * std::fabs(lm));
    v += t;
    mag += std::fabs(t);
  }
  return v + 4.0 * kU * mag + 0x1p-1000;
}

inline double GammaSumDensity::cellLogMajor(double u, double ya, double yb,
                                            const LineAgg& agg) const {
  const double u2 = u * u;
  const double Ya = ya * ya * (1.0 - 2.0 * kU);
  const double Yb = yb * yb * (1.0 + 2.0 * kU);
  if (agg.valid && agg.kappa * Yb <= 0.5) {
    double v = agg.c + 0.5 * agg.s * Yb / (1.0 - agg.kappa * Yb) * (1.0 + 8.0 * kU);
    double mag = std::fabs(v);
    for (int j = 0; j < agg.n0; ++j) {
      double m = termMin(u2, Ya, Yb, tau2_[j], tau2Err_[j]);
      if (!(m > 0.0)) return kInf;
      double A = tau2_[j] + u2;
      double Ahi = A + tau2Err_[j] + 2.0 * kU * (std::fabs(A) + u2);
      double la = std::log(Ahi);
      double lm = std::log(m);
      double t = shape_[j] * (la - 0.5 * lm + kLibRelErr * (std::fabs(la) + 0.5 * std::fabs(lm)));
      v += t;
      mag += std::fabs(t);
    }
    return v + 4.0 * kU * mag + 0x1p-1000;
  }
  return perTermLogMajor(u2, Ya, Yb);
}

inline double GammaSumDensity::tailLogMajor(double u, double Y) const {
  return perTermLogMajor(u * u, Y * Y * (1.0 - 2.0 * kU), kInf);
}

inline double GammaSumDensity::j0TermsAt(double Y, const LineAgg& agg) const {
  const double Ylo = Y * (1.0 - 2.0 * kU);
  const double Yhi = Y * (1.0 + 2.0 * kU);
  double v = 0.0;
  for (int j = 0; j < agg.n0; ++j) {
    double m = termMin(rho2_, Ylo, Yhi, tau2_[j], tau2Err_[j]);
    if (!(m > 0.0)) return kInf;
    double lm = std::log(m);
    double t = shape_[j] * (logA_[j] - 0.5 * lm + 0.5 * kLibRelErr * std::fabs(lm));
    t += 4.0 * kU * std::fabs(t);
    v += std::min(0.0, t);
  }
  return v;
}

inline double GammaSumDensity::pointLog(double u, double y) const {
  double dre = u * u - rho2_ - y * y;
  double dim = 2.0 * u * y;
  double v = 2.0 * x_ * dre;
  for (std::size_t j = 0; j < shape_.size(); ++j) {
    double zr = 2.0 * dre * inv_[j];
    double zi = 2.0 * dim * inv_[j];
    v -= 0.5 * shape_[j] * std::log1p(zr * (2.0 + zr) + zi * zi);
  }
  return v + 0.5 * std::log(u * u + y * y);
}

// ---------------------------------------------------------------------------
// The evaluator.

inline const LevelSettings& levelSettings(const TargetDensity&, int level) {
  return kLevelsF[level];
}
inline const LevelSettings& levelSettings(const GammaSumDensity&, int level) {
  return kLevelsQ[level];
}

namespace detail {

/// log of an upper bound on 2 int_0^inf |G(u + i y)| dy on the line Re z = u
/// (the edge line's integral of the absolute integrand, both halves):
/// cells on [0, Y] each bounded by its majorant at the cell's lower end of
/// e^{-2 x y^2} and upper end of |z|, then the tail past Y.
template <class F>
double lineLogMajor(const F& fam, const LevelSettings& s, double u, double Yinit,
                    EvalCounts* counts) {
  const double x = fam.point();
  const double rho = fam.rho();
  const double u2 = u * u;
  const double rho2 = rho * rho;
  const double pref = 2.0 * x * (u2 - rho2);
  const double prefErr = 6.0 * kU * 2.0 * x * (u2 + rho2);
  LineAgg agg;
  fam.lineSetup(u, agg);
  double Y = Yinit;
  double lt0 = fam.tailLogMajor(u, Y);
  if (!std::isfinite(lt0)) return kInf;
  double need = (pref + lt0 + 62.0) / (2.0 * x);
  if (need > Y * Y) Y = std::sqrt(need);
  int n0 = static_cast<int>(std::min<double>(s.cellsMax, std::max<double>(s.cellsMin, 10.0 * Y * std::sqrt(x))));
  const double dy = Y / n0;
  const double Yend = n0 * dy;

  LogSumExpUpper acc;
  auto cellTerm = [&](double ya, double yb) {
    double c = fam.cellLogMajor(u, ya, yb, agg);
    double g = -2.0 * x * ya * ya;
    double lz = 0.5 * std::log(u2 + yb * yb);
    double lw = std::log(yb - ya);
    double v = g + c + lz + lw;
    return v + 4.0 * kLibRelErr * (std::fabs(g) + std::fabs(c) + std::fabs(lz) + std::fabs(lw)) + 0x1p-1000;
  };
  if (s.maxDepth == 0) {
    for (int j = 0; j < n0; ++j) {
      double ya = j * dy;
      double yb = (j + 1 == n0) ? Yend : (j + 1) * dy;
      acc.add(cellTerm(ya, yb));
    }
    if (counts) counts->cells += n0;
  } else {
    // split a cell where its majorant passes the integrand's value at its
    // ends by more than e^2 and it is not negligible (a choice only)
    std::vector<double> pts(n0 + 1);
    double est = -kInf;
    for (int j = 0; j <= n0; ++j) {
      pts[j] = fam.pointLog(u, j * dy);
      if (std::isfinite(pts[j])) est = std::max(est, pts[j]);
    }
    est += std::log(Y);
    struct Cell { double ya, yb, pv; int depth; };
    std::vector<Cell> stack;
    stack.reserve(n0 + 4 * s.maxDepth);
    for (int j = n0 - 1; j >= 0; --j) {
      double yb = (j + 1 == n0) ? Yend : (j + 1) * dy;
      stack.push_back(Cell{j * dy, yb, std::max(pts[j], pts[j + 1]), 0});
    }
    while (!stack.empty()) {
      Cell c = stack.back();
      stack.pop_back();
      double m = cellTerm(c.ya, c.yb);
      if (counts) ++counts->cells;
      double w = std::log(c.yb - c.ya);
      if (c.depth < s.maxDepth && m - w > est - 40.0 - w && m - w - c.pv > 2.0) {
        double ym = 0.5 * (c.ya + c.yb);
        double pm = fam.pointLog(u, ym);
        double pv = std::isfinite(pm) ? std::max(c.pv, pm) : c.pv;
        stack.push_back(Cell{ym, c.yb, pv, c.depth + 1});
        stack.push_back(Cell{c.ya, ym, pv, c.depth + 1});
        continue;
      }
      acc.add(m);
    }
  }
  double lt = fam.tailLogMajor(u, Yend);
  double gt = -2.0 * x * Yend * Yend;
  double lg = std::log((u / Yend + 1.0) / (4.0 * x));
  acc.add(lt + gt + lg + 4.0 * kLibRelErr * (std::fabs(lt) + std::fabs(gt) + std::fabs(lg)) + 0x1p-1000);
  double v = acc.value();
  return kLog2 + pref + v + prefErr + 2.0 * kU * (std::fabs(pref) + std::fabs(v) + 1.0);
}

}  // namespace detail

/// The enclosure of log p(x) at one refinement level for a family prepared
/// at x; undecided (infinite radius) when the level's certificate does not
/// close.
template <class F>
Enclosure logDensity(const F& fam, int level, EvalCounts* counts = nullptr) {
  const LevelSettings& s = levelSettings(fam, level);
  const Enclosure lead = fam.lead();
  if (!lead.finite()) return Enclosure{};
  const double x = fam.point();
  const double rho = fam.rho();
  const double vt = fam.tiltedVariance();
  if (!(vt > 0.0) || !(rho > 0.0)) return Enclosure{};
  const double cEst = 8.0 * vt * rho * rho;
  const double sEst = std::sqrt(kPi / (8.0 * vt));
  const double yInit = std::max(std::sqrt(44.0 / cEst), 8.0 / std::sqrt(x));
  const double logEps = std::log(sEst) - s.targetBits * kLog2;

  // The edge lines and the step from their bounds: on a line at distance a
  // the discretization error is at most M / (e^{2 pi a / h} - 1), so
  // h = 2 pi a / log(1 + 2 M / eps) on each side's best line. A line's
  // distance is capped at 4 / sqrt(x): log M grows about as 2 x a^2, so
  // farther lines only shrink h (a choice; any distance inside the strip is
  // valid).
  const double aCap = 4.0 / std::sqrt(x);
  double logMp[4], aP[4], logMm[6], aM[6];
  double hPlus = 0.0, hMinus = 0.0;
  for (int i = 0; i < s.numPlus; ++i) {
    double u = rho * s.fracPlus[i] <= aCap ? rho * (1.0 - s.fracPlus[i]) : rho - aCap;
    aP[i] = rho - u;  // exact: u >= rho / 2
    logMp[i] = detail::lineLogMajor(fam, s, u, yInit, counts);
    if (std::isfinite(logMp[i])) {
      double v = logMp[i] - logEps;
      double d = v > 30.0 ? v + kLog2 : std::log1p(2.0 * std::exp(v));
      hPlus = std::max(hPlus, 2.0 * kPi * aP[i] / d);
    }
  }
  for (int i = 0; i < s.numMinus; ++i) {
    double a0 = std::min(s.aMinus[i] < 0.0 ? -s.aMinus[i] * rho : s.aMinus[i], aCap);
    double u = rho + a0;
    aM[i] = (u - rho) - 2.0 * kU * u;
    logMm[i] = detail::lineLogMajor(fam, s, u, yInit, counts);
    if (std::isfinite(logMm[i]) && aM[i] > 0.0) {
      double v = logMm[i] - logEps;
      double d = v > 30.0 ? v + kLog2 : std::log1p(2.0 * std::exp(v));
      hMinus = std::max(hMinus, 2.0 * kPi * aM[i] / d);
    }
  }
  if (!(hPlus > 0.0) || !(hMinus > 0.0)) return Enclosure{};
  const double h = roundDownStep(std::min(hPlus, hMinus) * (1.0 - 0x1p-40));
  if (counts) counts->h = h;

  auto sideBound = [&](const double* logM, const double* a, int n) {
    double best = kInf;
    for (int i = 0; i < n; ++i) {
      if (!std::isfinite(logM[i]) || !(a[i] > 0.0)) continue;
      double arg = 2.0 * kPi * a[i] / h * (1.0 - 4.0 * kU);
      // log(e^arg - 1) from below
      double le = arg > 1.0 ? arg + std::log1p(-std::exp(-arg)) : std::log(std::expm1(arg));
      le -= kLibRelErr * (std::fabs(le) + 2.0) + 4.0 * kU * arg;
      double v = logM[i] - le;
      best = std::min(best, std::exp(v + kLibRelErr * std::fabs(v)) * (1.0 + 2.0 * kLibRelErr));
    }
    return best;
  };
  const double Ed = sideBound(logMp, aP, s.numPlus) + sideBound(logMm, aM, s.numMinus);
  if (!std::isfinite(Ed)) return Enclosure{};

  // The truncation's pieces on the contour line (the monotone tail of the
  // aggregated majorant) and the depth they need the main sum to reach.
  LineAgg agg0;
  fam.lineSetup(rho, agg0);
  bool corOk = false;
  double Y1 = 0.0, delta = 0.0, yReq = 0.0;
  if (agg0.valid && agg0.s < 4.0 * x * (1.0 - 16.0 * kU)) {
    const double S = agg0.s;
    const double kappa = agg0.kappa;
    if (S < 2.0 * x * (1.0 - 16.0 * kU)) {
      Y1 = (1.0 - std::sqrt(S / (2.0 * x))) / kappa;
    } else {
      Y1 = 0.5 * (1.0 - std::sqrt(S / (4.0 * x))) / kappa;
    }
    Y1 *= 1.0 - 0x1p-30;
    double om = (1.0 - kappa * Y1) * (1.0 - 4.0 * kU);
    delta = 2.0 * x * (1.0 - kU) - 0.5 * S / (om * om) * (1.0 + 6.0 * kU);
    if (om > 0.0 && delta > 0.0) {
      corOk = true;
      yReq = 0.5 * (-rho + std::sqrt(rho * rho + 2.0 / delta)) * (1.0 + 0x1p-40) + 0x1p-1000;
    }
  }
  const double yW = 0.5 * (-rho + std::sqrt(rho * rho + 1.0 / x)) * (1.0 + 0x1p-40);
  const double yStop = std::max(1.0 / std::sqrt(x), corOk ? yReq : 0.0);

  // The main sum: h [G(0) + 2 sum_k Re G(k h)], G(0) = rho.
  dd::DD sum{rho, 0.0};
  double rad = 0.0, ddErr = 0.0, absSum = rho;
  long k = 0;
  for (;;) {
    ++k;
    if (k >= s.maxNodes) return Enclosure{};
    const double y = k * h;
    CBall E = fam.nodeExponent(y);
    if (!std::isfinite(E.r) || !std::isfinite(E.re)) return Enclosure{};
    CBall G = cmul(cexp(E), CBall{rho, y, 0.0});
    sum = dd::add(sum, 2.0 * G.re);
    ddErr += std::fabs(sum.hi);
    rad += 2.0 * G.r;
    double gabs = modUp(G.re, G.im) + G.r;
    absSum += 2.0 * gabs;
    if (k > 4 && gabs < 0x1p-61 * absSum && y > yStop && (k + 1) * h >= yStop) break;
  }
  const long N = k;
  if (counts) counts->nodes += N;
  dd::DD sh = dd::mul(sum, h);
  const double sHat = sh.hi + sh.lo;
  // rad and ddErr are sums of N nonnegative terms: their roundings are
  // charged as 1 + (N + 4) u, past what up() covers
  const double gN = 1.0 + (static_cast<double>(N) + 4.0) * kU;
  double rRound = up(h * rad * gN + h * ddErr * dd::kU2 * gN + 4.0 * dd::kU2 * h * std::fabs(sum.hi) +
                     kU * std::fabs(sHat));
  if (!(sHat > 0.0)) return Enclosure{};
  const double epsT = std::ldexp(sHat, -s.targetBits);

  // Truncation.
  double Et = kInf;
  if (corOk) {
    const double y1 = (N + 1) * h;
    const double Y = y1 * y1;
    if (Y < Y1) {
      const double S = agg0.s;
      const double kappa = agg0.kappa;
      double j0 = fam.j0TermsAt(Y, agg0);
      double phi = -2.0 * x * Y * (1.0 - 2.0 * kU) + agg0.c + j0 +
                   0.5 * S * Y / ((1.0 - kappa * Y) * (1.0 - 4.0 * kU)) * (1.0 + 6.0 * kU);
      phi += 4.0 * kU * (2.0 * x * Y + std::fabs(agg0.c) + std::fabs(j0) + S * Y) + 0x1p-1000;
      double b1 = std::exp(phi) * (1.0 + 2.0 * kLibRelErr) *
                  ((rho + y1) + (rho / y1 + 1.0) / (2.0 * delta * h)) * (1.0 + 8.0 * kU);
      double yp = std::sqrt(Y1) * (1.0 - 4.0 * kU);
      double b2 = fam.farTail(std::max(yp, y1), h);
      Et = 2.0 * h * (b1 + b2) * (1.0 + 4.0 * kU);
    } else {
      Et = 2.0 * h * fam.farTail(y1, h) * (1.0 + 4.0 * kU);
    }
    if (counts) counts->tailPath = 1;
  }
  if (!(Et <= epsT)) {
    // node by node, with the monotone tail checked every 16 nodes
    double tot = 0.0;
    double T = kInf;
    long kk = N;
    for (;;) {
      ++kk;
      if (kk - N > 400000 || kk >= s.maxNodes) break;
      const double y = kk * h;
      if ((kk - N) % 16 == 1 && y >= yW) {
        double t = fam.farTail(y, h);
        if (t <= 0.0625 * epsT) {
          T = t;
          break;
        }
      }
      CBall E = fam.nodeExponent(y);
      if (!std::isfinite(E.r)) break;
      double g = std::exp(E.re + E.r) * (1.0 + 2.0 * kLibRelErr) * modUp(rho, y);
      tot += g * (1.0 + 2.0 * kU);
    }
    if (counts) {
      counts->truncationNodes += static_cast<std::size_t>(kk - N);
      counts->tailPath = 2;
    }
    // tot sums up to 4e5 nonnegative terms: 1 + (n + 4) u for its rounding
    const double gTot = 1.0 + (static_cast<double>(kk - N) + 4.0) * kU;
    double e2 = 2.0 * h * (tot * gTot + T) * (1.0 + 4.0 * kU);
    Et = std::min(Et, e2);
  }
  if (!std::isfinite(Et)) return Enclosure{};

  const double R = up(rRound + Ed + Et);
  if (!(sHat > R)) return Enclosure{};
  const double ls = std::log(sHat);
  const double e = R / sHat * (1.0 + 2.0 * kU);
  const double radS = e / (1.0 - e) * (1.0 + 4.0 * kU) + kLibRelErr * std::fabs(ls);
  const double mid = lead.mid + ls;
  return Enclosure{mid, up(lead.rad + radS + kU * std::fabs(mid))};
}

/// The enclosure intersected over levels 0 through level.
template <class F>
Enclosure logDensityThrough(const F& fam, int level, EvalCounts* counts = nullptr) {
  Enclosure e;
  for (int l = 0; l <= level; ++l) e = intersect(e, logDensity(fam, l, counts));
  return e;
}

// ---------------------------------------------------------------------------
// The proposal: q = sum_{k <= K} Ga(b, r_k) + Ga(alpha, beta), r_k the
// target's rates d_k = 2 pi^2 (k - 1/2)^2 + psi^2 / 2 in binary64 with r_1
// rounded down (so r_1 < d_1), and (alpha, beta) matching the mean and
// variance of the remainder sum_{k > K} Ga(b, d_k).

namespace detail {

/// d_k in binary64 in a fixed order of operations.
inline double targetRate(int k, double halfPsiSquared) {
  double h = k - 0.5;
  // unfused, so the rates are the same doubles on every build
  return dd::detail::opaque(((2.0 * kPi) * kPi) * (h * h)) + halfPsiSquared;
}

/// sum_{k > K} d_k^-n, n = 1 or 2: direct to K + 128, then the midpoint
/// Euler-Maclaurin formula with the g' and g''' terms (relative error below
/// 1e-13).
inline double tailPowerSum(int K, double sigma, int n) {
  const int M = K + 128;
  const double a = (2.0 * kPi) * kPi;
  double s = 0.0;
  for (int k = M; k > K; --k) {
    double d = targetRate(k, sigma);
    s += (n == 1) ? 1.0 / d : 1.0 / (d * d);
  }
  // g(s') = (sigma + a s'^2)^-n at s' = t - 1/2; the remainder from t = M + 1/2
  const double s0 = M;
  const double G = sigma + a * s0 * s0;
  double integral;
  if (sigma == 0.0) {
    integral = (n == 1) ? 1.0 / (a * s0) : 1.0 / (3.0 * a * a * s0 * s0 * s0);
  } else {
    double eps = sigma / (a * s0 * s0);
    double at = std::atan(std::sqrt(sigma / a) / s0) / std::sqrt(a * sigma);
    if (n == 1) {
      integral = at;
    } else if (eps >= 0.1) {
      integral = (at - s0 / G) / (2.0 * sigma);
    } else {
      // (1 / (a^2 s0^3)) sum_m (-1)^m (m + 1) eps^m / (2m + 3)
      double t = 0.0;
      for (int m = 20; m >= 0; --m) t = (m + 1.0) / (2.0 * m + 3.0) - eps * t;
      integral = t / (a * a * s0 * s0 * s0);
    }
  }
  const double nn = n;
  const double g1 = -2.0 * nn * a * s0 * std::pow(G, -nn - 1.0);
  const double g3 = 12.0 * nn * (nn + 1.0) * a * a * s0 * std::pow(G, -nn - 2.0) -
                    8.0 * nn * (nn + 1.0) * (nn + 2.0) * a * a * a * s0 * s0 * s0 * std::pow(G, -nn - 3.0);
  return s + integral + g1 / 24.0 - 7.0 / 5760.0 * g3;
}

/// log cosh(a) for a >= 0.
inline double logCosh(double a) { return a - kLog2 + std::log1p(std::exp(-2.0 * a)); }

}  // namespace detail

/// D(psi, K), the K rule's closed form in binary64:
/// -log(d_1 / (2 pi cosh(psi / 2))) + sum_{k=2}^K log1p(-d_1 / d_k)
/// + (m^2 / v) log1p(-d_1 / beta), m and v the remainder's tail sums.
inline double ruleD(double psi, int K) {
  const double sigma = (0.5 * psi) * psi;
  const double d1 = detail::targetRate(1, sigma);
  double s = 0x1.d67f1c864beb5p+0 + detail::logCosh(0.5 * std::fabs(psi)) - std::log(d1);
  for (int k = 2; k <= K; ++k) s += std::log1p(-d1 / detail::targetRate(k, sigma));
  const double m = detail::tailPowerSum(K, sigma, 1);
  const double v = detail::tailPowerSum(K, sigma, 2);
  const double beta = m / v;
  return s + (m * m / v) * std::log1p(-d1 / beta);
}

/// The K rule's search limit.
inline constexpr int kMaxRuleTerms = 1 << 20;

/// The smallest K with b D(psi, K) <= tol: a guess from D's leading order,
/// clamped to [1, 2^20] before its cast, then an exponential search and
/// bisection (D decreasing in K). A K whose D is not finite fails. -1 when
/// no K up to 2^20 passes, or b, psi or psi^2 / 2 is not finite or b is not
/// positive.
inline int ruleK(double b, double psi, double tol = 0.01) {
  if (!(b > 0.0) || !std::isfinite(b) || !std::isfinite(psi)) return -1;
  const double sigma = (0.5 * psi) * psi;
  if (!std::isfinite(sigma)) return -1;
  const double d1 = detail::targetRate(1, sigma);
  const double pi6 = kPiSquared * kPiSquared * kPiSquared;
  const double guessD = std::ceil(std::pow(b * d1 * d1 * d1 * 0.0037 / (tol * pi6), 0.2));
  const int guess = guessD >= 1.0 ? static_cast<int>(std::min(guessD, double{kMaxRuleTerms})) : 1;
  auto passes = [&](int K) {
    const double D = ruleD(psi, K);
    return std::isfinite(D) && b * D <= tol;
  };
  int lo, hi;  // lo fails (or 0), hi passes
  if (passes(guess)) {
    hi = guess;
    int step = 1;
    lo = hi - step;
    while (lo >= 1 && passes(lo)) {
      hi = lo;
      step *= 2;
      lo = hi - step;
    }
    if (lo < 1) lo = 0;
  } else {
    lo = guess;
    int step = 1;
    for (;;) {
      if (lo >= kMaxRuleTerms) return -1;
      hi = std::min(lo + step, kMaxRuleTerms);
      if (passes(hi)) break;
      lo = hi;
      step *= 2;
    }
  }
  while (hi - lo > 1) {
    int mid = lo + (hi - lo) / 2;
    if (mid >= 1 && passes(mid)) hi = mid; else lo = mid;
  }
  return hi;
}

/// The proposal's number of terms where the K rule finds none.
inline constexpr int kCappedTerms = 1024;

/// One row's proposal for PG(b, psi).
class Proposal {
 public:
  Proposal() = default;
  Proposal(double b, double psi, int K = 0) { build(b, psi, K); }

  /// Builds the proposal at K when positive, else at the rule's K, else, where
  /// the rule finds none, at the cap. The proposal is invalid where b is not
  /// positive and finite, psi^2 / 2 is not finite, or the guard fails: alpha
  /// and beta finite, alpha > 0 and beta > r_1. An invalid proposal draws NaN
  /// and its step is a close call.
  void build(double b, double psi, int K = 0) {
    b_ = b;
    psi_ = std::fabs(psi);
    const double sigma = (0.5 * psi_) * psi_;
    valid_ = b > 0.0 && std::isfinite(b) && std::isfinite(sigma);
    K_ = K > 0 ? K : (valid_ ? ruleK(b, psi_) : -1);
    if (K_ < 1 && valid_) K_ = kCappedTerms;
    if (valid_) {
      rates_.resize(K_ + 1);
      shapes_.assign(K_ + 1, b);
      for (int k = 1; k <= K_; ++k) rates_[k - 1] = detail::targetRate(k, sigma);
      // r_1 below d_1: the rate's relative rounding error is at most about
      // 3.7 u, so a reduction by 2^-50 = 8 u clears it
      rates_[0] *= 1.0 - 0x1p-50;
      const double m = detail::tailPowerSum(K_, sigma, 1);
      const double v = detail::tailPowerSum(K_, sigma, 2);
      alpha_ = b * m * m / v;
      beta_ = m / v;
      shapes_[K_] = alpha_;
      rates_[K_] = beta_;
      valid_ = std::isfinite(alpha_) && std::isfinite(beta_) && alpha_ > 0.0 && beta_ > rates_[0];
    }
    if (!valid_) {
      K_ = 0;
      rates_.assign(1, kNaN);
      shapes_.assign(1, b);
      alpha_ = beta_ = kNaN;
    }
  }

  /// False where b or psi is out of range or the guard fails.
  bool valid() const { return valid_; }
  double shape() const { return b_; }
  double psi() const { return psi_; }
  int numTerms() const { return K_; }
  double rate(int k) const { return rates_[k]; }
  double alpha() const { return alpha_; }
  double beta() const { return beta_; }
  const double* shapes() const { return shapes_.data(); }
  const double* rates() const { return rates_.data(); }

  /// A draw: sum_k Ga(b, 1) / r_k + Ga(alpha, 1) / beta, K + 1 gammas in order.
  double draw(ext_rng* rng) const {
    if (!valid_) return kNaN;
    double s = 0.0;
    for (int k = 0; k < K_; ++k) s += ext_rng_simulateGamma(rng, b_, 1.0) / rates_[k];
    return s + ext_rng_simulateGamma(rng, alpha_, 1.0) / beta_;
  }

  /// The proposal's density family.
  void density(GammaSumDensity& q) const { q.setParameters(shapes_.data(), rates_.data(), K_ + 1); }

 private:
  double b_ = 1.0;
  double psi_ = 0.0;
  int K_ = 0;
  bool valid_ = false;
  double alpha_ = 0.0;
  double beta_ = 0.0;
  std::vector<double> rates_;
  std::vector<double> shapes_;
};

}  // namespace pgdensity
}  // namespace bartcore

#endif  // BARTCORE_PGDENSITY_HPP
