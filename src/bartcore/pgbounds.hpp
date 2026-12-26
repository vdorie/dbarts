#ifndef BARTCORE_PGBOUNDS_HPP
#define BARTCORE_PGBOUNDS_HPP

// Proven closed-form bounds on the Polya-Gamma density f = PG(b, psi) and on
// the step's proposal q, evaluated in binary64 interval arithmetic.
//
// g = f_0 / a_0 is the PG(b, 0) density over the first term of its left
// alternating series,
//
//   a_0(x) = 2^(b - 1) b (2 pi x^3)^(-1/2) exp(-b^2 / (8x)),
//
// and lies in (0, 1] at every b > 0 and x > 0. Its enclosures come from the
// left series bracketed from its least valid term and from the target's
// bounds at psi 0.
//
// f and q are each a gamma plus an independent sum of gammas: f has the
// first term Ga(b, C), C = pi^2 / 2 + psi^2 / 2, and the rest Ga(b, d_k +
// psi^2 / 2), k >= 2; q has Ga(b, r_1) and the rest Ga(b, r_k), 2 <= k <= K,
// and Ga(alpha, beta). Each density is its first term's times a constant M
// times a factor rho, which is bounded from the gaps to the first rate. The
// log weight W = log f - log q is bounded directly, with no log-gamma and no
// term growing in x on its upper side.
//
// A real value is held in an Interval: every operation rounds to nearest and
// widens its result one double outward, and the library's log, log1p and exp
// are taken within 2^-51 relative of a normal result and 2^-1074 absolutely
// below one, so an interval holding the true operands holds the true result.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>

#include <external/random.h>

#include "pgdensity.hpp"

namespace bartcore {
namespace pgdensity {

/// log(2 pi), the nearest double.
inline constexpr double kLog2Pi = 0x1.d67f1c864beb5p+0;
/// log(2 pi) / 2, the nearest double.
inline constexpr double kHalfLog2Pi = 0x1.d67f1c864beb5p-1;
/// pi^2 / 2, the nearest double.
inline constexpr double kHalfPiSquared = 0x1.3bd3cc9be45dep+2;
/// 3 pi^2, the nearest double.
inline constexpr double kThreePiSquared = 0x1.d9bdb2e9d68cep+4;
/// 3 pi^2 / 2, the nearest double.
inline constexpr double kThreeHalvesPiSquared = 0x1.d9bdb2e9d68cep+3;
/// log(2 pi^2), the nearest double.
inline constexpr double kLog2PiSquared = 0x1.7dc6108a63039p+1;
/// phi_f = -sum_{k >= 2} log(1 - 3 / (2k(k - 1))) = 2.18851833..., the nearest
/// double: the cumulant of the target's remainder at 3 pi^2 per unit shape.
inline constexpr double kPhiF = 0x1.18215e5f7878dp+1;
/// 2 pi^2, the nearest double.
inline constexpr double kTwoPiSquared = 0x1.3bd3cc9be45dep+4;
/// c_2 = (pi^2 / 3 - 3) / 2, the nearest double: half the sum over k >= 2 of
/// 1 / (k (k - 1))^2.
inline constexpr double kC2 = 0x1.28d3312983e99p-3;
/// The minimum of log Gamma on (0, inf), at z = 1.4616..., the nearest double.
inline constexpr double kLogGammaMin = -0x1.f19b9bcc38a42p-4;

/// A closed interval [lo, hi] of extended doubles holding a real value, with
/// lo < +inf and hi > -inf.
struct Interval {
  double lo;
  double hi;
};

namespace interval {

/// The next double below v: a lower bound on any real that rounds to v
/// under round to nearest, overflow included (+inf steps down to the largest
/// double).
inline double nextDown(double v) { return std::nextafter(v, -kInf); }
/// The next double above v: an upper bound on any real that rounds to v,
/// the mirror image of nextDown.
inline double nextUp(double v) { return std::nextafter(v, kInf); }

/// The whole line: no information on either side.
inline constexpr Interval kWhole{-kInf, kInf};

/// An exact double.
inline Interval point(double v) { return Interval{v, v}; }
/// A constant given as its nearest double.
inline Interval constant(double v) { return Interval{nextDown(v), nextUp(v)}; }

/// [lo, hi], or the whole line where either end is NaN (an operation on
/// infinities of opposite sign).
inline Interval checked(double lo, double hi) {
  if (std::isnan(lo) || std::isnan(hi))
    return kWhole;
  return Interval{lo, hi};
}

/// a + b, each end rounded to nearest and stepped one double outward.
inline Interval add(Interval a, Interval b) {
  return checked(nextDown(a.lo + b.lo), nextUp(a.hi + b.hi));
}
/// a - b, each end rounded to nearest and stepped one double outward.
inline Interval sub(Interval a, Interval b) {
  return checked(nextDown(a.lo - b.hi), nextUp(a.hi - b.lo));
}

/// a b from the four products of the ends, the least and the largest
/// stepped one double outward; the whole line where a product is NaN (0
/// times an infinity).
inline Interval mul(Interval a, Interval b) {
  const double p[4] = {a.lo * b.lo, a.lo * b.hi, a.hi * b.lo, a.hi * b.hi};
  double lo = p[0], hi = p[0];
  for (double v : p) {
    if (std::isnan(v))
      return kWhole;
    lo = std::min(lo, v);
    hi = std::max(hi, v);
  }
  return Interval{nextDown(lo), nextUp(hi)};
}

/// a / b for b not holding 0; the whole line otherwise.
inline Interval div(Interval a, Interval b) {
  if (!(b.lo > 0.0 || b.hi < 0.0))
    return kWhole;
  const double p[4] = {a.lo / b.lo, a.lo / b.hi, a.hi / b.lo, a.hi / b.hi};
  double lo = p[0], hi = p[0];
  for (double v : p) {
    if (std::isnan(v))
      return kWhole;
    lo = std::min(lo, v);
    hi = std::max(hi, v);
  }
  return Interval{nextDown(lo), nextUp(hi)};
}

/// The widening of the library's l = F(v) for a bound on F(v), F one of log,
/// log1p and exp, l within u_L = 2^-51 relative of a normal result and
/// 2^-1074 absolutely below one: c = (u_L + u + 2^-98) |l| + 2^-1000. |F(v)|
/// <= |l| / (1 - u_L), so c covers l's error with u |l| to spare, less
/// second-order terms (at most 27 u^2 |l|, below 2^-98 |l|), and that covers
/// the rounding of l +- c (at most u (|l| + c)); 2^-1000 covers the absolute
/// error and the rounding below the normal range. So l +- c rounded to
/// nearest is on its side of F(v).
inline constexpr double kLibraryWiden = kLibRelErr + kU + 0x1p-98; // exact

/// An upper bound on F(v) from the library's l = F(v).
inline double libraryUp(double l) {
  if (std::isnan(l))
    return kInf;
  if (l == kInf)
    return kInf;
  return l + kLibraryWiden * std::fabs(l) + 0x1p-1000;
}
/// A lower bound on F(v) from the library's l = F(v), the mirror image; an
/// overflowed l stands for a result above (1 - 2^-51) times the largest
/// double.
inline double libraryDown(double l) {
  if (std::isnan(l))
    return -kInf;
  if (l == kInf)
    return nextDown(std::numeric_limits<double>::max() * (1.0 - 0x1p-50));
  return l - kLibraryWiden * std::fabs(l) - 0x1p-1000;
}

/// log of an interval: -inf below where it reaches 0; no information where
/// its upper end is not positive, which no valid enclosure of a positive
/// value has.
inline Interval log(Interval a) {
  if (!(a.hi > 0.0))
    return kWhole;
  return Interval{
    a.lo > 0.0 ? libraryDown(std::log(a.lo)) : -kInf,
    libraryUp(std::log(a.hi))
  };
}
/// log1p of an interval: -inf below where it reaches -1; no information where
/// its upper end is at most -1.
inline Interval log1p(Interval a) {
  if (!(a.hi > -1.0))
    return kWhole;
  return Interval{
    a.lo > -1.0 ? libraryDown(std::log1p(a.lo)) : -kInf,
    libraryUp(std::log1p(a.hi))
  };
}
/// exp of an interval, its lower end clamped at 0.
inline Interval exp(Interval a) {
  return Interval{
    std::max(0.0, libraryDown(std::exp(a.lo))),
    libraryUp(std::exp(a.hi))
  };
}

/// The negation of an interval, exact.
inline Interval neg(Interval a) { return Interval{-a.hi, -a.lo}; }

/// The square of an interval, [0, max^2] when it holds 0.
inline Interval square(Interval a) {
  const double m = std::min(std::fabs(a.lo), std::fabs(a.hi));
  const double M = std::max(std::fabs(a.lo), std::fabs(a.hi));
  if (a.lo <= 0.0 && 0.0 <= a.hi)
    return Interval{0.0, nextUp(M * M)};
  return Interval{std::max(0.0, nextDown(m * m)), nextUp(M * M)};
}

/// The intersection of two enclosures of one value; the whole line when they
/// do not meet, which no two valid enclosures do.
inline Interval meet(Interval a, Interval b) {
  const double lo = std::max(a.lo, b.lo), hi = std::min(a.hi, b.hi);
  if (!(lo <= hi))
    return kWhole;
  return Interval{lo, hi};
}

/// \p a widened by \p widen > 0 on each side, rounded outward: the test-only
/// setting that provokes close calls; \p a itself at 0.
inline Interval widened(Interval a, double widen) {
  if (!(widen > 0.0))
    return a;
  return Interval{nextDown(a.lo - widen), nextUp(a.hi + widen)};
}

/// The evaluator's enclosure (m, r) as [m - r, m + r] rounded outward; the
/// whole line when m or r is not finite.
inline Interval enclosure(const Enclosure& e) {
  if (!e.finite())
    return kWhole;
  return Interval{nextDown(e.mid - e.rad), nextUp(e.mid + e.rad)};
}

} // namespace interval

// ---------------------------------------------------------------------------
// The decision on a uniform.

/// 32-bit words from an ext_rng: the Mersenne Twister's uniform is w 2^-32
/// exactly (the zero fixup floors back to 0), so u 2^32 recovers the word.
/// Only that algorithm gives uniform words.
struct ExtRngWordSource {
  ext_rng* rng;
  std::uint32_t operator()() {
    return static_cast<std::uint32_t>(
      ext_rng_simulateContinuousUniform(rng) * 4294967296.0
    );
  }
};

/// A decision's thresholds on the log of a ratio r tested against a uniform
/// U: accept from accept up, reject from reject down. accept = min(0, an
/// upper bound on log U+) and reject = a lower bound on log U-, so an accept
/// has r >= 1 or r >= U+ > U, a reject has r <= U- <= U, and reject < accept.
struct Thresholds {
  double accept;
  double reject;
};

/// A uniform known to lie in [lower, upper) = [k 2^-53, (k + 1) 2^-53).
struct UniformInterval {
  std::uint64_t k = 0;
  double lower() const { return std::ldexp(static_cast<double>(k), -53); }
  double upper() const { return std::ldexp(static_cast<double>(k + 1), -53); }
  /// An upper bound on log(upper()).
  double logUpperUp() const { return interval::libraryUp(std::log(upper())); }
  /// A lower bound on log(lower()); -inf at k = 0.
  double logLowerDown() const {
    if (k == 0)
      return -kInf;
    return interval::libraryDown(std::log(lower()));
  }
  /// The thresholds of a test against this uniform.
  Thresholds thresholds() const {
    return Thresholds{std::min(0.0, logUpperUp()), logLowerDown()};
  }
};

/// A uniform interval from two words: the first word's 32 bits and the
/// second's top 21.
template <class WordSource>
UniformInterval drawUniformInterval(WordSource& words) {
  const std::uint64_t w1 = words();
  const std::uint64_t w2 = words();
  return UniformInterval{(w1 << 21) | (w2 >> 11)};
}

/// A decision's verdict: the proposal accepted, rejected, or neither
/// certified, which the caller keeps as a close call.
enum class Verdict { accept, reject, undecided };

/// The verdict on log r from an enclosure of it: accept when its lower end
/// reaches t.accept, reject when its upper end is at most t.reject. A
/// one-sided enclosure decides on its finite side.
inline Verdict decide(Interval logRatio, const Thresholds& t) {
  if (logRatio.lo >= t.accept)
    return Verdict::accept;
  if (logRatio.hi <= t.reject)
    return Verdict::reject;
  return Verdict::undecided;
}

/// The upper end of log(1 + sum_i e^(t_i)) from upper ends t_i of the logs of
/// nonnegative terms: log1p of the sum when every t_i <= 0, else
/// M + log(e^-M + sum_i e^(t_i - M)) with M the largest.
template <std::size_t N> double logOnePlusSumUp(const double (&t)[N]) {
  using namespace interval;
  double M = t[0];
  for (double v : t)
    M = std::max(M, v);
  if (M == kInf)
    return kInf;
  if (M <= 0.0) {
    Interval s = point(0.0);
    for (double v : t)
      s = add(s, exp(point(v)));
    return log1p(s).hi;
  }
  Interval s = exp(point(-M));
  for (double v : t)
    s = add(s, exp(sub(point(v), point(M))));
  return add(point(M), log(s)).hi;
}

namespace detail {

/// Stirling's series to k = 7 at a double z >= 10: log Gamma(z) is between
/// S_7(z) + t_8(z) and S_7(z), the remainder having the sign of the first
/// term left out, t_8(z) = B_16 / (240 z^15) < 0 (DLMF 5.11(ii)).
inline Interval stirling(double z) {
  using namespace interval;
  // B_2k / (2k (2k - 1)), k = 1..7, as exact quotients of integers
  static constexpr double num[7] = {1.0, -1.0, 1.0, -1.0, 1.0, -691.0, 1.0};
  static constexpr double den[7] =
    {12.0, 360.0, 1260.0, 1680.0, 1188.0, 360360.0, 156.0};
  const Interval Z = point(z);
  Interval s = sub(mul(sub(Z, point(0.5)), log(Z)), Z);
  s = add(s, constant(kHalfLog2Pi));
  const Interval inv = div(point(1.0), Z);
  const Interval inv2 = mul(inv, inv);
  Interval power = inv;
  for (int k = 0; k < 7; ++k) {
    s = add(s, mul(div(point(num[k]), point(den[k])), power));
    power = mul(power, inv2);
  }
  const Interval t8 = mul(div(point(-3617.0), point(122400.0)), power);
  return Interval{add(s, t8).lo, s.hi};
}

} // namespace detail

/// An enclosure of log Gamma(b) for every finite double b > 0, from log alone:
/// Stirling's series to k = 7 at b >= 10, shifted up past 10 by the recurrence
/// below it, and [2^1023, +inf) from 2^1014.
inline Interval logGamma(double b) {
  using namespace interval;
  if (b >= 0x1p1014)
    return Interval{0x1p1023, kInf};
  if (b >= 10.0)
    return detail::stirling(b);
  const int N = 11 - static_cast<int>(std::floor(b));
  const double s = b + N;
  Interval r{
    detail::stirling(std::max(10.0, nextDown(s))).lo,
    detail::stirling(nextUp(s)).hi
  };
  r = sub(r, log(point(b)));
  for (int j = 1; j < N; ++j)
    r = sub(r, log(add(point(b), point(j))));
  return r;
}

/// log a_0(x) = (b - 1) log 2 + log b - log(2 pi) / 2 - (3/2) log x - b^2 /
/// (8x).
inline Interval logLeadTerm(double b, double x) {
  using namespace interval;
  const Interval B = point(b), X = point(x);
  Interval r = mul(sub(B, point(1.0)), constant(kLog2));
  r = add(r, log(B));
  r = sub(r, constant(kHalfLog2Pi));
  r = sub(r, mul(point(1.5), log(X)));
  return sub(r, div(mul(B, B), mul(point(8.0), X)));
}

/// L_f(x) at psi 0: b log(2 pi) + (b - 1) log x - (pi^2 / 2) x - log Gamma(b),
/// the log of the gamma density Ga(b, pi^2 / 2) times (4 / pi)^b.
inline Interval logGammaLeadPsi0(double b, double x) {
  using namespace interval;
  const Interval B = point(b), X = point(x);
  Interval r = mul(B, constant(kLog2Pi));
  r = add(r, mul(sub(B, point(1.0)), log(X)));
  r = sub(r, mul(constant(kHalfPiSquared), X));
  return sub(r, logGamma(b));
}

/// The upper end of log rho_f(x) at 0 < b < 1, (iv) of bounds.tex's theorem
/// "The target's bounds" in log form:
/// log(1 + kappa b / (2 pi^2 x) + E) with kappa = 2 (2^(1 - b) - 1),
/// E = x 2^-b Lambda / (2b) exp(b phi_f - (3/2) pi^2 x) and Lambda =
/// 2 pi^2 (2/b + 1)(2/b + 2), each term's log formed as a sum, so nothing
/// overflows at any b > 0 or x up to the largest double.
inline double logRhoFUpperSmall(double b, double x) {
  using namespace interval;
  const Interval B = point(b), X = point(x);
  const Interval logB = log(B), logX = log(X);
  const Interval kappa = mul(
    point(2.0),
    sub(exp(mul(sub(point(1.0), B), constant(kLog2))), point(1.0))
  );
  Interval logS = add(log(kappa), logB);
  logS = sub(sub(logS, constant(kLog2PiSquared)), logX);
  Interval logLambda = add(constant(kLog2PiSquared), log(add(point(2.0), B)));
  logLambda = sub(
    add(logLambda, log(add(point(2.0), mul(point(2.0), B)))),
    mul(point(2.0), logB)
  );
  Interval logE = sub(logX, mul(B, constant(kLog2)));
  logE = add(logE, logLambda);
  logE = sub(logE, add(constant(kLog2), logB));
  logE = add(logE, mul(B, constant(kPhiF)));
  logE = sub(logE, mul(constant(kThreeHalvesPiSquared), X));
  const double t[2] = {logS.hi, logE.hi};
  return logOnePlusSumUp(t);
}

/// An enclosure of log g(x) from the target's bounds at psi 0, its upper end
/// valid at every x > 0: at b >= 1, f_0 <= (4 / pi)^b Ga(b, pi^2 / 2); below
/// 1, that times rho_f's bound logRhoFUpperSmall. Its lower end, at b <= 1 and
/// x > b phi_f / (3 pi^2) only (-inf elsewhere), from
/// f_0 >= (4 / pi)^b Ga(b, pi^2 / 2) (1 - exp(b phi_f - 3 pi^2 x)).
inline Interval logGClosed(double b, double x) {
  using namespace interval;
  const Interval r = sub(logGammaLeadPsi0(b, x), logLeadTerm(b, x));
  const Interval B = point(b), X = point(x);
  Interval out{-kInf, r.hi};
  if (b <= 1.0) {
    const Interval exponent =
      sub(mul(B, constant(kPhiF)), mul(constant(kThreePiSquared), X));
    if (exponent.hi < 0.0)
      out.lo = add(r, log1p(sub(point(0.0), exp(exponent)))).lo;
  }
  if (b >= 1.0)
    return out;
  out.hi = add(point(r.hi), point(logRhoFUpperSmall(b, x))).hi;
  return out;
}

/// The left series of g, sum_n (-1)^n t_n with t_0 = 1 and
///
///   t_n = a_n / a_0 = prod_{k=1}^{n-1} (b + k) / n! * (2n + b)
///         * exp(-n (n + b) / (2x)),
///
/// bracketing g by its partial sums S_N from the least valid index on: at
/// x <= x_L(b) = (b + 1) / (2 log(max(1, b)(1 + 2/b))) every N >= 0, else
/// every N >= m - 1 for an m >= 1 with x <= (m + 1)(2m + b) / (2b), the odd
/// sums below g and the even above it. Each term is formed in log form,
/// accumulated so that no difference of large log-gammas is formed.
class LeftSeries {
public:
  /// The series' term budget: no bracket is formed past it.
  static constexpr int kMaxTerms = 64;

  /// Prepares the series at (b, x); false when no partial sum within the
  /// budget is a valid bound.
  bool start(double b, double x) {
    using namespace interval;
    b_ = b;
    x_ = x;
    n_ = 0;
    sum_ = point(1.0);
    logProduct_ = point(0.0);
    magnitude_ = 1.0;
    lower_ = 0.0;
    upper_ = 1.0;
    stalled_ = false;
    first_ = firstValidIndex(b, x);
    return first_ <= kMaxTerms;
  }

  /// True once the budget is spent or a valid term fell below the sum's
  /// rounding, past which no further term moves the bracket.
  bool done() const { return stalled_ || n_ >= kMaxTerms; }

  /// Forms the next term and takes the new partial sum as a bound when its
  /// index is valid. Requires !done().
  void next() {
    using namespace interval;
    ++n_;
    const Interval B = point(b_), N = point(n_);
    if (n_ >= 2)
      logProduct_ = sub(add(logProduct_, log(add(B, point(n_ - 1)))), log(N));
    Interval logTerm = add(logProduct_, log(add(mul(point(2.0), N), B)));
    logTerm = sub(logTerm, div(mul(N, add(N, B)), mul(point(2.0), point(x_))));
    const Interval term = exp(logTerm);
    sum_ = (n_ % 2 != 0) ? sub(sum_, term) : add(sum_, term);
    if (n_ >= first_) {
      if (n_ % 2 != 0)
        lower_ = std::max(lower_, sum_.lo);
      else
        upper_ = std::min(upper_, sum_.hi);
    }
    magnitude_ += term.hi;
    stalled_ = n_ > first_ && term.hi <= kU * magnitude_;
  }

  /// A lower bound on g (0 until an odd partial sum is valid).
  double lower() const { return lower_; }
  /// An upper bound on g (at most 1).
  double upper() const { return upper_; }
  /// The terms formed past t_0.
  int terms() const { return n_; }

  /// The least valid index: 0 where x <= x_L(b) or x <= 1 + 2/b (m = 0 or
  /// 1), else m - 1 for the least m >= 2 whose condition holds as certified,
  /// starting from the closed form's
  /// ceil((-(b + 2) + sqrt((b + 2)^2 + 8b(2x - 1))) / 4). Past the budget,
  /// kMaxTerms + 1.
  static int firstValidIndex(double b, double x) {
    using namespace interval;
    const Interval B = point(b);
    const Interval logArg =
      log(mul(point(std::max(1.0, b)), add(point(1.0), div(point(2.0), B))));
    const Interval xL = div(add(B, point(1.0)), mul(point(2.0), logArg));
    if (x <= xL.lo)
      return 0;
    auto holds = [&](double m) {
      return x <= div(
                    mul(point(m + 1.0), add(point(2.0 * m), B)),
                    mul(point(2.0), B)
                  )
                    .lo;
    };
    if (holds(1.0))
      return 0;
    const double guess = std::ceil(
      0.25 * (-(b + 2.0) +
              std::sqrt((b + 2.0) * (b + 2.0) + 8.0 * b * (2.0 * x - 1.0)))
    );
    double m = std::max(2.0, guess);
    if (!(m <= kMaxTerms + 1.0))
      return kMaxTerms + 1;
    while (m > 2.0 && holds(m - 1.0))
      m -= 1.0;
    while (!holds(m)) {
      m += 1.0;
      if (m > kMaxTerms + 1.0)
        return kMaxTerms + 1;
    }
    return static_cast<int>(m) - 1;
  }

private:
  double b_ = 1.0;
  double x_ = 1.0;
  int n_ = 0;
  int first_ = 0;
  Interval sum_{1.0, 1.0};
  Interval logProduct_{0.0, 0.0};
  double magnitude_ = 1.0;
  double lower_ = 0.0;
  double upper_ = 1.0;
  bool stalled_ = false;
};

// ---------------------------------------------------------------------------
// The target with psi, and the step's proposal.

/// lambda(|psi| / 2) = log cosh(|psi| / 2), as a - log 2 + log1p(e^(-2a)).
inline Interval logHalfCosh(double absPsi) {
  using namespace interval;
  const Interval a = absPsi > 0x1p-1000 ? point(0.5 * absPsi)
                                        : Interval{0.0, nextUp(0.5 * absPsi)};
  return add(sub(a, constant(kLog2)), log1p(exp(mul(point(-2.0), a))));
}

/// C = pi^2 / 2 + psi^2 / 2, the rate of the target's first term.
inline Interval firstTargetRate(double absPsi) {
  using namespace interval;
  const Interval P = point(absPsi);
  return add(constant(kHalfPiSquared), mul(mul(point(0.5), P), P));
}

/// An enclosure of log rho_f(x) = log f(x) - L_f(x), which does not depend on
/// psi, at every b > 0 and x > 0. Its lower end: (b - 1) log(1 - mu / x) at
/// b >= 2 and log(1 - mu / x) at 1 <= b < 2, where x > mu = b / (2 pi^2);
/// at b <= 1, log(1 - exp(b phi_f - 3 pi^2 x)) where the exponent is below 0;
/// -inf elsewhere. Its upper end: -b (y - c_2 y^2) capped at 0, y = (b - 1) /
/// (2 pi^2 x), at b >= 1; logRhoFUpperSmall below 1.
inline Interval logRhoF(double b, double x) {
  using namespace interval;
  const Interval B = point(b), X = point(x);
  double lo = -kInf;
  if (b >= 1.0) {
    const Interval r = div(div(B, constant(kTwoPiSquared)), X);
    if (r.hi < 1.0) {
      const Interval l = log1p(neg(r));
      lo = (b >= 2.0 ? mul(sub(B, point(1.0)), l) : l).lo;
    }
  }
  if (b <= 1.0) {
    const Interval e =
      exp(sub(mul(B, constant(kPhiF)), mul(constant(kThreePiSquared), X)));
    if (e.hi < 1.0)
      lo = std::max(lo, log1p(neg(e)).lo);
  }
  if (b < 1.0)
    return Interval{lo, logRhoFUpperSmall(b, x)};
  const Interval y = div(sub(B, point(1.0)), mul(constant(kTwoPiSquared), X));
  const Interval q = sub(y, mul(mul(constant(kC2), y), y));
  return Interval{lo, std::min(0.0, neg(mul(B, q)).hi)};
}

/// An enclosure of log f(x) from the left series where its first term is a
/// valid bound, x <= x_L(b) or x <= 1 + 2/b; the whole line elsewhere. log a_0
/// + b lambda(|psi| / 2) - sigma x is taken in completed-square form,
///
///   -log 2 + log b - log(2 pi) / 2 - (3/2) log x + b log1p(e^-|psi|)
///     - (b - 2 |psi| x)^2 / (8x),
///
/// b - 2 |psi| x rounded once by a fused multiply-add, so no two large terms
/// cancel near the mean at large b |psi|; to it is added the log of the
/// series' bracket on g.
inline Interval logLeftSquare(double b, double absPsi, double x) {
  using namespace interval;
  const double twoX = 2.0 * x;
  if (!std::isfinite(twoX) || LeftSeries::firstValidIndex(b, x) != 0)
    return kWhole;
  const double d = std::fma(-absPsi, twoX, b);
  const Interval D{nextDown(d), nextUp(d)};
  const Interval B = point(b), X = point(x);
  Interval l = sub(sub(log(B), constant(kLog2)), constant(kHalfLog2Pi));
  l = sub(l, mul(point(1.5), log(X)));
  l = add(l, mul(B, log1p(exp(point(-absPsi)))));
  l = sub(l, div(square(D), mul(point(8.0), X)));
  LeftSeries series;
  series.start(b, x);
  while (!series.done())
    series.next();
  return add(l, log(Interval{series.lower(), series.upper()}));
}

/// A lower bound on log Gamma(z) for every z in A, A.lo > 0: at the end
/// nearer the minimizer z = 1.4616..., or the minimum when A may hold it.
inline double logGammaLower(Interval A) {
  if (A.lo >= 1.47)
    return logGamma(A.lo).lo;
  if (A.hi <= 1.46)
    return logGamma(A.hi).lo;
  return interval::nextDown(kLogGammaMin);
}

/// An upper bound on log Gamma(z) for every z in A, at the larger of its ends'
/// (log Gamma is convex); +inf where A is not a positive finite interval.
inline double logGammaUpper(Interval A) {
  if (!(A.lo > 0.0) || !(A.hi < kInf))
    return kInf;
  return std::max(logGamma(A.lo).hi, logGamma(A.hi).hi);
}

/// An upper bound on log sup_{t >= t0} t^(A - 1) e^(-d t) for every A in the
/// interval A, t0 > 0 and d > 0: the value at t0, and where A may exceed 1
/// and t0 lies left of (A - 1) / d also the global maximum, whose log
/// c log(c / d) - c, c = A - 1, is convex with 0 at c = 0, so at most the
/// larger of 0 and its value at c's upper end.
inline double logSupPowerExp(Interval A, double t0, double d) {
  using namespace interval;
  const double atT0 =
    sub(mul(sub(A, point(1.0)), log(point(t0))), mul(point(d), point(t0))).hi;
  if (A.hi <= 1.0)
    return atT0;
  const Interval c = point(nextUp(A.hi - 1.0));
  if (t0 >= div(c, point(d)).hi)
    return atT0;
  const double h = sub(mul(c, sub(log(c), log(point(d)))), c).hi;
  return std::max(atT0, std::max(0.0, h));
}

/// The closed-form bounds of one row's step, from its proposal's own doubles:
/// log f and log q at a point, the log weight W = log f - log q, and W's
/// upper ends at draws of 0 and +inf. q is Ga(b, r_1) plus the remainder
/// Ga(b, r_k), 2 <= k <= K, and Ga(alpha, beta), with gaps delta_j = r_j -
/// r_1 to the first rate; the bounds hold for a proposal passing its guard,
/// where every gap's interval is positive, and are invalid otherwise.
class StepBounds {
public:
  /// Forms the bounds' constants for prop, O(K) library calls.
  void build(const Proposal& prop);

  /// False where the proposal is invalid or a gap is not certainly positive.
  bool valid() const { return valid_; }

  /// log f(x): L_f + log rho_f, met with the left series' form.
  Interval logTarget(double x) const;

  /// log q(x): L_q + log rho_q, met with the finite sum's bounds over all
  /// K + 1 terms and the lower bound from the remainder's mass below x / 2.
  Interval logProposal(double x) const;

  /// log rho_q(x) = log q(x) - L_q(x): below, (b - 1) log(1 - mu_q / x) at b
  /// >= 2 and log(1 - mu_q / x) at 1 <= b < 2 where x > mu_q, and at b <= 1
  /// log(1 - exp(Phi_q(tau_q) - tau_q x)) where the exponent is below 0;
  /// above, -Psi_q((b - 1) / x) capped at 0 at b >= 1, and below 1 the log
  /// of 1 + kappa mu_q / x + E_q.
  Interval logRhoProposal(double x) const;

  /// W(x) = b D-hat - (C - r_1) x + log rho_f(x) - log rho_q(x), with
  /// 0 < (C - r_1) x <= 14 u C x.
  Interval logWeight(double x) const;

  /// An upper bound on W(Y) for every Y in (0, 2^-1000], the true draws a
  /// computed 0 stands for; +inf where 2^-1000 exceeds b^2 / (8 (max(A, 1) +
  /// 1/2)), A the proposal's total shape.
  double logWeightAtZeroUp() const;

  /// An upper bound on W(Y) for every Y at least the largest double, the
  /// true draws a computed +inf stands for.
  double logWeightAtInfinityUp() const;

private:
  /// Psi_q(s) = sum_j a_j log(1 + s / delta_j).
  Interval psiSum(Interval s) const;
  double logRhoProposalUpperSmall(double x) const;
  double logProposalLeftLower(double x) const;

  bool valid_ = false;
  double b_ = 1.0;
  double absPsi_ = 0.0;
  double alpha_ = 0.0;
  int K_ = 0;
  std::vector<double> rates_;  // r_1, ..., r_K, beta
  std::vector<Interval> gaps_; // r_2 - r_1, ..., r_K - r_1, beta - r_1
  double gapMin_ = 0.0;        // the smallest gap's lower end
  double tau_ = 0.0;           // tau_q = (3/4) gapMin_
  double lambdaQ_ = 0.0;       // an upper bound on max_j delta_j - tau_q
  double rateMax_ = 0.0;
  Interval logGammaB_{0.0, 0.0};
  Interval logGammaShapePlusOne_[2]{{0.0, 0.0}, {0.0, 0.0}}; // b, alpha
  Interval lambda_{0.0, 0.0}; // log cosh(|psi| / 2)
  Interval c_{0.0, 0.0};      // C
  Interval logR1_{0.0, 0.0};
  Interval mu_{0.0, 0.0};              // mu_q
  Interval logM_{0.0, 0.0};            // log M_q
  Interval phi_{0.0, 0.0};             // Phi_q(tau_q)
  Interval shapeRemainder_{0.0, 0.0};  // A_J = (K - 1) b + alpha
  Interval shapeTotal_{0.0, 0.0};      // A_J + b
  Interval logProductGaps_{0.0, 0.0};  // log prod_j delta_j^a_j
  Interval logProductRates_{0.0, 0.0}; // log prod over all K + 1 terms
  Interval bDHat_{0.0, 0.0};
};

inline void StepBounds::build(const Proposal& prop) {
  using namespace interval;
  valid_ = prop.valid();
  if (!valid_)
    return;
  b_ = prop.shape();
  absPsi_ = prop.psi();
  alpha_ = prop.alpha();
  K_ = prop.numTerms();
  rates_.assign(prop.rates(), prop.rates() + K_ + 1);
  const Interval B = point(b_), A = point(alpha_);
  const Interval R1 = point(rates_[0]);
  gaps_.resize(K_);
  gapMin_ = kInf;
  double gapMax = 0.0;
  for (int j = 0; j < K_; ++j) {
    gaps_[j] = sub(point(rates_[j + 1]), R1);
    if (!(gaps_[j].lo > 0.0)) {
      valid_ = false;
      return;
    }
    gapMin_ = std::min(gapMin_, gaps_[j].lo);
    gapMax = std::max(gapMax, gaps_[j].hi);
  }
  tau_ = 0.75 * gapMin_;
  lambdaQ_ = nextUp(gapMax - tau_);
  rateMax_ = *std::max_element(rates_.begin() + 1, rates_.end());

  // the remainder's sums, the K - 1 terms of shape b first, then alpha's
  const Interval T = point(tau_);
  Interval inv = point(0.0), logRatio = point(0.0), logGap = point(0.0);
  Interval chernoff = point(0.0), logRate = log(R1);
  for (int j = 0; j + 1 < K_; ++j) {
    const Interval logGapJ = log(gaps_[j]);
    const Interval logRateJ = log(point(rates_[j + 1]));
    inv = add(inv, div(point(1.0), gaps_[j]));
    logRatio = add(logRatio, sub(logRateJ, logGapJ));
    logGap = add(logGap, logGapJ);
    chernoff = add(chernoff, log1p(neg(div(T, gaps_[j]))));
    logRate = add(logRate, logRateJ);
  }
  const Interval gapBeta = gaps_[K_ - 1];
  const Interval logGapBeta = log(gapBeta);
  const Interval logBeta = log(point(rates_[K_]));
  mu_ = add(mul(B, inv), div(A, gapBeta));
  logM_ = add(mul(B, logRatio), mul(A, sub(logBeta, logGapBeta)));
  logProductGaps_ = add(mul(B, logGap), mul(A, logGapBeta));
  phi_ = neg(add(mul(B, chernoff), mul(A, log1p(neg(div(T, gapBeta))))));
  logProductRates_ = add(mul(B, logRate), mul(A, logBeta));
  shapeRemainder_ = add(mul(point(K_ - 1.0), B), A);
  shapeTotal_ = add(shapeRemainder_, B);

  logGammaB_ = logGamma(b_);
  logGammaShapePlusOne_[0] = add(logGammaB_, log(B));
  logGammaShapePlusOne_[1] = add(logGamma(alpha_), log(A));
  lambda_ = logHalfCosh(absPsi_);
  c_ = firstTargetRate(absPsi_);
  logR1_ = log(R1);
  bDHat_ = sub(mul(B, sub(add(lambda_, constant(kLog2Pi)), logR1_)), logM_);
}

inline Interval StepBounds::psiSum(Interval s) const {
  using namespace interval;
  Interval sum = point(0.0);
  for (int j = 0; j + 1 < K_; ++j)
    sum = add(sum, log1p(div(s, gaps_[j])));
  return add(
    mul(point(b_), sum),
    mul(point(alpha_), log1p(div(s, gaps_[K_ - 1])))
  );
}

inline Interval StepBounds::logTarget(double x) const {
  using namespace interval;
  const Interval B = point(b_), X = point(x);
  Interval L = mul(B, add(lambda_, constant(kLog2Pi)));
  L = add(L, mul(sub(B, point(1.0)), log(X)));
  L = sub(sub(L, mul(c_, X)), logGammaB_);
  const Interval rho = logRhoF(b_, x);
  const Interval closed{
    rho.lo > -kInf ? nextDown(L.lo + rho.lo) : -kInf,
    rho.hi < kInf ? nextUp(L.hi + rho.hi) : kInf
  };
  return meet(closed, logLeftSquare(b_, absPsi_, x));
}

inline double StepBounds::logRhoProposalUpperSmall(double x) const {
  using namespace interval;
  const Interval B = point(b_), X = point(x);
  const Interval logX = log(X), logB = log(B);
  const Interval kappa = mul(
    point(2.0),
    sub(exp(mul(sub(point(1.0), B), constant(kLog2))), point(1.0))
  );
  // kappa mu_q / x; kappa > 0 below shape 1, its lower end possibly not
  const Interval logS = sub(add(log(kappa), log(mu_)), logX);
  // t0 at or below x / 2: x / 2 rounds up only at a subnormal x
  double t0 = 0.5 * x;
  if (2.0 * t0 != x)
    t0 = nextDown(t0);
  if (!(t0 > 0.0))
    return kInf;
  const double logSup = logSupPowerExp(shapeRemainder_, t0, gapMin_);
  Interval logE = sub(sub(logX, mul(B, constant(kLog2))), logB);
  logE = add(logE, logProductGaps_);
  logE = sub(add(logE, point(logSup)), point(logGammaLower(shapeRemainder_)));
  const double t[2] = {logE.hi, logS.hi};
  double hi = logOnePlusSumUp(t);
  // the Fourier form where the remainder's total shape is certainly at least 2
  if (shapeRemainder_.lo >= 2.0) {
    Interval logF = sub(logX, mul(B, constant(kLog2)));
    logF = add(logF, log(point(lambdaQ_)));
    logF = sub(sub(logF, constant(kLog2)), logB);
    logF = add(logF, phi_);
    logF = sub(logF, mul(mul(point(0.5), point(tau_)), X));
    const double tF[2] = {logF.hi, logS.hi};
    hi = std::min(hi, logOnePlusSumUp(tF));
  }
  return hi;
}

inline Interval StepBounds::logRhoProposal(double x) const {
  using namespace interval;
  const Interval B = point(b_), X = point(x);
  double lo = -kInf;
  if (b_ >= 1.0) {
    const Interval r = div(mu_, X);
    if (r.hi < 1.0) {
      const Interval l = log1p(neg(r));
      lo = (b_ >= 2.0 ? mul(sub(B, point(1.0)), l) : l).lo;
    }
  }
  if (b_ <= 1.0) {
    const Interval e = exp(sub(phi_, mul(point(tau_), X)));
    if (e.hi < 1.0)
      lo = std::max(lo, log1p(neg(e)).lo);
  }
  if (b_ < 1.0)
    return Interval{lo, logRhoProposalUpperSmall(x)};
  const Interval s = div(sub(B, point(1.0)), X);
  return Interval{lo, std::min(0.0, neg(psiSum(s)).hi)};
}

inline double StepBounds::logProposalLeftLower(double x) const {
  using namespace interval;
  const Interval B = point(b_), X = point(x);
  auto logH = [&](Interval y) {
    Interval l = add(mul(B, logR1_), mul(sub(B, point(1.0)), log(y)));
    return sub(sub(l, mul(point(rates_[0]), y)), logGammaB_);
  };
  const double hMin = std::min(logH(mul(X, point(0.5))).lo, logH(X).lo);
  if (!(hMin > -kInf))
    return -kInf;
  const Interval s = div(X, point(2.0 * K_));
  Interval total = point(hMin);
  for (int j = 0; j < K_; ++j) {
    const bool last = j + 1 == K_;
    const Interval a = point(last ? alpha_ : b_);
    const Interval ls = mul(point(rates_[j + 1]), s);
    const Interval term = sub(mul(a, log(ls)), ls);
    total =
      add(total, sub(term, point(logGammaShapePlusOne_[last ? 1 : 0].hi)));
  }
  return total.lo;
}

inline Interval StepBounds::logProposal(double x) const {
  using namespace interval;
  const Interval B = point(b_), X = point(x), logX = log(X);
  Interval L = add(mul(B, logR1_), mul(sub(B, point(1.0)), logX));
  L = sub(sub(L, mul(point(rates_[0]), X)), logGammaB_);
  L = add(L, logM_);
  const Interval rho = logRhoProposal(x);
  Interval out{
    rho.lo > -kInf ? nextDown(L.lo + rho.lo) : -kInf,
    rho.hi < kInf ? nextUp(L.hi + rho.hi) : kInf
  };
  // the finite sum's bounds over all K + 1 terms
  const Interval base =
    add(logProductRates_, mul(sub(shapeTotal_, point(1.0)), logX));
  const double gammaUp = logGammaUpper(shapeTotal_);
  const Interval sum{
    gammaUp < kInf ? sub(sub(base, mul(point(rateMax_), X)), point(gammaUp)).lo
                   : -kInf,
    sub(sub(base, mul(point(rates_[0]), X)), point(logGammaLower(shapeTotal_)))
      .hi
  };
  out = meet(out, sum);
  out.lo = std::max(out.lo, logProposalLeftLower(x));
  return out;
}

inline Interval StepBounds::logWeight(double x) const {
  using namespace interval;
  const Interval rf = logRhoF(b_, x), rq = logRhoProposal(x);
  const double hi = rf.hi < kInf && rq.lo > -kInf
                      ? nextUp(nextUp(bDHat_.hi + rf.hi) - rq.lo)
                      : kInf;
  const Interval drift = mul(mul(point(14.0 * kU), c_), point(x));
  const double lo =
    rf.lo > -kInf && rq.hi < kInf
      ? nextDown(nextDown(nextDown(bDHat_.lo - drift.hi) + rf.lo) - rq.hi)
      : -kInf;
  return Interval{lo, hi};
}

inline double StepBounds::logWeightAtZeroUp() const {
  using namespace interval;
  const double eps = 0x1p-1000;
  const Interval B = point(b_);
  const Interval den =
    mul(point(8.0), add(point(std::max(shapeTotal_.hi, 1.0)), point(0.5)));
  const double gammaUp = logGammaUpper(shapeTotal_);
  if (!(eps <= div(mul(B, B), den).lo) || !(gammaUp < kInf))
    return kInf;
  // log q(Y) >= log P_lambda + (A - 1) log Y - lambda_max Y - log Gamma(A)
  Interval q =
    add(logProductRates_, mul(sub(shapeTotal_, point(1.0)), log(point(eps))));
  q = sub(sub(q, mul(point(rateMax_), point(eps))), point(gammaUp));
  return sub(add(logLeadTerm(b_, eps), mul(B, lambda_)), q).hi;
}

inline double StepBounds::logWeightAtInfinityUp() const {
  using namespace interval;
  const double omega = std::numeric_limits<double>::max();
  const double rhoF = b_ >= 1.0 ? 0.0 : logRhoFUpperSmall(b_, omega);
  const double rhoQ = logRhoProposal(omega).lo;
  if (!(rhoF < kInf) || !(rhoQ > -kInf))
    return kInf;
  // (C - r_1) Y > 2.9 u C Y >= 2.9 u C omega
  const Interval drift =
    mul(mul(mul(point(constant(2.9).lo), point(kU)), c_), point(omega));
  return sub(sub(add(bDHat_, point(rhoF)), point(rhoQ)), drift).hi;
}

} // namespace pgdensity
} // namespace bartcore

#endif // BARTCORE_PGBOUNDS_HPP
