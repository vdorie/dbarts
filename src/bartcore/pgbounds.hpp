#ifndef BARTCORE_PGBOUNDS_HPP
#define BARTCORE_PGBOUNDS_HPP

// Proven closed-form bounds on the Polya-Gamma density, evaluated in binary64
// interval arithmetic, and the decision of a test against a uniform on them.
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
// A real value is held in an Interval: every operation rounds to nearest and
// widens its result one double outward, and the library's log, log1p and exp
// are taken within 2^-51 relative of a normal result and 2^-1074 absolutely
// below one, so an interval holding the true operands holds the true result.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>

#include <external/random.h>

namespace bartcore {
namespace pgdensity {

inline constexpr double kInf = std::numeric_limits<double>::infinity();
/// Unit roundoff of binary64.
inline constexpr double kU = 0x1p-53;
/// What the library's log, log1p and exp are taken to be within of the true
/// value, relative: two units in the last place.
inline constexpr double kLibRelErr = 0x1p-51;
/// log 2, the nearest double.
inline constexpr double kLog2 = 0x1.62e42fefa39efp-1;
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
/// certified, a close call.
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

} // namespace pgdensity
} // namespace bartcore

#endif // BARTCORE_PGBOUNDS_HPP
