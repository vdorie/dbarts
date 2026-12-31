#ifndef BARTCORE_TESTS_DDOUBLE_HPP
#define BARTCORE_TESTS_DDOUBLE_HPP

// Double-double arithmetic for the tests' references: a value is the
// unevaluated sum hi + lo of two binary64 doubles with |lo| <= ulp(hi) / 2. Each
// arithmetic operation is one of the algorithms of Joldes, Muller and Popescu
// (2017), whose relative error bounds (stated per function, all at most 16 u^2 =
// 2^-102 with u = 2^-53) hold in round-to-nearest binary64 with a correctly
// rounded fused multiply-add and no overflow or underflow. log, log1p and sqrt
// are within 2^-100, by the derivation in the comment at each.

#include <cmath>

namespace bartcore {
namespace ddouble {

namespace detail {

/// v, hidden from the optimizer: a product passed through it cannot be fused
/// into a later sum. The error-free transformations need each sum and product
/// rounded as written; GCC's default in GNU modes contracts a * b + c into a
/// fused multiply-add even across statements once inlined, which would break
/// them. Costs no instruction.
inline double opaque(double v) {
#if defined(__GNUC__) && (defined(__x86_64__) || defined(__i386__)) && defined(__SSE2__)
  __asm__("" : "+x"(v));
#elif defined(__GNUC__) && defined(__aarch64__)
  __asm__("" : "+w"(v));
#elif defined(__GNUC__)
  __asm__("" : "+m"(v));
#endif
  return v;
}

}  // namespace detail

/// A double-double value hi + lo.
struct DD {
  double hi;
  double lo;
};

inline constexpr DD fromDouble(double a) { return DD{a, 0.0}; }
inline double toDouble(DD a) { return a.hi + a.lo; }

/// Exact sum: s + e == a + b (Knuth's 2Sum).
inline DD twoSum(double a, double b) {
  a = detail::opaque(a);
  b = detail::opaque(b);
  double s = a + b;
  double bb = s - a;
  double e = (a - (s - bb)) + (b - bb);
  return DD{s, e};
}

/// Exact sum when a == 0 or |a| >= |b| (Dekker's Fast2Sum).
inline DD fastTwoSum(double a, double b) {
  a = detail::opaque(a);
  b = detail::opaque(b);
  double s = a + b;
  double e = b - (s - a);
  return DD{s, e};
}

/// Exact product: p + e == a * b, by a fused multiply-add.
inline DD twoProd(double a, double b) {
  double p = detail::opaque(a * b);
  double e = std::fma(a, b, -p);
  return DD{p, e};
}

/// DWPlusFP (JMP Algorithm 4): relative error at most 2 u^2.
inline DD add(DD x, double y) {
  DD s = twoSum(x.hi, y);
  double v = x.lo + s.lo;
  return fastTwoSum(s.hi, v);
}

/// AccurateDWPlusDW (JMP Algorithm 6): relative error at most 3 u^2 + 13 u^3.
inline DD add(DD x, DD y) {
  DD s = twoSum(x.hi, y.hi);
  DD t = twoSum(x.lo, y.lo);
  double c = s.lo + t.hi;
  DD v = fastTwoSum(s.hi, c);
  double w = t.lo + v.lo;
  return fastTwoSum(v.hi, w);
}

inline DD neg(DD x) { return DD{-x.hi, -x.lo}; }
inline DD sub(DD x, DD y) { return add(x, neg(y)); }
inline DD sub(DD x, double y) { return add(x, -y); }

/// DWTimesFP3 (JMP Algorithm 9): relative error at most 2 u^2.
inline DD mul(DD x, double y) {
  DD c = twoProd(x.hi, y);
  double cl3 = std::fma(x.lo, y, c.lo);
  return fastTwoSum(c.hi, cl3);
}

/// DWTimesDW3 (JMP Algorithm 12): relative error at most 4 u^2.
inline DD mul(DD x, DD y) {
  DD c = twoProd(x.hi, y.hi);
  double tl0 = x.lo * y.lo;
  double tl1 = std::fma(x.hi, y.lo, tl0);
  double cl2 = std::fma(x.lo, y.hi, tl1);
  double cl3 = c.lo + cl2;
  return fastTwoSum(c.hi, cl3);
}

/// DWDivFP3 (JMP Algorithm 15): relative error at most 3 u^2.
inline DD div(DD x, double y) {
  double th = x.hi / y;
  DD p = twoProd(th, y);
  double dh = x.hi - p.hi;
  double dt = dh - p.lo;
  double d = dt + x.lo;
  double tl = d / y;
  return fastTwoSum(th, tl);
}

/// DWTimesFP1 (JMP Algorithm 7): relative error at most 1.5 u^2 + 4 u^3.
inline DD mulAccurateFP1(DD x, double y) {
  DD c = twoProd(x.hi, y);
  double cl2 = x.lo * y;
  DD t = fastTwoSum(c.hi, cl2);
  double tl2 = t.lo + c.lo;
  return fastTwoSum(t.hi, tl2);
}

/// DWDivDW2 (JMP Algorithm 17): relative error at most 15 u^2 + 56 u^3.
inline DD div(DD x, DD y) {
  double th = x.hi / y.hi;
  DD r = mulAccurateFP1(y, th);
  DD p = twoSum(x.hi, -r.hi);
  double dl = x.lo - r.lo;
  double d = p.lo + dl;
  d = p.hi + d;
  double tl = d / y.hi;
  return fastTwoSum(th, tl);
}

/// x * 2^e, exact while neither part leaves the normal range.
inline DD ldexp(DD x, int e) { return DD{std::ldexp(x.hi, e), std::ldexp(x.lo, e)}; }

namespace detail {

// ln 2 rounded to 106 bits.
inline constexpr DD kLn2{0x1.62e42fefa39efp-1, 0x1.abc9e3b39803fp-56};

// 1 / (2 i + 1) for i = 0..20, rounded to double-double.
inline constexpr DD kInvOdd[21] = {
  {0x1.0000000000000p+0, 0x0.0p+0},
  {0x1.5555555555555p-2, 0x1.5555555555555p-56},
  {0x1.999999999999ap-3, -0x1.999999999999ap-57},
  {0x1.2492492492492p-3, 0x1.2492492492492p-57},
  {0x1.c71c71c71c71cp-4, 0x1.c71c71c71c71cp-58},
  {0x1.745d1745d1746p-4, -0x1.745d1745d1746p-59},
  {0x1.3b13b13b13b14p-4, -0x1.3b13b13b13b14p-58},
  {0x1.1111111111111p-4, 0x1.1111111111111p-60},
  {0x1.e1e1e1e1e1e1ep-5, 0x1.e1e1e1e1e1e1ep-61},
  {0x1.af286bca1af28p-5, 0x1.af286bca1af28p-59},
  {0x1.8618618618618p-5, 0x1.8618618618618p-59},
  {0x1.642c8590b2164p-5, 0x1.642c8590b2164p-60},
  {0x1.47ae147ae147bp-5, -0x1.eb851eb851eb8p-61},
  {0x1.2f684bda12f68p-5, 0x1.2f684bda12f68p-59},
  {0x1.1a7b9611a7b96p-5, 0x1.1a7b9611a7b96p-61},
  {0x1.0842108421084p-5, 0x1.0842108421084p-60},
  {0x1.f07c1f07c1f08p-6, -0x1.f07c1f07c1f08p-61},
  {0x1.d41d41d41d41dp-6, 0x1.0750750750750p-60},
  {0x1.bacf914c1bad0p-6, -0x1.bacf914c1bad0p-60},
  {0x1.a41a41a41a41ap-6, 0x1.0690690690690p-60},
  {0x1.8f9c18f9c18fap-6, -0x1.f3831f3831f38p-61},
};

/// 2 atanh(s) for |s| <= 0.1716 (s^2 <= 0.02944), the series of 21 terms in
/// z = s^2 by Horner: truncation below 2^-112 relative; Horner error at most
/// 4.6 u^2 (one AccurateDWPlusDW and a coefficient rounding per step, each
/// later step damped by z / 3); the product by s adds 4 u^2. The input's own
/// relative error passes through with factor
/// s / ((1 - s^2) atanh s) <= 1.0202 at |s| = 0.1716.
inline DD twoAtanh(DD s) {
  DD z = mul(s, s);
  DD p = kInvOdd[20];
  for (int i = 19; i >= 0; --i) p = add(kInvOdd[i], mul(z, p));
  return ldexp(mul(s, p), 1);
}

/// log of y = 2^k m, m in [sqrt(2)/2, sqrt(2)), given y > 0 finite and
/// normal. When k == 0 and ym1 (y - 1, exact) is given, s = (y - 1)/(y + 1)
/// is formed from it directly.
inline DD logCore(DD y, const DD* ym1) {
  int k;
  double mh = std::frexp(y.hi, &k);  // y.hi = mh 2^k, mh in [0.5, 1)
  if (mh < 0x1.6a09e667f3bcdp-1) {
    mh *= 2.0;
    --k;
  }
  DD m = ldexp(y, -k);
  DD mm1;
  if (k == 0 && ym1 != nullptr) {
    mm1 = *ym1;
  } else {
    // m.hi in [0.70, 1.42): m.hi - 1 is exact (Sterbenz), then the exact
    // sum with m.lo
    mm1 = twoSum(m.hi - 1.0, m.lo);
  }
  DD mp1 = add(m, 1.0);
  DD s = div(mm1, mp1);
  DD a = twoAtanh(s);
  if (k == 0) return a;
  return add(mul(kLn2, static_cast<double>(k)), a);
}

}  // namespace detail

/// log1p(t) for t = 0 or t > -1 finite with |t| >= 2^-960 (below that the
/// low words of t / (2 + t) and its square go subnormal and the bound
/// fails). With y = 1 + t (one DWPlusFP, 2 u^2) written 2^k m: for k == 0
/// (t in [-0.293, 0.414)) s = t / (2 + t) from t directly, relative error at most 17 u^2, and
/// 2 atanh(s) carries 1.0202 (17 u^2) + 8.6 u^2 <= 26 u^2 in all; for
/// k != 0, |k ln 2| >= 0.693 >= 2 |2 atanh s|, so the sum's relative error
/// is at most 2 (3 u^2) + 26 u^2 + 2 u^2 / 0.3466 + 3 u^2, about 41 u^2.
inline DD log1p(DD t) {
  DD y = add(t, 1.0);
  int k;
  double mh = std::frexp(y.hi, &k);
  if (mh < 0x1.6a09e667f3bcdp-1) --k;
  if (k == 0) {
    DD s = div(t, add(t, 2.0));
    return detail::twoAtanh(s);
  }
  return detail::logCore(y, nullptr);
}

/// log(x) for x in [2^-960, 2^1023] (the low words stay normal through the
/// reduction): the same reduction with y = x and,
/// for k == 0, x - 1 exact; relative error as log1p's.
inline constexpr double kLogRelErr = 0x1.8p-101;  // 48 u^2
inline DD log(DD x) {
  if (x.hi > 0.5 && x.hi < 2.0) {
    DD xm1 = twoSum(x.hi - 1.0, x.lo);
    return detail::logCore(x, &xm1);
  }
  return detail::logCore(x, nullptr);
}

/// sqrt(x) for x in [2^-960, 2^1000] (below that s^2's low word goes
/// subnormal): one Newton step from the double square root s, x - s^2 formed
/// exactly to the rounding of two additions. s is within 1.5 u of sqrt(x)
/// (its own rounding and x.lo's u / 2), so the step's quadratic term is at
/// most (1.5 u)^2 / 2 <= 1.13 u^2 relative, and the correction's rounding adds
/// 3.2 u^2.
inline DD sqrt(DD x) {
  double s = std::sqrt(x.hi);
  DD p = twoProd(s, s);
  double r = ((x.hi - p.hi) - p.lo) + x.lo;
  double c = r / (2.0 * s);
  return fastTwoSum(s, c);
}

}  // namespace ddouble
}  // namespace bartcore

#endif  // BARTCORE_TESTS_DDOUBLE_HPP
