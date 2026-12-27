// Linear leaf factor: the score of one LinearGaussianLeaf call under its two
// factors, timed on the same leaves and checked for accuracy on the same
// build.
//
// The arms:
//
//   leaf      the shipped LinearGaussianLeaf: Cholesky of U'WU + ridge I
//             where theta = ridge / max diag M is at least theta*, else the
//             square-root factor; its crossproduct cache cold (a miss, which
//             stores) or warm (a hit)
//   copy      the leaf's Cholesky path copied, with no switch, its U'WU and
//             U'Wz pinned bitwise to the leaf's here; it carries an emulated
//             cache keyed as the leaf's is
//   copyfast  the copy with its sums held in fixed-size accumulators, today's
//             path at its reasonable best
//   factor    the shipped square-root factor, ridgeRegressionFactor, at every
//             leaf: Householder on the gathered stacked system, rows of
//             weight 0 skipped, the heaviest row first and the ridge rows
//             last, the response as a column; never cached
//
// Every arm reads the leaf's own standardized covariates through the list of
// its rows, as the leaf does. Score only (no draw): sigma^2 = 1,
// scale = 1, so k / scale = k. The accuracy pass covers a one-row leaf (its
// data row first, then a weight-0 row first), tied leaves, a duplicated
// column, five rows at q = 8 and generic leaves, against closed forms and
// double-double references. Timing output is long-format CSV, one line per
// cell, arm and mode; ns per call is the minimum over alternating rounds,
// with the median beside it. The exit status is nonzero when a self-check
// fails: the copy's U'WU and U'Wz against the shipped leaf's bit for bit,
// every cache (the shipped one read directly) missing or hitting as each
// timed mode asks, and the leaf and the factor within 64 eps of the
// reference on the leaves every factor scores to rounding.
//
// BENCH_LAYOUT_PAD=<bytes> at compile time puts that many bytes of padding in
// the text section ahead of the code, moving it without changing it, so a
// timing can be read across code layouts.
//
// Usage: ./linear_leaf_factor [accuracy|timing|all] [quick]
// BENCH_CELLS=g5:64,t9:512 restricts the timing to those cells (g generic,
// t tied; p:rows).
#include <bartcore/model.hpp>

#include <algorithm>
#include <cfloat>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <numeric>
#include <random>
#include <string>
#include <vector>

#ifndef BENCH_FLAGS
#  define BENCH_FLAGS "unknown"
#endif
#ifndef BENCH_SHA
#  define BENCH_SHA "unknown"
#endif
#ifndef BENCH_LAYOUT_PAD
#  define BENCH_LAYOUT_PAD 0
#endif
#define BENCH_STR2(x) #x
#define BENCH_STR(x) BENCH_STR2(x)
#if BENCH_LAYOUT_PAD > 0
asm(".text\n.space " BENCH_STR(BENCH_LAYOUT_PAD) "\n");
#endif

namespace bartcore {
  // the leaf befriends TestPeer; this one reads its covariates, asks its
  // cache whether the node would hit, and runs its statistics pass
  struct TestPeer {
    static const double* covariates(const LinearGaussianLeaf& leaf) {
      return leaf.u_.data();
    }
    static bool wouldHit(
      const LinearGaussianLeaf& leaf,
      const Tree& tree,
      const index_t* rows
    ) {
      return leaf.lookupCrossproduct(tree, rows, 0) != nullptr;
    }
    static void statistics(
      const LinearGaussianLeaf& leaf,
      const Tree& tree,
      const index_t* rows,
      const double* y,
      const double* weights,
      double* crossproduct,
      double* projection
    ) {
      leaf.accumulateNodeStatistics(
        tree,
        rows,
        y,
        weights,
        0,
        crossproduct,
        projection
      );
    }
  };
} // namespace bartcore

using bartcore::index_t;

namespace {

  constexpr std::size_t minCachedLeafSize = 32; // model.hpp's, for emulation

  // ---- One leaf: a ColumnStore, the shipped leaf over it, a one-node tree
  // ----
  struct Bench {
    std::size_t n = 0, q = 0, p = 0; // n rows in the node (pad row included)
    std::vector<double> z, w;
    std::vector<index_t> rows; // the leaf's, in the order the arms take them
    bartcore::ColumnStore store;
    bartcore::Tree tree;
    bartcore::LinearGaussianLeaf leaf;
    const double* u = nullptr; // standardized, row-major n x q
    bool swapped = false;      // members 0 and 1 traded, for a forced miss

    const index_t* members() const { return rows.data(); }
  };

  enum class Kind { generic, tied, duplicated };

  // A leaf of nRows rows with weights in (0.2, 1) and normal responses. Tied
  // leaves share one covariate row; pad rows of weight 0 at another value
  // give each column spread to standardize by and are inert in every route.
  // As many pad rows as tied rows put the tied value near u = -1; one pad
  // row would leave it near 0, a leaf in effect intercept-only.
  void makeBench(
    Bench& b,
    std::size_t nRows,
    std::size_t q,
    Kind kind,
    std::mt19937_64& g,
    std::size_t padRows = 1
  ) {
    // the standard library's distributions differ between implementations;
    // these are the same leaves on every platform: a uniform from the top 53
    // bits and an approximate normal as the centered sum of twelve uniforms
    auto uniform = [&g]() { return static_cast<double>(g() >> 11) * 0x1p-53; };
    auto N = [&uniform]() {
      double sum = 0.0;
      for (int i = 0; i < 12; ++i)
        sum += uniform();
      return sum - 6.0;
    };
    auto U = [&uniform]() { return 0.2 + 0.8 * uniform(); };
    bool pad = kind == Kind::tied || nRows < 2;
    std::size_t n = nRows + (pad ? std::max<std::size_t>(padRows, 1) : 0);
    b.n = n;
    b.q = q;
    b.p = q + 1;
    std::vector<double> x(n * q);
    std::vector<double> tie(q);
    for (double& t : tie)
      t = N();
    for (std::size_t i = 0; i < n; ++i)
      for (std::size_t j = 0; j < q; ++j) {
        double v = N();
        if (kind == Kind::tied || pad)
          v = i < nRows ? tie[j] : tie[j] + 1.0;
        if (kind == Kind::duplicated && j == 1)
          v = x[i];
        x[i + j * n] = v;
      }
    b.z.resize(n);
    b.w.resize(n);
    for (std::size_t i = 0; i < n; ++i) {
      b.z[i] = N();
      b.w[i] = (pad && i >= nRows) ? 0.0 : U();
    }
    std::vector<std::size_t> columns(q);
    for (std::size_t j = 0; j < q; ++j)
      columns[j] = j;
    if (!b.store
           .build(x.data(), n, q, 100u, false, nullptr, columns.data(), q)) {
      std::fprintf(stderr, "store build failed\n");
      std::exit(1);
    }
    b.rows.resize(n);
    std::iota(b.rows.begin(), b.rows.end(), index_t{0});
    b.tree.initialize(n);
    b.leaf = bartcore::LinearGaussianLeaf{};
    b.leaf.scale = 1.0;
    b.leaf.initialize(b.store, columns.data(), q);
    b.u = bartcore::TestPeer::covariates(b.leaf);
  }

  // ---- The emulated cache: today's member-list key, any payload ----
  struct Cache {
    std::vector<index_t> members;
    std::vector<double> payload;
    mutable std::size_t lookups = 0, hits = 0; // the bench's own check
    const double* lookup(const Bench& b) const {
      if (b.n < minCachedLeafSize)
        return nullptr;
      ++lookups;
      if (
        members.size() != b.n ||
        std::memcmp(members.data(), b.members(), b.n * sizeof(index_t)) != 0
      )
        return nullptr;
      ++hits;
      return payload.data();
    }
    void store(const Bench& b, const double* values, std::size_t size) {
      if (b.n < minCachedLeafSize)
        return;
      members.assign(b.members(), b.members() + b.n);
      payload.assign(values, values + size);
    }
    // keys the entry and hands back a payload of size doubles to fill
    double* storeInPlace(const Bench& b, std::size_t size) {
      members.assign(b.members(), b.members() + b.n);
      payload.resize(size);
      return payload.data();
    }
  };

  struct Scratch {
    std::vector<double> m, v, row, r, a, c;
    void size(std::size_t n, std::size_t p) {
      c.assign(p, 0.0);
      m.assign(p * p, 0.0);
      v.assign(p, 0.0);
      row.assign(p, 0.0);
      r.assign(p * p, 0.0);
      a.assign((n + p) * (p + 1), 0.0);
    }
  };

  inline void loadRow(const Bench& b, std::size_t i, double* row) {
    row[0] = 1.0;
    for (std::size_t j = 0; j < b.q; ++j)
      row[j + 1] = b.u[i * b.q + j];
  }

  // ---- today, copied: the shipped accumulate, Cholesky and forward solve ----
  // The statistics pass alone: U'WU into s.m, U'Wz into s.v.
  void copyStatistics(const Bench& b, Scratch& s, Cache* cache) {
    std::size_t p = b.p;
    double* m = s.m.data();
    double* v = s.v.data();
    double* row = s.row.data();
    const double* cached = cache != nullptr ? cache->lookup(b) : nullptr;
    for (std::size_t a = 0; a < p; ++a)
      v[a] = 0.0;
    if (cached != nullptr) {
      for (std::size_t mi = 0; mi < b.n; ++mi) {
        std::size_t i = b.members()[mi];
        double wi = b.w[i], zi = b.z[i];
        loadRow(b, i, row);
        for (std::size_t a = 0; a < p; ++a) {
          double scaled = wi * row[a];
          v[a] += scaled * zi;
        }
      }
      std::memcpy(m, cached, p * p * sizeof(double));
    } else {
      for (std::size_t a = 0; a < p * p; ++a)
        m[a] = 0.0;
      for (std::size_t mi = 0; mi < b.n; ++mi) {
        std::size_t i = b.members()[mi];
        double wi = b.w[i], zi = b.z[i];
        loadRow(b, i, row);
        for (std::size_t a = 0; a < p; ++a) {
          double scaled = wi * row[a];
          v[a] += scaled * zi;
          for (std::size_t c = a; c < p; ++c)
            m[a * p + c] += scaled * row[c];
        }
      }
      for (std::size_t a = 0; a < p; ++a)
        for (std::size_t c = a + 1; c < p; ++c)
          m[c * p + a] = m[a * p + c];
      if (cache != nullptr)
        cache->store(b, m, p * p);
    }
  }

  // The factor and score from the statistics in s.
  double copyFinish(const Bench& b, double k, Scratch& s) {
    std::size_t p = b.p;
    double* m = s.m.data();
    double* v = s.v.data();
    if (!(m[0] > 0.0))
      return 0.0;
    double ridge = k * k;
    if (!(ridge <= DBL_MAX))
      return 0.0;
    for (std::size_t a = 0; a < p; ++a)
      m[a * p + a] += ridge;
    bartcore::choleskyDecompose(m, p);
    double halfLogDet = 0.0;
    for (std::size_t a = 0; a < p; ++a)
      halfLogDet += std::log(m[a * p + a]);
    bartcore::solveLowerTriangular(m, p, v);
    double quadraticForm = 0.0;
    for (std::size_t a = 0; a < p; ++a)
      quadraticForm += v[a] * v[a];
    return 0.5 * static_cast<double>(p) * std::log(ridge) - halfLogDet +
           0.5 * quadraticForm;
  }

  // Returns the score.
  double todayCopy(const Bench& b, double k, Scratch& s, Cache* cache) {
    copyStatistics(b, s, cache);
    return copyFinish(b, k, s);
  }

  // ---- the shipped square-root factor, on every leaf ----
  double factor(const Bench& b, double k, Scratch& s) {
    std::size_t p = b.p;
    bartcore::ridgeRegressionFactor(
      b.members(),
      b.n,
      b.u,
      b.q,
      b.z.data(),
      b.w.data(),
      k,
      s.a.data(),
      s.r.data(),
      s.c.data()
    );
    double logRho0 = std::log(k), score = 0.0, quadraticForm = 0.0;
    for (std::size_t j = 0; j < p; ++j) {
      score += logRho0 - std::log(s.r[j * p + j]);
      quadraticForm += s.c[j] * s.c[j];
    }
    return score + 0.5 * quadraticForm;
  }

  // ---- copyfast: today's path, its sums in fixed-size accumulators ----
  // Under clang's default contraction the unrolled sums fuse differently from
  // the shipped loop's; contraction across statements gives the shipped
  // leaf's statistics bit for bit (checked in the accuracy pass).
  template <std::size_t P, bool Hit>
  void fastStatistics(const Bench& b, double* m, double* v) {
#if defined(__clang__)
#  pragma clang fp contract(fast)
#endif
    constexpr std::size_t numUpper = Hit ? 1 : P * (P + 1) / 2;
    double accV[P] = {}, accM[numUpper] = {};
    for (std::size_t mi = 0; mi < b.n; ++mi) {
      std::size_t i = b.members()[mi];
      double wi = b.w[i], zi = b.z[i];
      double row[P];
      row[0] = 1.0;
      const double* u = b.u + i * (P - 1);
      for (std::size_t j = 1; j < P; ++j)
        row[j] = u[j - 1];
      std::size_t at = 0;
      for (std::size_t a = 0; a < P; ++a) {
        double scaled = wi * row[a];
        accV[a] += scaled * zi;
        if constexpr (!Hit)
          for (std::size_t c = a; c < P; ++c)
            accM[at++] += scaled * row[c];
      }
    }
    for (std::size_t a = 0; a < P; ++a)
      v[a] = accV[a];
    if constexpr (!Hit) {
      std::size_t at = 0;
      for (std::size_t a = 0; a < P; ++a)
        for (std::size_t c = a; c < P; ++c, ++at)
          m[a * P + c] = m[c * P + a] = accM[at];
    }
  }

  template <bool Hit>
  bool fastStatisticsFor(const Bench& b, double* m, double* v) {
    switch (b.p) {
    case 2:
      fastStatistics<2, Hit>(b, m, v);
      return true;
    case 3:
      fastStatistics<3, Hit>(b, m, v);
      return true;
    case 5:
      fastStatistics<5, Hit>(b, m, v);
      return true;
    case 9:
      fastStatistics<9, Hit>(b, m, v);
      return true;
    case 17:
      fastStatistics<17, Hit>(b, m, v);
      return true;
    default:
      return false;
    }
  }

  double copyFast(const Bench& b, double k, Scratch& s, Cache& cache) {
    std::size_t p = b.p;
    double* m = s.m.data();
    double* v = s.v.data();
    const double* cached = cache.lookup(b);
    if (cached != nullptr) {
      if (!fastStatisticsFor<true>(b, m, v))
        return todayCopy(b, k, s, &cache);
      std::memcpy(m, cached, p * p * sizeof(double));
    } else {
      if (!fastStatisticsFor<false>(b, m, v))
        return todayCopy(b, k, s, &cache);
      cache.store(b, m, p * p);
    }
    return copyFinish(b, k, s);
  }

  // ---- references, in double-double ----
  struct dd {
    double hi, lo;
  };
  dd twoSum(double a, double b) {
    double s = a + b, bb = s - a;
    return {s, (a - (s - bb)) + (b - bb)};
  }
  dd quick(double a, double b) {
    double s = a + b;
    return {s, b - (s - a)};
  }
  dd twoProd(double a, double b) {
    double p = a * b;
    return {p, std::fma(a, b, -p)};
  }
  dd add(dd x, dd y) {
    dd s = twoSum(x.hi, y.hi);
    s.lo += x.lo + y.lo;
    return quick(s.hi, s.lo);
  }
  dd neg(dd x) { return {-x.hi, -x.lo}; }
  dd mul(dd x, dd y) {
    dd p = twoProd(x.hi, y.hi);
    p.lo += x.hi * y.lo + x.lo * y.hi;
    return quick(p.hi, p.lo);
  }
  dd divi(dd x, dd y) {
    double q1 = x.hi / y.hi;
    dd r = add(x, neg(mul({q1, 0}, y)));
    double q2 = r.hi / y.hi;
    r = add(r, neg(mul({q2, 0}, y)));
    double q3 = r.hi / y.hi;
    return add(quick(q1, q2), {q3, 0});
  }
  dd sqrtd(dd a) {
    double q = std::sqrt(a.hi);
    dd r = add(a, neg(twoProd(q, q)));
    return quick(q, r.hi / (2 * q));
  }
  double logd(dd a) { return std::log(a.hi) + a.lo / a.hi; }

  // Closed form for rows sharing one design row x:
  // log rho0 - 0.5 log(W |x|^2 + rho0^2) + 0.5 S^2 |x|^2 / (W |x|^2 + rho0^2),
  // W the total weight and S = Sum w z.
  double referenceTied(const Bench& b, std::size_t rows, double rho0) {
    dd W{0, 0}, S{0, 0}, x2{0, 0};
    std::vector<double> row(b.p);
    loadRow(b, 0, row.data());
    for (std::size_t i = 0; i < rows; ++i) {
      W = add(W, {b.w[i], 0});
      S = add(S, twoProd(b.w[i], b.z[i]));
    }
    for (double x : row)
      x2 = add(x2, twoProd(x, x));
    dd D = add(mul(W, x2), twoProd(rho0, rho0));
    dd quadratic = divi(mul(mul(S, S), x2), D);
    return std::log(rho0) - 0.5 * logd(D) + 0.5 * quadratic.hi;
  }

  // Cholesky of the exactly formed M in double-double; design rows x given
  // row-major, p to a row.
  double referenceFullRank(
    const std::vector<double>& x,
    const Bench& b,
    std::size_t p,
    double rho0
  ) {
    std::vector<dd> M(p * p, dd{0, 0}), v(p, dd{0, 0});
    for (std::size_t i = 0; i < b.n; ++i)
      for (std::size_t a = 0; a < p; ++a) {
        dd wa = twoProd(b.w[i], x[i * p + a]);
        v[a] = add(v[a], mul(wa, {b.z[i], 0}));
        for (std::size_t c = 0; c < p; ++c)
          M[a * p + c] = add(M[a * p + c], mul(wa, {x[i * p + c], 0}));
      }
    dd ridge = twoProd(rho0, rho0);
    for (std::size_t a = 0; a < p; ++a)
      M[a * p + a] = add(M[a * p + a], ridge);
    double logRatio = 0.0;
    for (std::size_t j = 0; j < p; ++j) {
      dd d = M[j * p + j];
      for (std::size_t a = 0; a < j; ++a)
        d = add(d, neg(mul(M[j * p + a], M[j * p + a])));
      d = sqrtd(d);
      M[j * p + j] = d;
      logRatio += std::log(rho0) - logd(d);
      for (std::size_t i = j + 1; i < p; ++i) {
        dd value = M[i * p + j];
        for (std::size_t a = 0; a < j; ++a)
          value = add(value, neg(mul(M[i * p + a], M[j * p + a])));
        M[i * p + j] = divi(value, d);
      }
    }
    dd quadratic{0, 0};
    for (std::size_t i = 0; i < p; ++i) {
      dd value = v[i];
      for (std::size_t a = 0; a < i; ++a)
        value = add(value, neg(mul(M[i * p + a], v[a])));
      v[i] = divi(value, M[i * p + i]);
      quadratic = add(quadratic, mul(v[i], v[i]));
    }
    return logRatio + 0.5 * quadratic.hi;
  }

  std::vector<double> designRows(const Bench& b) {
    std::vector<double> x(b.n * b.p);
    for (std::size_t i = 0; i < b.n; ++i)
      loadRow(b, i, x.data() + i * b.p);
    return x;
  }

  // A duplicated column has the marginal of the one-column leaf whose column is
  // scaled by sqrt 2 (equal Gram U U', so equal score).
  double referenceDuplicated(const Bench& b, double rho0) {
    std::vector<double> x(b.n * 2);
    for (std::size_t i = 0; i < b.n; ++i)
      x[2 * i] = 1.0, x[2 * i + 1] = std::sqrt(2.0) * b.u[i * b.q];
    return referenceFullRank(x, b, 2, rho0);
  }

  // Fewer rows than coefficients: the n x n dual form, G = A A' with
  // A = W^1/2 U; score = -0.5 log det(I + G / r) + 0.5 (z'Wz - r zt'(G + rI)^-1
  // zt).
  double referenceDual(const Bench& b, double rho0) {
    std::size_t n = b.n, p = b.p;
    std::vector<double> x = designRows(b);
    std::vector<dd> G(n * n, dd{0, 0}), zt(n);
    for (std::size_t i = 0; i < n; ++i) {
      zt[i] = mul(sqrtd({b.w[i], 0}), {b.z[i], 0});
      for (std::size_t j = 0; j < n; ++j) {
        dd s{0, 0};
        for (std::size_t a = 0; a < p; ++a)
          s = add(s, twoProd(x[i * p + a], x[j * p + a]));
        G[i * n + j] = mul(mul(sqrtd({b.w[i], 0}), sqrtd({b.w[j], 0})), s);
      }
    }
    dd ridge = twoProd(rho0, rho0);
    for (std::size_t i = 0; i < n; ++i)
      G[i * n + i] = add(G[i * n + i], ridge);
    double logRatio = 0.0;
    for (std::size_t j = 0; j < n; ++j) {
      dd d = G[j * n + j];
      for (std::size_t a = 0; a < j; ++a)
        d = add(d, neg(mul(G[j * n + a], G[j * n + a])));
      d = sqrtd(d);
      G[j * n + j] = d;
      logRatio += std::log(rho0) - logd(d);
      for (std::size_t i = j + 1; i < n; ++i) {
        dd value = G[i * n + j];
        for (std::size_t a = 0; a < j; ++a)
          value = add(value, neg(mul(G[i * n + a], G[j * n + a])));
        G[i * n + j] = divi(value, d);
      }
    }
    dd zz{0, 0}, inner{0, 0};
    std::vector<dd> y(zt);
    for (std::size_t i = 0; i < n; ++i) {
      zz = add(zz, mul(zt[i], zt[i]));
      dd value = y[i];
      for (std::size_t a = 0; a < i; ++a)
        value = add(value, neg(mul(G[i * n + a], y[a])));
      y[i] = divi(value, G[i * n + i]);
      inner = add(inner, mul(y[i], y[i]));
    }
    dd quadratic = add(zz, neg(mul(ridge, inner)));
    return logRatio + 0.5 * quadratic.hi;
  }

  // ---- accuracy ----
  bool selfCheckFailed = false;

  // The copy's statistics against the shipped leaf's, U'WU and U'Wz bit for
  // bit: at a miss on both sides (a member order neither cache holds), then,
  // where the leaf is cached, at a hit on both sides.
  bool statisticsPinned(Bench& b, Scratch& s) {
    std::size_t p = b.p;
    std::vector<double> m(p * p), v(p);
    auto same = [&]() {
      return std::memcmp(m.data(), s.m.data(), p * p * sizeof(double)) == 0 &&
             std::memcmp(v.data(), s.v.data(), p * sizeof(double)) == 0;
    };
    const double* z = b.z.data();
    const double* w = b.w.data();
    if (b.n >= 2) {
      std::swap(b.rows[0], b.rows[1]);
      b.swapped = !b.swapped;
    }
    bool cached = b.n >= minCachedLeafSize;
    bool ok = !bartcore::TestPeer::wouldHit(b.leaf, b.tree, b.members());
    bartcore::TestPeer::statistics(
      b.leaf,
      b.tree,
      b.members(),
      z,
      w,
      m.data(),
      v.data()
    );
    Cache cache;
    copyStatistics(b, s, &cache);
    ok = ok && same();
    if (cached) {
      ok = ok && bartcore::TestPeer::wouldHit(b.leaf, b.tree, b.members());
      bartcore::TestPeer::statistics(
        b.leaf,
        b.tree,
        b.members(),
        z,
        w,
        m.data(),
        v.data()
      );
      copyStatistics(b, s, &cache);
      ok = ok && same() && cache.hits == 1;
    }
    if (b.n >= 2) { // the member order the leaf came with
      std::swap(b.rows[0], b.rows[1]);
      b.swapped = !b.swapped;
    }
    if (!ok)
      selfCheckFailed = true;
    return ok;
  }

  struct Arms {
    double leaf, copy, fastMiss, fastHit, factor;
  };

  Arms scoreAll(Bench& b, double k, Scratch& s) {
    Arms r{};
    r.leaf = b.leaf.logIntegratedLikelihoodForNode(
      b.tree,
      b.members(),
      b.z.data(),
      b.w.data(),
      k,
      1.0,
      0
    );
    r.copy = todayCopy(b, k, s, nullptr);
    Cache cf;
    r.fastMiss = copyFast(b, k, s, cf);
    r.fastHit = copyFast(b, k, s, cf);
    r.factor = factor(b, k, s);
    return r;
  }

  void accuracy(std::mt19937_64& g) {
    std::printf(
      "# accuracy: |score - reference|, sigma^2 = 1; NaN where an "
      "arm is not finite; side is the arm the leaf matched bit for bit\n"
    );
    std::printf("leaf,q,rows,k,reference,leaf,copy,factor,side,pinned\n");
    Scratch s;
    int boundTotal = 0, boundMet = 0;
    auto report = [&](
                    const char* name,
                    Bench& b,
                    std::size_t rows,
                    double k,
                    double reference
                  ) {
      s.size(b.n, b.p);
      Arms r = scoreAll(b, k, s);
      auto err = [&](double x) { return std::fabs(x - reference); };
      auto same = [](double x, double y) {
        return std::memcmp(&x, &y, sizeof(double)) == 0;
      };
      bool pinned = same(r.copy, r.fastMiss) && same(r.copy, r.fastHit) &&
                    statisticsPinned(b, s);
      // the leaf runs one of its two factors' arithmetic; where both give
      // the same bits, either names it
      const char* side = same(r.leaf, r.copy)     ? "cholesky"
                         : same(r.leaf, r.factor) ? "factor"
                                                  : "neither";
      if (!pinned || std::strcmp(side, "neither") == 0)
        selfCheckFailed = true;
      // on the leaves every factor scores to rounding (the one-row leaf in
      // its data-first order, the generic ones), the leaf and the factor
      // within 64 eps of the reference
      if (
        std::strcmp(name, "one-row") == 0 || std::strcmp(name, "generic") == 0
      ) {
        double bound = 64.0 * DBL_EPSILON * std::max(1.0, std::fabs(reference));
        for (double x : {r.leaf, r.factor}) {
          ++boundTotal;
          boundMet += err(x) <= bound;
        }
      }
      std::printf(
        "%s,%zu,%zu,%.0e,%.17g,%.2e,%.2e,%.2e,%s,%s\n",
        name,
        b.q,
        rows,
        k,
        reference,
        err(r.leaf),
        err(r.copy),
        err(r.factor),
        side,
        pinned ? "yes" : "NO"
      );
    };
    const double smallK[] = {
      1e-4,
      1e-8,
      1e-12,
      1e-16,
      1e-20,
      1e-100,
      1e-150,
      1e-154,
      1e-158,
      1e-160,
      1e-200,
      1e-300
    };
    Bench b;
    makeBench(b, 1, 1, Kind::tied, g);
    for (double k : smallK)
      report("one-row", b, 1, k, referenceTied(b, 1, k));
    // the same leaf with its pad row ahead of the data row, at weight 0 and
    // then at a tiny weight: the orders the factor's gather is for (a weight-0
    // row skipped, the heaviest row first)
    std::swap(b.rows[0], b.rows[1]);
    for (double k : smallK)
      report("one-row-pad-first", b, 1, k, referenceTied(b, 1, k));
    for (double light : {1e-300, 1e-4}) {
      b.w[b.rows[0]] = light;
      for (double k : smallK)
        report(
          light < 1e-100 ? "one-row-1e-300-first" : "one-row-1e-4-first",
          b,
          2,
          k,
          referenceDual(b, k)
        );
    }
    for (std::size_t q : {1, 4}) {
      makeBench(b, 24, q, Kind::tied, g, 24);
      for (double k : {1e-8, 1e-12, 1e-16, 1e-100, 1e-300})
        report("tied", b, 24, k, referenceTied(b, 24, k));
    }
    for (std::size_t q : {1, 4}) {
      makeBench(b, 1000, q, Kind::tied, g, 1000);
      for (double k : {1e-8, 1e-12, 1e-14})
        report("tied", b, 1000, k, referenceTied(b, 1000, k));
    }
    makeBench(b, 10000, 1, Kind::tied, g, 10000);
    for (double k : {1e-8, 1e-12})
      report("tied", b, 10000, k, referenceTied(b, 10000, k));
    makeBench(b, 50, 2, Kind::duplicated, g);
    for (double k : {1e-4, 1e-8, 1e-12})
      report("duplicated", b, 50, k, referenceDuplicated(b, k));
    makeBench(b, 5, 8, Kind::generic, g);
    for (double k : {0.5, 1e-8, 1e-12, 1e-16})
      report("five-rows", b, 5, k, referenceDual(b, k));
    for (std::size_t q : {1, 4, 8, 16})
      for (std::size_t n : {64, 512}) {
        makeBench(b, n, q, Kind::generic, g);
        for (double k : {0.5, 1e-4})
          report(
            "generic",
            b,
            n,
            k,
            referenceFullRank(designRows(b), b, b.p, k)
          );
      }
    std::printf(
      "# leaf and factor within 64 eps of the reference on the one-row and "
      "generic leaves: %d of %d\n",
      boundMet,
      boundTotal
    );
    if (boundMet != boundTotal)
      selfCheckFailed = true;
  }

  // ---- timing ----
  using Clock = std::chrono::steady_clock;
  volatile double sink = 0.0;

  enum Arm { aLeaf, aCopy, aFast, aFactor, numArms };
  const char* armNames[] = {"leaf", "copy", "copyfast", "factor"};
  bool armCached(int arm) { return arm != aFactor; }

  struct ArmState {
    Cache cache;
    bool swapped = false; // the member order this arm last saw
  };

  double callArm(int arm, Bench& b, double k, Scratch& s, ArmState& st) {
    switch (arm) {
    case aLeaf:
      return b.leaf.logIntegratedLikelihoodForNode(
        b.tree,
        b.members(),
        b.z.data(),
        b.w.data(),
        k,
        1.0,
        0
      );
    case aCopy:
      return todayCopy(b, k, s, &st.cache);
    case aFast:
      return copyFast(b, k, s, st.cache);
    default:
      return factor(b, k, s);
    }
  }

  // A miss: two members trade places wherever the order is the one this arm
  // last saw, so every member-list key fails and is re-stored (the shipped
  // leaf's and the emulated ones) whatever the other arms did between.
  inline void perturb(Bench& b, ArmState& st, bool miss) {
    if (!miss || b.n < 2)
      return;
    if (b.swapped == st.swapped) {
      std::swap(b.rows[0], b.rows[1]);
      b.swapped = !b.swapped;
    }
    st.swapped = b.swapped;
  }

  double timeBatch(
    int arm,
    Bench& b,
    double k,
    Scratch& s,
    ArmState& st,
    bool miss,
    std::size_t reps
  ) {
    auto t0 = Clock::now();
    for (std::size_t r = 0; r < reps; ++r) {
      perturb(b, st, miss);
      sink = sink + callArm(arm, b, k, s, st);
    }
    return std::chrono::duration<double, std::nano>(Clock::now() - t0).count() /
           static_cast<double>(reps);
  }

  // BENCH_CELLS, when set, names the cells to time: g<p>:<rows> generic,
  // t<p>:<rows> tied, comma separated.
  bool cellSelected(Kind kind, std::size_t p, std::size_t n) {
    const char* cells = std::getenv("BENCH_CELLS");
    if (cells == nullptr)
      return true;
    char key[64];
    std::snprintf(
      key,
      sizeof key,
      ",%c%zu:%zu,",
      kind == Kind::tied ? 't' : 'g',
      p,
      n
    );
    return (std::string(",") + cells + ",").find(key) != std::string::npos;
  }

  void timing(std::mt19937_64& g, bool quick) {
    const int rounds = quick ? 3 : 7;
    const double batchNs = quick ? 1e6 : 4e6;
    const double k = 0.5;
    std::printf(
      "# timing: ns per score call, k / scale = %g, sigma^2 = 1; "
      "%d alternating rounds, min and median over them\n",
      k,
      rounds
    );
    std::printf("kind,p,rows,mode,arm,reps,min_ns,median_ns\n");
    std::vector<std::size_t> ps = {2, 3, 5, 9, 17};
    std::vector<std::size_t> ns = {1, 8, 32, 64, 512, 4096, 32768};
    if (quick)
      ps = {2, 5}, ns = {1, 64, 512};
    int pinTotal = 0, pinEqual = 0, cacheTotal = 0, cacheAsAsked = 0;
    int shippedTotal = 0, shippedAsAsked = 0;
    for (Kind kind : {Kind::generic, Kind::tied})
      for (std::size_t p : ps)
        for (std::size_t n : ns) {
          if (!cellSelected(kind, p, n))
            continue;
          Bench b;
          makeBench(b, n, p - 1, kind, g);
          Scratch s;
          s.size(b.n, b.p);
          for (int hit = 0; hit < 2; ++hit) {
            bool miss = hit == 0;
            if (!miss && b.n < minCachedLeafSize)
              continue;
            std::vector<int> arms;
            for (int arm = 0; arm < numArms; ++arm)
              if (miss || armCached(arm))
                arms.push_back(arm);
            std::vector<ArmState> state(numArms);
            std::vector<std::size_t> reps(numArms, 1);
            std::vector<std::vector<double>> t(numArms);
            for (int arm : arms) { // warm (a hit needs a stored entry) and size
              timeBatch(arm, b, k, s, state[arm], miss, 1);
              double one = timeBatch(arm, b, k, s, state[arm], miss, 3);
              reps[arm] = std::max<std::size_t>(
                1,
                static_cast<std::size_t>(batchNs / std::max(one, 1.0))
              );
            }
            for (int round = 0; round < rounds; ++round)
              for (std::size_t i = 0; i < arms.size(); ++i) {
                int arm = arms[(i + round) % arms.size()];
                t[arm].push_back(
                  timeBatch(arm, b, k, s, state[arm], miss, reps[arm])
                );
              }
            // every timed call of an emulated cache missed, or hit, as asked
            // (a hit mode's one miss is its warming call)
            for (int arm : {aCopy, aFast}) {
              const Cache& c = state[arm].cache;
              if (b.n < minCachedLeafSize)
                continue;
              ++cacheTotal;
              cacheAsAsked += miss ? c.hits == 0 : c.hits + 1 == c.lookups;
            }
            // the shipped leaf's own cache, read before each of a few calls
            // made exactly as the timed ones are
            if (b.n >= minCachedLeafSize) {
              bool asAsked = true;
              for (int call = 0; call < 4; ++call) {
                perturb(b, state[aLeaf], miss);
                asAsked =
                  asAsked &&
                  bartcore::TestPeer::wouldHit(b.leaf, b.tree, b.members()) ==
                    !miss;
                sink = sink + callArm(aLeaf, b, k, s, state[aLeaf]);
              }
              ++shippedTotal;
              shippedAsAsked += asAsked;
            }
            for (int arm : arms) {
              std::vector<double>& x = t[arm];
              std::sort(x.begin(), x.end());
              std::printf(
                "%s,%zu,%zu,%s,%s,%zu,%.1f,%.1f\n",
                kind == Kind::tied ? "tied" : "generic",
                p,
                n,
                miss ? "miss" : "hit",
                armNames[arm],
                reps[arm],
                x[0],
                x[x.size() / 2]
              );
            }
            std::fflush(stdout);
          }
          ++pinTotal;
          pinEqual += statisticsPinned(b, s);
        }
    std::printf(
      "# copy's U'WU and U'Wz bit for bit the shipped leaf's, miss and hit: "
      "%d of %d cells\n",
      pinEqual,
      pinTotal
    );
    std::printf(
      "# shipped cache missed or hit as asked: %d of %d cell-modes\n",
      shippedAsAsked,
      shippedTotal
    );
    if (cacheAsAsked != cacheTotal || shippedAsAsked != shippedTotal)
      selfCheckFailed = true;
    std::printf(
      "# emulated caches missed or hit as asked: %d of %d arm-modes\n",
      cacheAsAsked,
      cacheTotal
    );
  }

} // namespace

int main(int argc, char** argv) {
  std::string what = argc > 1 ? argv[1] : "all";
  bool quick = argc > 2 && std::string(argv[2]) == "quick";
  std::printf(
    "# linear_leaf_factor sha %s\n# compiler %s\n# flags %s\n",
    BENCH_SHA,
    __VERSION__,
    BENCH_FLAGS
  );
  std::mt19937_64 g(20261213);
  if (what == "accuracy" || what == "all")
    accuracy(g);
  if (what == "timing" || what == "all")
    timing(g, quick);
  if (selfCheckFailed)
    std::printf("# SELF-CHECK FAILED\n");
  return selfCheckFailed || sink == 12345.0;
}
