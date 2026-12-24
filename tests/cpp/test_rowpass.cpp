// The row passes of rowpass.hpp against loops written out here: what a pass
// hands its consumers, the values it forms, where each row is summed and in
// what order. No sampler, so nothing here can agree with a pass by sharing it.
// Every comparison is to the bit.

#include "common.hpp"

#include <array>
#include <functional>
#include <tuple>
#include <type_traits>

namespace {

constexpr std::size_t numNodes = 7;

/// One tree's and the next one's leaf values and maps, over the odd nodes,
/// with a response, a total, a residual and weights.
template <typename Stored>
struct Rows {
  std::vector<double> y, total, weights, mu, previousMu;
  std::vector<std::uint32_t> leafOf, previousLeafOf;
  std::vector<Stored> resid;

  explicit Rows(std::size_t n)
    : y(n), total(n), weights(n), mu(numNodes), previousMu(numNodes), leafOf(n),
      previousLeafOf(n), resid(n) {
    for (std::size_t j = 0; j < numNodes; ++j) {
      mu[j] = runif01() - 0.5;
      previousMu[j] = runif01() - 0.5;
    }
    for (std::size_t i = 0; i < n; ++i) {
      y[i] = runif01() - 0.5;
      total[i] = runif01() - 0.5;
      weights[i] = 0.05 + 4.0 * runif01();
      resid[i] = static_cast<Stored>(runif01() - 0.5);
      leafOf[i] = 1u + 2u * static_cast<std::uint32_t>(3.0 * runif01());
      previousLeafOf[i] = 1u + 2u * static_cast<std::uint32_t>(3.0 * runif01());
    }
  }
};

/// Row i's bank among n rows, as the draws have it.
std::size_t bankOf(std::size_t i, std::size_t n) {
  const std::size_t head = n % 4;
  return i < head ? 0 : (i - head) % 4;
}

/// Node j's sum of terms, by bank and then left to right.
double sumByBank(const std::vector<double>& terms,
                 const std::vector<std::uint32_t>& leafOf, std::size_t j) {
  double banks[4] = {0.0, 0.0, 0.0, 0.0};
  for (std::size_t i = 0; i < terms.size(); ++i)
    if (leafOf[i] == j) banks[bankOf(i, terms.size())] += terms[i];
  return ((banks[0] + banks[1]) + banks[2]) + banks[3];
}

/// The first tree's residual, a later tree's, and the total after the last,
/// over a fit of either kind.
template <typename Stored>
void testValues(std::size_t n, const char* type) {
  char what[160];
  Rows<Stored> rows(n);
  std::vector<double> fits(n), previousFits(n);
  for (std::size_t i = 0; i < n; ++i) {
    fits[i] = rows.mu[rows.leafOf[i]];
    previousFits[i] = rows.previousMu[rows.previousLeafOf[i]];
  }
  std::vector<Stored> first(n), later(n);
  std::vector<double> total(n);
  for (std::size_t i = 0; i < n; ++i) {
    first[i] = static_cast<Stored>(rows.y[i] - rows.total[i] + fits[i]);
    later[i] = static_cast<Stored>(static_cast<double>(rows.resid[i]) +
                                   (fits[i] - previousFits[i]));
    total[i] = rows.y[i] - static_cast<double>(rows.resid[i]) + fits[i];
  }

  auto overFit = [&](const char* kind, auto fit, auto previousFit) {
    std::vector<Stored> out(n);
    forEachRow<Stored>(n, ResponseLess{rows.y.data(), rows.total.data(), fit},
                       StoreRow{out.data()});
    std::snprintf(what, sizeof what, "%s, %s fit, n = %zu: the first tree's "
                  "residual", type, kind, n);
    check(out == first, what);

    // in place, as the sweep rolls it
    out = rows.resid;
    forEachRow<Stored>(n, ResidualRolled{out.data(), fit, previousFit},
                       StoreRow{out.data()});
    std::snprintf(what, sizeof what, "%s, %s fit, n = %zu: a later tree's "
                  "residual", type, kind, n);
    check(out == later, what);

    std::vector<double> outTotal(n);
    forEachRow<double>(n, ResponseLess{rows.y.data(), rows.resid.data(), fit},
                       StoreRow{outTotal.data()});
    std::snprintf(what, sizeof what, "%s, %s fit, n = %zu: the total after "
                  "the last tree", type, kind, n);
    check(outTotal == total, what);
  };
  overFit("gathered",
          GatheredFit{rows.mu.data(), rows.leafOf.data(), numNodes},
          GatheredFit{rows.previousMu.data(), rows.previousLeafOf.data(),
                      numNodes});
  overFit("dense", DenseFit{fits.data()}, DenseFit{previousFits.data()});
}

/// The fits of 0 to 9 trees summed in tree order, and one tree's added to and
/// taken from a total, over a fit of either kind.
void testFolds(std::size_t n) {
  char what[160];
  constexpr std::size_t maxTrees = 9;
  std::vector<double> held(n), mu(maxTrees * numNodes), fits(maxTrees * n);
  std::vector<std::uint32_t> leafOf(maxTrees * n);
  for (double& v : held) v = runif01() - 0.5;
  for (double& v : mu) v = std::exp(8.0 * (runif01() - 0.5)) - 1.0;
  for (std::size_t t = 0; t < maxTrees; ++t)
    for (std::size_t i = 0; i < n; ++i) {
      leafOf[t * n + i] = static_cast<std::uint32_t>(numNodes * runif01());
      fits[t * n + i] = mu[t * numNodes + leafOf[t * n + i]];
    }
  auto overFit = [&](const char* kind, auto fitOf) {
    for (std::size_t numTrees = 0; numTrees <= maxTrees; ++numTrees) {
      std::vector<double> expected(held), out(held), product(held),
        outProduct(held);
      for (std::size_t t = 0; t < numTrees; ++t)
        for (std::size_t i = 0; i < n; ++i) {
          expected[i] += fits[t * n + i];
          product[i] *= fits[t * n + i];
        }
      foldFits<std::plus<>>(numTrees, n, fitOf, out.data(),
                            StoreRow{out.data()});
      foldFits<std::multiplies<>>(numTrees, n, fitOf, outProduct.data(),
                                  StoreRow{outProduct.data()});
      std::snprintf(what, sizeof what, "%s fit, n = %zu: %zu trees folded in "
                    "tree order", kind, n, numTrees);
      check(out == expected && outProduct == product, what);
    }
    std::vector<double> sum(held), difference(held), out(held);
    for (std::size_t i = 0; i < n; ++i) {
      sum[i] += fits[i];
      difference[i] -= fits[i];
    }
    forEachRow<double>(n, fitOf(0), AddRow{out.data()});
    std::snprintf(what, sizeof what, "%s fit, n = %zu: added to a total and "
                  "taken from it", kind, n);
    const bool adds = out == sum;
    out = held;
    forEachRow<double>(n, fitOf(0), SubtractRow{out.data()});
    check(adds && out == difference, what);
  };
  overFit("gathered", [&](std::size_t t) {
    return GatheredFit{mu.data() + t * numNodes, leafOf.data() + t * n,
                       numNodes};
  });
  overFit("dense", [&](std::size_t t) { return DenseFit{fits.data() + t * n}; });
}

/// The largest magnitudes a pass folds, of its values and of an array beside
/// them: whichever row holds one, of either sign, a NaN passed over.
void testMagnitudes(std::size_t n) {
  char what[160];
  std::vector<double> values(n), beside(n), out(n);
  for (std::size_t i = 0; i < n; ++i) {
    values[i] = 0.001 * static_cast<double>(i % 5);
    beside[i] = -0.002 * static_cast<double>(i % 3);
  }
  auto folded = [&](double& largestBeside) {
    LargestMagnitude ofValues, ofBeside;
    forEachRow<double>(n, DenseFit{values.data()}, StoreRow{out.data()},
                       FoldMagnitude{ofValues},
                       FoldMagnitudeOf{beside.data(), ofBeside});
    largestBeside = ofBeside.value();
    return ofValues.value();
  };
  bool found = true;
  for (std::size_t at = 0; at < n; ++at) {
    const double value = values[at], other = beside[at];
    const std::size_t next = (at + 1) % n;
    const double nextValue = values[next];
    values[at] = at % 2 == 0 ? -7.0 : 7.0;
    beside[at] = at % 2 == 0 ? 9.0 : -9.0;
    if (next != at) values[next] = std::numeric_limits<double>::quiet_NaN();
    double largestBeside = 0.0;
    found = found && folded(largestBeside) == 7.0 && largestBeside == 9.0;
    values[next] = nextValue;
    values[at] = value;
    beside[at] = other;
  }
  double ofNone = 0.0;
  if (n == 0) found = folded(ofNone) == 0.0 && ofNone == 0.0;
  std::snprintf(what, sizeof what,
                "n = %zu: the largest magnitude in every row", n);
  check(found, what);

  // by weight: each row on its own side, whichever that is, and what is stored
  // for the rows out alone
  bool apart = true;
  for (std::size_t at = 0; at < n; ++at) {
    std::vector<double> weights(n), each(n), held(n, 0.5);
    for (std::size_t i = 0; i < n; ++i) {
      weights[i] = (i + at) % 3 == 0 ? 0.0 : 2.0;
      each[i] = i == at ? -9.0 : 1.0;
    }
    LargestByWeight ofValue{weights.data(), {}, {}},
      ofArray{weights.data(), {}, {}};
    forEachRow<double>(n, DenseFit{each.data()},
                       StoreRowOut{held.data(), weights.data()},
                       FoldMagnitude{ofValue},
                       FoldMagnitudeOf{each.data(), ofArray});
    double in = 0.0, out = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
      double& side = weights[i] > 0.0 ? in : out;
      side = std::max(side, std::fabs(each[i]));
      apart = apart && held[i] == (weights[i] > 0.0 ? 0.5 : each[i]);
    }
    for (const LargestByWeight* largest : {&ofValue, &ofArray})
      apart = apart && largest->in.value() == in && largest->out.value() == out;
  }
  std::snprintf(what, sizeof what, "n = %zu: rows in and rows out apart", n);
  check(apart, what);

  // a fold of trees hands on what it stores: +5 and then -5 leaves nothing in
  // the total, so only the pass over four trees sees it, and a last tree of 7
  // only the pass over that one
  std::vector<double> plus(n, 5.0), minus(n, -5.0), last(n, 7.0), none(n, 0.0);
  const auto foldedOver = [&](const std::array<const double*, 5>& trees) {
    std::vector<double> total(n, 0.0);
    LargestMagnitude largest;
    foldFits<std::plus<>>(
      trees.size(), n, [&](std::size_t t) { return DenseFit{trees[t]}; },
      total.data(), StoreRow{total.data()}, FoldMagnitude{largest});
    return largest.value();
  };
  const double* zero = none.data();
  std::snprintf(what, sizeof what, "n = %zu: a fold of trees hands on each "
                "value it stores", n);
  check(foldedOver({zero, zero, zero, plus.data(), minus.data()}) ==
            (n == 0 ? 0.0 : 5.0) &&
          foldedOver({zero, zero, zero, zero, last.data()}) ==
            (n == 0 ? 0.0 : 7.0),
        what);
}

/// Gives rows runs in one node, of 1 to 12 rows, over nodes 0, 1, 3 and 5:
/// node 0 is where a lane's run starts.
void runLeaves(std::vector<std::uint32_t>& leafOf) {
  for (std::size_t i = 0; i < leafOf.size(); ) {
    const std::uint32_t node =
      runif01() < 0.25 ? 0u : 1u + 2u * static_cast<std::uint32_t>(3.0 * runif01());
    const std::size_t end =
      std::min(leafOf.size(), i + 1 + static_cast<std::size_t>(12.0 * runif01()));
    for ( ; i < end; ++i) leafOf[i] = node;
  }
}

/// The sums by node of the stored values, weighted and not, beside the store
/// and the warm-up, as a sweep takes them: gathered straight into the banks or
/// in runs, over leaves drawn row by row or in runs.
template <typename Stored, bool inRuns>
void testLeafSums(std::size_t n, bool leavesInRuns, const char* type) {
  char what[160];
  Rows<Stored> rows(n);
  if (leavesInRuns) runLeaves(rows.leafOf);
  const char* form = inRuns ? "runs" : "banks";
  const char* leaves = leavesInRuns ? "leaves in runs" : "leaves by row";
  std::vector<index_t> order(n);
  std::vector<double> values(n), products(n);
  for (std::size_t i = 0; i < n; ++i) {
    values[i] = static_cast<double>(static_cast<Stored>(
      rows.y[i] - rows.total[i] + rows.mu[rows.leafOf[i]]));
    products[i] = rows.weights[i] * values[i];
  }
  const ResponseLess value{
    rows.y.data(), rows.total.data(),
    GatheredFit{rows.mu.data(), rows.leafOf.data(), numNodes}};
  LeafBanks<LeafSum::response> response;
  LeafBanks<LeafSum::weightAndResponse> weighted;
  auto expectSums = [&](auto total, const std::vector<double>& terms,
                        const char* of) {
    bool same = true;
    for (std::size_t j = 0; j < numNodes; ++j)
      same &= total(j) == sumByBank(terms, rows.leafOf, j);
    std::snprintf(what, sizeof what, "%s, %s, %s, n = %zu: %s by node", type,
                  form, leaves, n, of);
    check(same, what);
  };

  std::vector<Stored> out(n);
  response.reset(numNodes);
  gatherInBanks<LeafSum::response, inRuns>(response, [&](auto& sums) {
    forEachRow<Stored>(
      n, value, WarmRows{order.data()}, StoreRow{out.data()},
      AddToLeaf<LeafSum::response, std::remove_reference_t<decltype(sums)>>{
        rows.leafOf.data(), {}, sums});
  });
  expectSums([&](std::size_t j) { return response.response(j); }, values,
             "sum z");

  weighted.reset(numNodes);
  gatherInBanks<LeafSum::weightAndResponse, inRuns>(weighted, [&](auto& sums) {
    forEachRow<Stored>(
      n, value, WarmRows{order.data()}, StoreRow{out.data()},
      AddToLeaf<LeafSum::weightAndResponse,
                std::remove_reference_t<decltype(sums)>>{
        rows.leafOf.data(),
        RowWeights<LeafSum::weightAndResponse>{rows.weights.data()}, sums});
  });
  expectSums([&](std::size_t j) { return weighted.response(j); }, products,
             "sum w z");
  expectSums([&](std::size_t j) { return weighted.weight(j); }, rows.weights,
             "sum w");

  bool stored = true;
  for (std::size_t i = 0; i < n; ++i)
    stored &= static_cast<double>(out[i]) == values[i];
  std::snprintf(what, sizeof what, "%s, %s, %s, n = %zu: the rows stored "
                "beside the sums", type, form, leaves, n);
  check(stored, what);
}

/// A consumer that writes down its calls and fixes its batch at Batch.
template <std::size_t Batch, typename Stored>
struct Recorder {
  static constexpr std::size_t batch = Batch;
  int id;
  std::vector<
    std::tuple<int, std::size_t, std::size_t, std::size_t, Stored>>& calls;

  template <std::size_t index, std::size_t width>
  void operator()(std::size_t i, Lane<index, width> lane, Stored value) const {
    calls.emplace_back(id, i, lane, width, value);
  }
};

/// Two consumers of one pass: each is handed every row once, in order, with
/// its lane, the width of its batch and its converted value, and the first has
/// finished a batch before the second starts it.
template <std::size_t Batch, typename Stored>
void testCalls(std::size_t n, const char* type) {
  using Calls = std::vector<
    std::tuple<int, std::size_t, std::size_t, std::size_t, Stored>>;
  auto valueOf = [](std::size_t i) { return static_cast<double>(i) / 3.0; };
  Calls expected, calls;
  for (std::size_t first = 0; first < n;) {
    const std::size_t width = first < n % Batch ? 1 : Batch;
    for (int id = 0; id < 2; ++id)
      for (std::size_t lane = 0; lane < width; ++lane)
        expected.emplace_back(id, first + lane, lane, width,
                              static_cast<Stored>(valueOf(first + lane)));
    first += width;
  }
  forEachRow<Stored>(n, valueOf, Recorder<Batch, Stored>{0, calls},
                     Recorder<Batch, Stored>{1, calls});
  char what[160];
  std::snprintf(what, sizeof what, "%s, batches of %zu, n = %zu: the calls",
                type, Batch, n);
  check(calls == expected, what);
}

/// Responses with full mantissas over 24 binades and weights that are no power
/// of two: a product rounds, so fusing it with its add changes the sum, and so
/// does adding in another order.
template <typename Held>
void fillRows(std::vector<Held>& z, std::vector<double>& w) {
  for (std::size_t i = 0; i < z.size(); ++i) {
    const int scale = static_cast<int>(24.0 * runif01()) - 12;
    z[i] = static_cast<Held>(std::ldexp(runif01() - 0.5, scale));
    w[i] = 0.05 + 4.0 * runif01();
  }
}

/// x to its leading 26 bits.
double leading26(double x) {
  int exponent;
  const double fraction = std::frexp(x, &exponent);
  return std::ldexp(std::trunc(std::ldexp(fraction, 26)), exponent - 26);
}

/// Makes exact the products of the head, rows rowAt(0) to rowAt(n % 5 - 1):
/// whether a head row's product fuses with its add is the compiler's choice
/// for each copy of the code, which may vectorize the head and form the
/// products apart, and not something this code sets.
template <typename Held, typename RowAt>
void exactHead(std::vector<Held>& z, std::vector<double>& w, std::size_t n,
               const RowAt& rowAt) {
  for (std::size_t m = 0; m < n % 5; ++m) {
    const std::size_t i = rowAt(m);
    z[i] = static_cast<Held>(leading26(static_cast<double>(z[i])));
    w[i] = leading26(w[i]);
  }
}

/// sumRows' order written out over rows 0 to n - 1 as zAt and wAt give them:
/// the n % 5 first rows one by one, then fives, each five summed first, its
/// products formed apart from the adds.
template <typename ZAt, typename WAt>
RowSums sumsInOrder(std::size_t n, const ZAt& zAt, const WAt& wAt,
                    double& sumZ) {
  RowSums sums;
  sumZ = 0.0;
  std::size_t m = 0;
  for ( ; m < n % 5; ++m) {
    sumZ += zAt(m);
    sums.weight += wAt(m);
    sums.response += wAt(m) * zAt(m);
  }
  for ( ; m < n; m += 5) {
    const double p0 = wAt(m) * zAt(m), p1 = wAt(m + 1) * zAt(m + 1),
                 p2 = wAt(m + 2) * zAt(m + 2), p3 = wAt(m + 3) * zAt(m + 3),
                 p4 = wAt(m + 4) * zAt(m + 4);
    sumZ += zAt(m) + zAt(m + 1) + zAt(m + 2) + zAt(m + 3) + zAt(m + 4);
    sums.weight += wAt(m) + wAt(m + 1) + wAt(m + 2) + wAt(m + 3) + wAt(m + 4);
    sums.response += p0 + p1 + p2 + p3 + p4;
  }
  return sums;
}

/// sumRows over rows in place and through an index, weighted and not, once.
template <typename Held>
void testSumRowsOnce(std::size_t n, const char* type) {
  const std::size_t numRows = 2 * n + 1;
  std::vector<Held> z(numRows);
  std::vector<double> w(numRows);
  fillRows(z, w);
  std::vector<index_t> scattered(n);
  for (std::size_t m = 0; m < n; ++m)
    scattered[m] = static_cast<index_t>((7 * m + 3) % numRows);
  exactHead(z, w, n, [](std::size_t m) { return m; });
  exactHead(z, w, n, [&](std::size_t m) { return scattered[m]; });

  for (const index_t* rows : {static_cast<const index_t*>(nullptr),
                              static_cast<const index_t*>(scattered.data())}) {
    auto zAt = [&](std::size_t m) {
      return static_cast<double>(z[rows == nullptr ? m : rows[m]]);
    };
    auto wAt = [&](std::size_t m) { return w[rows == nullptr ? m : rows[m]]; };
    double sumZ;
    const RowSums expected = sumsInOrder(n, zAt, wAt, sumZ);
    const char* how = rows == nullptr ? "in place" : "indexed";
    char what[160];
    const RowSums plain =
      sumRows(z.data(), rows, n, RowWeights<LeafSum::response>{});
    std::snprintf(what, sizeof what, "%s, %s, n = %zu: sumRows", type, how, n);
    check(plain.weight == static_cast<double>(n) && plain.response == sumZ,
          what);
    const RowSums weighted = sumRows(
      z.data(), rows, n, RowWeights<LeafSum::weightAndResponse>{w.data()});
    std::snprintf(what, sizeof what, "%s, %s, n = %zu: weighted sumRows", type,
                  how, n);
    check(weighted.weight == expected.weight &&
            weighted.response == expected.response,
          what);
  }
}

/// testSumRowsOnce() over eight draws.
template <typename Held>
void testSumRows(std::size_t n, const char* type) {
  for (int draw = 0; draw < 8; ++draw) testSumRowsOnce<Held>(n, type);
}

/// A root sums its rows in place, in row order, whatever order its span of
/// indices holds them in: summed through the span, they come out otherwise.
template <typename Held>
void testRootInRowOrder(const char* type) {
  const std::size_t n = 1003;
  std::vector<Held> z(n);
  std::vector<double> w(n);
  fillRows(z, w);
  exactHead(z, w, n, [](std::size_t m) { return m; });
  std::vector<index_t> indices(n);
  Tree tree;
  tree.initialize(indices.data(), n);
  std::reverse(indices.begin(), indices.end());

  auto zAt = [&](std::size_t m) { return static_cast<double>(z[m]); };
  auto wAt = [&](std::size_t m) { return w[m]; };
  auto zBack = [&](std::size_t m) { return static_cast<double>(z[n - 1 - m]); };
  auto wBack = [&](std::size_t m) { return w[n - 1 - m]; };
  double sumZ, sumZBack;
  const RowSums expected = sumsInOrder(n, zAt, wAt, sumZ);
  const RowSums back = sumsInOrder(n, zBack, wBack, sumZBack);
  char what[160];
  std::snprintf(what, sizeof what, "%s: rows summed backward differ", type);
  check(sumZBack != sumZ || back.response != expected.response, what);

  const Node& root = tree.at(0);
  tree.computeLeafStats(0, z.data(), nullptr);
  std::snprintf(what, sizeof what, "%s: the root sums z in row order", type);
  check(root.sumWeights == static_cast<double>(n) &&
          root.sumWeightedResponse == sumZ,
        what);
  tree.computeLeafStats(0, z.data(), w.data());
  std::snprintf(what, sizeof what, "%s: the root sums w and w z in row order",
                type);
  check(root.sumWeights == expected.weight &&
          root.sumWeightedResponse == expected.response,
        what);
}

/// A float row is summed as it is stored, and in double. Every response is a
/// third, so a sum taken before the rounding is off by a fixed part of itself;
/// the second array has ones that a sum in single loses beside 2^24.
void testFloatRows() {
  const std::size_t n = 1003;
  const std::vector<double> y(n, 1.0 / 3.0), zeros(n, 0.0), ones(n, 1.0);
  const std::vector<std::uint32_t> leafOf(n, 0);
  std::vector<float> out(n);
  LeafBanks<LeafSum::response> response;
  LeafBanks<LeafSum::weightAndResponse> weighted;
  response.reset(1);
  weighted.reset(1);
  const double held = static_cast<double>(1.0f / 3.0f);
  const ResponseLess value{y.data(), zeros.data(), DenseFit{zeros.data()}};
  forEachRow<float>(n, value, StoreRow{out.data()},
                    AddToLeaf<LeafSum::response>{leafOf.data(), {},
                                                 response});
  check(response.response(0) == static_cast<double>(n) * held,
        "tied float rows: sum z is n times the stored value");
  forEachRow<float>(n, value, StoreRow{out.data()},
                    AddToLeaf<LeafSum::weightAndResponse>{
                      leafOf.data(),
                      RowWeights<LeafSum::weightAndResponse>{ones.data()},
                      weighted});
  check(weighted.response(0) == static_cast<double>(n) * held,
        "tied float rows: sum w z is n times the stored value");
  check(sumRows(out.data(), nullptr, n, RowWeights<LeafSum::response>{})
            .response ==
          response.response(0),
        "tied float rows: a later read of the rows gives the same sum");

  std::vector<float> large(10, 1.0f);
  large[0] = large[5] = 16777216.0f;
  check(sumRows(large.data(), nullptr, large.size(),
                RowWeights<LeafSum::response>{})
            .response ==
          2.0 * 16777216.0 + 8.0,
        "float rows are added in double");
}

/// The banks combine left to right. 1e-16 is below half an ulp of 1, so in
/// that order each small term rounds away, while a pairwise grouping adds the
/// small ones first and returns 1 + 2.2e-16.
void testBankOrder() {
  LeafBanks<LeafSum::response> banks;
  banks.reset(2);
  banks.add(0, 1, 1.0);
  for (std::size_t bank = 1; bank < banks.count; ++bank)
    banks.add(bank, 1, 1e-16);
  check(banks.response(1) == 1.0, "a node's banks combine left to right");
  check(banks.response(0) == 0.0, "a node's banks are its own");
  banks.reset(3);
  check(banks.response(1) == 0.0, "reset zeroes the banks");

  LeafBanks<LeafSum::weightAndResponse> weighted;
  weighted.reset(2);
  weighted.add(0, 1, 1.0, 2.0);
  for (std::size_t bank = 1; bank < weighted.count; ++bank)
    weighted.add(bank, 1, 1e-16, 2e-16);
  check(weighted.response(1) == 1.0 && weighted.weight(1) == 2.0,
        "a node's two sums combine left to right");
  check(weighted.response(0) == 0.0 && weighted.weight(0) == 0.0,
        "a node's two sums are its own");
  weighted.reset(3);
  check(weighted.response(1) == 0.0 && weighted.weight(1) == 0.0,
        "reset zeroes both sums");
}

}  // namespace

void runRowPassTests() {
  const std::uint64_t savedRngState = rngState;
  rngState = 20261220u;
  for (std::size_t n : {0u, 1u, 2u, 3u, 4u, 5u, 6u, 7u, 8u, 9u, 10u, 11u, 1000u,
                        1001u, 1002u, 1003u, 1004u}) {
    testValues<double>(n, "double");
    testValues<float>(n, "float");
    for (bool leavesInRuns : {false, true}) {
      testLeafSums<double, false>(n, leavesInRuns, "double");
      testLeafSums<float, false>(n, leavesInRuns, "float");
      testLeafSums<double, true>(n, leavesInRuns, "double");
      testLeafSums<float, true>(n, leavesInRuns, "float");
    }
    testSumRows<double>(n, "double");
    testSumRows<float>(n, "float");
    testCalls<1, double>(n, "double");
    testCalls<4, float>(n, "float");
    testCalls<5, double>(n, "double");
    testFolds(n);
    testMagnitudes(n);
  }
  testRootInRowOrder<double>("double");
  testRootInRowOrder<float>("float");
  testFloatRows();
  testBankOrder();
  static_assert(passBatch<StoreRow<double>>() == 4 &&
                  passBatch<StoreRow<float>, Recorder<5, float>>() == 5,
                "a pass takes the batch its consumers fix");
  rngState = savedRngState;
  printf("ok: row passes against written-out loops\n");
}
