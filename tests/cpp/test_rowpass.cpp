// The row passes of rowpass.hpp against loops written out here: what a pass
// hands its consumers, the values it forms, and the rule every sum of a leaf
// follows, over four sums and over eight whichever of them this build takes,
// and a block of rows at a time in single precision. No sampler, so nothing
// here can agree with a pass by sharing it. Every comparison is to the bit but
// where a sum in single is held to the one in double.

#include "common.hpp"

#include <array>
#include <functional>
#include <numeric>
#include <tuple>
#include <type_traits>

namespace {

constexpr std::size_t numNodes = 7;

/// A map of one tree as a LeafMap holds it in one byte.
std::vector<ByteLeaf> inBytes(const std::vector<std::uint32_t>& leafOf) {
  std::vector<ByteLeaf> bytes(leafOf.size());
  std::transform(leafOf.begin(), leafOf.end(), bytes.begin(),
                 [](std::uint32_t leaf) { return static_cast<ByteLeaf>(leaf); });
  return bytes;
}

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

/// Responses with full mantissas over 24 binades and weights that are no power
/// of two: a product rounds, and adding in another order changes a sum.
template <typename Held>
void fillRows(std::vector<Held>& z, std::vector<double>& w) {
  for (std::size_t i = 0; i < z.size(); ++i) {
    const int scale = static_cast<int>(24.0 * runif01()) - 12;
    z[i] = static_cast<Held>(std::ldexp(runif01() - 0.5, scale));
    w[i] = 0.05 + 4.0 * runif01();
  }
}

/// The number of sums a build spreads a node's rows over, held here because it
/// is part of the draws: eight, but four for doubles in a build for a processor
/// other than arm64 that is not the reference build.
void testNumSums() {
#if defined(__aarch64__) || defined(DBARTS_REFERENCE_BUILD)
  const std::size_t inDouble = 8;
#else
  const std::size_t inDouble = 4;
#endif
  check(sumsPerNode<double> == inDouble, "sums a node in double");
  check(sumsPerNode<float> == 8, "sums a node in float");
}

/// The rule: row i of the data goes to sum number i % numSums, a sum takes its
/// rows in ascending order, and the sums are added in turn. A weighted row's
/// product and its add round once where the processor has an instruction for
/// the two. rows ascends.
template <typename Held>
RowSums sumsByRule(std::size_t numSums, const std::vector<index_t>& rows,
                   const std::vector<Held>& z, const std::vector<double>* w) {
  std::vector<double> response(numSums, 0.0), weight(numSums, 0.0);
  for (const index_t i : rows) {
    const double held = static_cast<double>(z[i]);
    if (w == nullptr) {
      response[i % numSums] += held;
      weight[0] += 1.0;
    } else {
#if defined(__FP_FAST_FMA) || defined(__FMA__)
      response[i % numSums] = std::fma((*w)[i], held, response[i % numSums]);
#else
      response[i % numSums] += (*w)[i] * held;
#endif
      weight[i % numSums] += (*w)[i];
    }
  }
  RowSums sums;
  for (std::size_t s = 0; s < numSums; ++s) {
    sums.response = s == 0 ? response[s] : sums.response + response[s];
    sums.weight = s == 0 ? weight[s] : sums.weight + weight[s];
  }
  return sums;
}

/// The rows of node j, ascending.
std::vector<index_t> rowsOf(const std::vector<std::uint32_t>& leafOf,
                            std::size_t j) {
  std::vector<index_t> rows;
  for (std::size_t i = 0; i < leafOf.size(); ++i)
    if (leafOf[i] == j) rows.push_back(static_cast<index_t>(i));
  return rows;
}

bool same(const RowSums& a, const RowSums& b) {
  return a.weight == b.weight && a.response == b.response;
}

/// The first tree's residual, a later tree's, and the total after the last,
/// over a fit of each kind. A later tree's is formed in the residual's
/// precision, from leaf values held in it, and the others in double.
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
    later[i] = rows.resid[i] + (static_cast<Stored>(fits[i]) -
                                static_cast<Stored>(previousFits[i]));
    total[i] = rows.y[i] - static_cast<double>(rows.resid[i]) + fits[i];
  }

  const auto overFit = [&](const char* kind, const auto& fit) {
    std::vector<Stored> out(n);
    forEachRow<Stored>(n, ResponseLess{rows.y.data(), rows.total.data(), fit},
                       StoreRow{out.data()});
    std::snprintf(what, sizeof what, "%s, %s fit, n = %zu: the first tree's "
                  "residual", type, kind, n);
    check(out == first, what);

    std::vector<double> outTotal(n);
    forEachRow<double>(n, ResponseLess{rows.y.data(), rows.resid.data(), fit},
                       StoreRow{outTotal.data()});
    std::snprintf(what, sizeof what, "%s, %s fit, n = %zu: the total after "
                  "the last tree", type, kind, n);
    check(outTotal == total, what);
  };
  const auto rolled = [&](const char* kind, const auto& fit,
                          const auto& previousFit) {
    // in place, as the sweep rolls it
    std::vector<Stored> out = rows.resid;
    forEachRow<Stored>(n, ResidualRolled{out.data(), fit, previousFit},
                       StoreRow{out.data()});
    std::snprintf(what, sizeof what, "%s, %s fit, n = %zu: a later tree's "
                  "residual", type, kind, n);
    check(out == later, what);
  };
  const std::vector<Stored> mu(rows.mu.begin(), rows.mu.end()),
    previousMu(rows.previousMu.begin(), rows.previousMu.end());
  const auto overMaps = [&](const char* kind, const auto& leafOf,
                            const auto& previousLeafOf) {
    overFit(kind,
            GatheredFit{rows.mu.data(), LeafOfRow{leafOf.data()}, numNodes});
    rolled(kind, GatheredFit{mu.data(), LeafOfRow{leafOf.data()}, numNodes},
           GatheredFit{previousMu.data(), LeafOfRow{previousLeafOf.data()},
                       numNodes});
  };
  overMaps("gathered", rows.leafOf, rows.previousLeafOf);
  overMaps("gathered by bytes", inBytes(rows.leafOf),
           inBytes(rows.previousLeafOf));
  overFit("dense", DenseFit{fits.data()});
  if constexpr (std::is_same_v<Stored, double>)
    rolled("dense", DenseFit{fits.data()}, DenseFit{previousFits.data()});
}

/// The fits of 0 to 9 trees summed in tree order, and one tree's added to and
/// taken from a total, over a fit of each kind.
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
      foldFits<std::plus<>>(numTrees, n, fitOf, out.data());
      foldFits<std::multiplies<>>(numTrees, n, fitOf, outProduct.data());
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
  const auto overMap = [&](const char* kind, const auto& map) {
    overFit(kind, [&](std::size_t t) {
      return GatheredFit{mu.data() + t * numNodes,
                         LeafOfRow{map.data() + t * n}, numNodes};
    });
  };
  overMap("gathered", leafOf);
  overMap("gathered by bytes", inBytes(leafOf));
  overFit("dense", [&](std::size_t t) { return DenseFit{fits.data() + t * n}; });
}

/// The sums by node of a pass over every row, beside the store as a sweep takes
/// them, and the sums sumRows() takes of each node's rows:
/// both by the rule over the values the pass stored, weighted and not, and
/// weighted with the weights' own sum left out. \p map is rows.leafOf as a
/// LeafMap of either width holds it.
template <std::size_t numSums, typename Stored, typename Leaf>
void testLeafSumsOnce(const Rows<Stored>& rows, const std::vector<Leaf>& map,
                      const char* type) {
  const std::size_t n = map.size();
  const LeafOfRow leafOf{map.data()};
  const ResponseLess value{rows.y.data(), rows.total.data(),
                           GatheredFit{rows.mu.data(), leafOf, numNodes}};
  std::vector<Stored> z(n), expected(n);
  for (std::size_t i = 0; i < n; ++i)
    expected[i] = static_cast<Stored>(rows.y[i] - rows.total[i] +
                                      rows.mu[rows.leafOf[i]]);
  const RowWeights<LeafSum::response> noWeights;
  const RowWeights<LeafSum::weightAndResponse> weights{rows.weights.data()};

  bool passes = true, lists = true, stored = true;
  NodeSums<LeafSum::response, numSums> response;
  response.reset(numNodes, {});
  forEachRow<Stored>(n, value, StoreRow{z.data()},
                     AddToNode{leafOf, noWeights, response});
  stored &= z == expected;
  for (std::size_t j = 0; j < numNodes; ++j) {
    const std::vector<index_t> held = rowsOf(rows.leafOf, j);
    const RowSums byRule = sumsByRule(numSums, held, z, nullptr);
    passes &= response.response(j) == byRule.response;
    // a leaf's rows may come a list at a time, wherever a list ends
    const std::size_t cut = held.size() / 3;
    const auto inLists = [&](const auto& take) {
      take(held.data(), cut);
      take(held.data(), 0);
      take(held.data() + cut, held.size() - cut);
    };
    lists &= same(sumRows<numSums>(z.data(), OneList{held.data(), held.size()},
                                   noWeights),
                  byRule) &&
             same(sumRows<numSums>(z.data(), inLists, noWeights), byRule);
  }

  NodeSums<LeafSum::weightAndResponse, numSums> weighted;
  weighted.reset(numNodes, {});
  std::fill(z.begin(), z.end(), Stored(0));
  forEachRow<Stored>(n, value, StoreRow{z.data()},
                     AddToNode{leafOf, weights, weighted});
  stored &= z == expected;
  for (std::size_t j = 0; j < numNodes; ++j) {
    const std::vector<index_t> held = rowsOf(rows.leafOf, j);
    const RowSums byRule = sumsByRule(numSums, held, z, &rows.weights);
    passes &= same({weighted.weight(j), weighted.response(j)}, byRule);
    lists &= same(sumRows<numSums>(z.data(), OneList{held.data(), held.size()},
                                   weights),
                  byRule);
  }

  NodeSums<LeafSum::weightedResponse, numSums> beside;
  beside.reset(numNodes, {});
  std::fill(z.begin(), z.end(), Stored(0));
  forEachRow<Stored>(
    n, value, StoreRow{z.data()},
    AddToNode{leafOf,
              RowWeights<LeafSum::weightedResponse>{rows.weights.data()},
              beside});
  stored &= z == expected;
  for (std::size_t j = 0; j < numNodes; ++j)
    passes &= beside.response(j) == weighted.response(j);

  char what[160];
  std::snprintf(what, sizeof what, "%s, n = %zu: a pass takes %zu sums a node "
                "by the rule", type, n, numSums);
  check(passes, what);
  std::snprintf(what, sizeof what, "%s, n = %zu: a list of rows takes %zu sums "
                "by the rule", type, n, numSums);
  check(lists, what);
  std::snprintf(what, sizeof what, "%s, n = %zu: the rows stored beside %zu "
                "sums a node", type, n, numSums);
  check(stored, what);
}

/// Every row, as a root holds them, by the rule: read in place and through a
/// list alike.
template <typename Stored, std::size_t numSums>
void testAllRowsOnce(std::size_t n, const char* type) {
  std::vector<Stored> z(n);
  std::vector<double> w(n);
  fillRows(z, w);
  std::vector<index_t> all(n);
  std::iota(all.begin(), all.end(), index_t{0});
  const RowWeights<LeafSum::response> noWeights;
  const RowWeights<LeafSum::weightAndResponse> weights{w.data()};
  bool follows = true;
  const index_t* const reads[] = {nullptr, all.data()};
  for (const index_t* rows : reads) {
    follows &= same(sumRows<numSums>(z.data(), OneList{rows, n}, noWeights),
                    sumsByRule(numSums, all, z, nullptr));
    follows &= same(sumRows<numSums>(z.data(), OneList{rows, n}, weights),
                    sumsByRule(numSums, all, z, &w));
  }
  char what[160];
  std::snprintf(what, sizeof what, "%s, n = %zu: every row takes %zu sums by "
                "the rule", type, n, numSums);
  check(follows, what);
}

/// The sums of the two sides of a split, taken where the rows lie, are by the
/// rule those of each side's rows in a list of their own, for every row and for
/// a node's, whatever the side the split favors.
template <typename Stored, std::size_t numSums>
void testSplitSumsOnce(std::size_t n, const char* type) {
  std::vector<Stored> z(n);
  std::vector<double> w(n);
  fillRows(z, w);
  std::vector<index_t> all(n), some;
  std::iota(all.begin(), all.end(), index_t{0});
  for (const index_t i : all)
    if (runif01() < 0.4) some.push_back(i);
  const RowWeights<LeafSum::response> noWeights;
  const RowWeights<LeafSum::weightAndResponse> weights{w.data()};
  bool follows = true;
  for (const double onRight : {0.0, 0.1, 0.5, 1.0}) {
    std::vector<std::uint8_t> right(n);
    for (std::uint8_t& r : right) r = runif01() < onRight;
    const auto goesRight = [&](std::size_t i) { return right[i] != 0; };
    for (const std::vector<index_t>* rows : {&all, &some}) {
      std::vector<index_t> sides[2];
      for (const index_t i : *rows) sides[right[i]].push_back(i);
      const auto check = [&](const SplitSums& split,
                             const std::vector<double>* byWeight) {
        follows &= split.numOnLeft == sides[0].size() &&
                   same(split.left, sumsByRule(numSums, sides[0], z, byWeight)) &&
                   same(split.right, sumsByRule(numSums, sides[1], z, byWeight));
      };
      const index_t* const reads[] = {rows->data(), nullptr};
      for (const index_t* list : reads) {
        if (list == nullptr && rows != &all) continue;
        check(sumSplit<numSums>(z.data(), OneList{list, rows->size()},
                                noWeights, goesRight),
              nullptr);
        check(sumSplit<numSums>(z.data(), OneList{list, rows->size()}, weights,
                                goesRight), &w);
      }
    }
  }
  char what[160];
  std::snprintf(what, sizeof what, "%s, n = %zu: each side of a split takes %zu "
                "sums by the rule", type, n, numSums);
  check(follows, what);
}

template <typename Stored>
void testLeafSums(std::size_t n, const char* type) {
  for (int draw = 0; draw < 4; ++draw) {
    Rows<Stored> rows(n);
    fillRows(rows.y, rows.weights);
    const auto overMap = [&](const auto& map) {
      testLeafSumsOnce<4>(rows, map, type);
      testLeafSumsOnce<8>(rows, map, type);
    };
    overMap(rows.leafOf);
    overMap(inBytes(rows.leafOf));
    testAllRowsOnce<Stored, 4>(n, type);
    testAllRowsOnce<Stored, 8>(n, type);
    testSplitSumsOnce<Stored, 4>(n, type);
    testSplitSumsOnce<Stored, 8>(n, type);
  }
}

/// A consumer that writes down its calls and fixes its batch at Batch.
template <std::size_t Batch, typename Stored>
struct Recorder {
  static constexpr std::size_t batch = Batch;
  int id;
  std::vector<std::tuple<int, std::size_t, std::size_t, Stored>>& calls;

  template <std::size_t lane>
  void operator()(std::size_t i, Lane<lane>, Stored value) const {
    calls.emplace_back(id, i, lane, value);
  }
};

/// Two consumers of one pass: each is handed every row once, in order, with
/// its number modulo the batch as its lane and its converted value, and the
/// first has finished a batch before the second starts it.
template <std::size_t Batch, typename Stored>
void testCalls(std::size_t n, const char* type) {
  using Calls =
    std::vector<std::tuple<int, std::size_t, std::size_t, Stored>>;
  auto valueOf = [](std::size_t i) { return static_cast<double>(i) / 3.0; };
  Calls expected, calls;
  for (std::size_t first = 0; first < n;) {
    const std::size_t width = n - first < Batch ? 1 : Batch;
    for (int id = 0; id < 2; ++id)
      for (std::size_t i = first; i < first + width; ++i)
        expected.emplace_back(id, i, i % Batch,
                              static_cast<Stored>(valueOf(i)));
    first += width;
  }
  forEachRow<Stored>(n, valueOf, Recorder<Batch, Stored>{0, calls},
                     Recorder<Batch, Stored>{1, calls});
  char what[160];
  std::snprintf(what, sizeof what, "%s, batches of %zu, n = %zu: the calls",
                type, Batch, n);
  check(calls == expected, what);
}

/// The rows of a list held in single precision are summed in double beside
/// weights in double, as they are: a third is n times the float nearest it, and
/// ones a sum in single loses beside 2^24 are kept.
void testFloatRows() {
  const std::size_t n = 1003;
  const std::vector<float> thirds(n, 1.0f / 3.0f);
  const std::vector<double> ones(n, 1.0);
  const double sum = static_cast<double>(n) * static_cast<double>(thirds[0]);
  const OneList all{nullptr, n};
  check(sumRows(thirds.data(), all, RowWeights<LeafSum::response>{})
            .response == sum,
        "tied float rows: sum z is n times the stored value");
  check(sumRows(thirds.data(), all,
                RowWeights<LeafSum::weightAndResponse>{ones.data()})
            .response == sum,
        "tied float rows: sum w z is n times the stored value");

  std::vector<float> large(10, 1.0f);
  large[0] = large[5] = 16777216.0f;
  check(sumRows(large.data(), OneList{nullptr, large.size()},
                RowWeights<LeafSum::response>{})
            .response ==
          2.0 * 16777216.0 + 8.0,
        "float rows are added in double");
}

/// The rule in single precision: row i of a block goes to sum i % 8 of its
/// node, in units of the weights' unit; a block is 2,048 rows from row 0 on,
/// the last one shorter; and its sums are added in turn in double, times the
/// unit, to those of the blocks before.
RowSums sumsByBlocks(const std::vector<index_t>& rows,
                     const std::vector<float>& z, const std::vector<double>* w,
                     double unit) {
  RowSums total;
  for (std::size_t r = 0; r < rows.size();) {
    const std::size_t block = rows[r] / 2048;
    float response[8] = {}, weight[8] = {};
    for ( ; r < rows.size() && rows[r] / 2048 == block; ++r) {
      const index_t i = rows[r];
      if (w == nullptr) {
        response[i % 8] += z[i];
        weight[i % 8] += 1.0f;
      } else {
        const float held = static_cast<float>((*w)[i] / unit);
#if defined(__FP_FAST_FMA) || defined(__FMA__)
        response[i % 8] = std::fma(held, z[i], response[i % 8]);
#else
        response[i % 8] += held * z[i];
#endif
        weight[i % 8] += held;
      }
    }
    RowSums ofBlock;
    for (std::size_t s = 0; s < 8; ++s) {
      ofBlock.response += static_cast<double>(response[s]);
      ofBlock.weight += static_cast<double>(weight[s]);
    }
    total.response += unit * ofBlock.response;
    total.weight += unit * ofBlock.weight;
  }
  return total;
}

/// The sums of every row, those of each node's list of rows, whole and in two
/// lists parted where a block ends, and those of the sides of a split of either,
/// in single precision by the rule: to the bit what a pass gives the node.
template <LeafSum kind>
void testSingleLists(const std::vector<float>& z, const std::vector<double>& w,
                     RowWeights<kind, float> held, double unit,
                     const std::vector<std::uint32_t>& leafOf,
                     const char* name) {
  const std::size_t n = z.size();
  const auto* const byWeight = kind == LeafSum::response ? nullptr : &w;
  const auto byRule = [&](const std::vector<index_t>& rows) {
    return sumsByBlocks(rows, z, byWeight, unit);
  };
  const auto goesRight = [](std::size_t i) { return i % 3 == 0; };
  bool lists = true, splits = true;
  const auto hold = [&](const auto& from, const std::vector<index_t>& rows) {
    std::vector<index_t> sides[2];
    for (const index_t i : rows) sides[goesRight(i) ? 1 : 0].push_back(i);
    lists &= same(sumRows(z.data(), from, held), byRule(rows));
    const SplitSums split = sumSplit(z.data(), from, held, goesRight);
    splits &= split.numOnLeft == sides[0].size() &&
              same(split.left, byRule(sides[0])) &&
              same(split.right, byRule(sides[1]));
  };
  std::vector<index_t> all(n);
  std::iota(all.begin(), all.end(), index_t{0});
  hold(OneList{nullptr, n}, all);
  hold(OneList{all.data(), n}, all);
  for (std::size_t j = 0; j < numNodes; ++j) {
    const std::vector<index_t> its = rowsOf(leafOf, j);
    hold(OneList{its.data(), its.size()}, its);
    const std::size_t inFirst = static_cast<std::size_t>(
      std::lower_bound(its.begin(), its.end(), 2048u) - its.begin());
    hold([&](const auto& take) {
      take(its.data(), inFirst);
      take(its.data() + inFirst, its.size() - inFirst);
    }, its);
  }
  char what[160];
  std::snprintf(what, sizeof what, "single, %s, n = %zu: lists of rows by blocks",
                name, n);
  check(lists, what);
  std::snprintf(what, sizeof what, "single, %s, n = %zu: each side of a split by "
                "blocks", name, n);
  check(splits, what);
}

/// A later tree's pass in single precision: the residual it rolls and the sums
/// of each node, unweighted, weighted and with the weights' own left out, by
/// the rule and within 1e-5 of the rows' absolute values of the sums in double.
/// \p scale multiplies the weights.
template <typename MapOf>
void testSinglePass(std::size_t n, double scale, const MapOf& mapOf,
                    const char* width) {
  Rows<float> rows(n);
  for (double& w : rows.weights) w *= scale;
  const std::vector<float> mu(rows.mu.begin(), rows.mu.end()),
    previousMu(rows.previousMu.begin(), rows.previousMu.end());
  std::vector<float> expected(n);
  for (std::size_t i = 0; i < n; ++i)
    expected[i] = rows.resid[i] + (mu[rows.leafOf[i]] -
                                   previousMu[rows.previousLeafOf[i]]);

  double largest = 0.0;
  for (const double w : rows.weights) largest = std::max(largest, w);
  double unit = 1.0;
  while (unit > largest) unit /= 2.0;
  while (2.0 * unit <= largest) unit *= 2.0;

  const auto map = mapOf(rows.leafOf), previousMap = mapOf(rows.previousLeafOf);
  const LeafOfRow leafOf{map.data()};
  // a sweep before this one's, whose weights are not to be seen again
  PassWeights<float> weights;
  weights.assign(std::vector<double>(n + 1, 3.0).data(), n + 1);
  weights.assign(rows.weights.data(), n);

  char what[160];
  const auto pass = [&]<LeafSum kind>(RowWeights<kind, float> held,
                                      const char* sumsName) {
    NodeSums<kind, 8, anyNumNodes, float> sums;
    // what an earlier tree left in the sums is not to be seen again
    std::vector<std::int32_t> nodes(numNodes + 2);
    std::iota(nodes.begin(), nodes.end(), 0);
    sums.reset(numNodes + 2, {nodes.data(), nodes.size()});
    for (std::size_t node = 0; node < numNodes + 2; ++node)
      if constexpr (kind == LeafSum::response) sums.add(3, node, 1.0f);
      else sums.add(3, node, 1.0f, 1.0f);
    sums.endBlock(1.0);
    nodes.resize(numNodes);
    sums.reset(numNodes, {nodes.data(), nodes.size()});

    std::vector<float> z = rows.resid;
    forEachRow<float>(
      n,
      ResidualRolled{z.data(), GatheredFit{mu.data(), leafOf, numNodes},
                     GatheredFit{previousMu.data(),
                                 LeafOfRow{previousMap.data()}, numNodes}},
      StoreRow{z.data()}, AddToNode{leafOf, held, sums});
    std::snprintf(what, sizeof what, "single, %s, %s, n = %zu: the residual",
                  width, sumsName, n);
    check(z == expected, what);

    bool byRule = true, close = true;
    std::vector<float> sizes(n);
    for (std::size_t i = 0; i < n; ++i) sizes[i] = std::fabs(z[i]);
    for (std::size_t j = 0; j < numNodes; ++j) {
      const std::vector<index_t> its = rowsOf(rows.leafOf, j);
      const bool weighted = kind != LeafSum::response;
      const auto* const w = weighted ? &rows.weights : nullptr;
      const RowSums rule = sumsByBlocks(its, z, w, weighted ? unit : 1.0);
      const RowSums inDouble = sumsByRule(8, its, z, w),
                    size = sumsByRule(8, its, sizes, w);
      byRule &= sums.response(j) == rule.response;
      close &= std::fabs(sums.response(j) - inDouble.response) <=
               1e-5 * size.response;
      if constexpr (kind == LeafSum::weightAndResponse) {
        byRule &= sums.weight(j) == rule.weight;
        close &= std::fabs(sums.weight(j) - inDouble.weight) <=
                 1e-5 * size.weight;
      }
    }
    std::snprintf(what, sizeof what, "single, %s, %s, n = %zu: sums by blocks",
                  width, sumsName, n);
    check(byRule, what);
    std::snprintf(what, sizeof what, "single, %s, %s, n = %zu: sums near those "
                  "in double", width, sumsName, n);
    check(close, what);
    if constexpr (kind != LeafSum::weightedResponse)
      testSingleLists(z, rows.weights, held,
                      kind == LeafSum::response ? 1.0 : unit, rows.leafOf,
                      sumsName);
  };
  const HeldWeights<float> held = weights.get();
  pass(held.as<LeafSum::response>(), "unweighted");
  pass(held.as<LeafSum::weightAndResponse>(), "weighted");
  pass(held.as<LeafSum::weightedResponse>(), "beside weights that stand");
}

/// Weights that single precision cannot hold, above its range and below it,
/// sum to finite numbers, and equal ones of any scale to what they are.
void testSingleWeights() {
  const std::size_t n = 2049;
  const std::vector<float> z(n, 0.5f);
  const std::vector<ByteLeaf> map(n, ByteLeaf{0});
  const auto sumsOf = [&](const std::vector<double>& w) {
    PassWeights<float> weights;
    weights.assign(w.data(), n);
    NodeSums<LeafSum::weightAndResponse, 8, anyNumNodes, float> sums;
    const std::int32_t node = 0;
    sums.reset(1, {&node, 1});
    forEachRow<float>(n, HeldValue{z.data()},
                      AddToNode{LeafOfRow{map.data()},
                                weights.get().as<LeafSum::weightAndResponse>(),
                                sums});
    return rowSumsOf(sums, 0, n);
  };
  bool held = true;
  for (const double w : {0.0, 1e-300, 1e-40, 1.0, 1e40, 1e300}) {
    const RowSums sums = sumsOf(std::vector<double>(n, w));
    const double weight = static_cast<double>(n) * w;
    held &= std::fabs(sums.weight - weight) <= 1e-5 * weight &&
            std::fabs(sums.response - 0.5 * weight) <= 1e-5 * weight;
  }
  check(held, "single: equal weights of any scale keep their sums");

  std::vector<double> mixed(n, 1e-40);
  mixed[7] = 1e40;
  const RowSums sums = sumsOf(mixed);
  check(std::fabs(sums.weight - 1e40) <= 1e35 &&
          std::fabs(sums.response - 0.5e40) <= 1e35,
        "single: weights of 1e-40 and 1e40 have finite sums");

  PassWeights<float> weights;
  weights.assign(mixed.data(), n);
  const bool given = weights.get().values != nullptr;
  weights.assign(nullptr, n);
  check(given && weights.get().values == nullptr,
        "single: weights that are taken away are gone");
}

/// A node's sums are added in turn. 1e-16 is below half an ulp of 1, so in
/// that order each small term rounds away, while a pairwise grouping adds the
/// small ones first and returns 1 + 2.2e-16.
void testSumOrder() {
  NodeSums<LeafSum::response, 4> response;
  response.reset(2, {});
  response.add(0, 1, 1.0);
  for (std::size_t s = 1; s < response.count; ++s) response.add(s, 1, 1e-16);
  check(response.response(1) == 1.0, "a node's sums are added in turn");
  check(response.response(0) == 0.0, "a node's sums are its own");
  response.reset(3, {});
  check(response.response(1) == 0.0, "reset zeroes the sums");

  NodeSums<LeafSum::weightAndResponse, 4> weighted;
  weighted.reset(2, {});
  weighted.add(0, 1, 0.5, 2.0);
  for (std::size_t s = 1; s < weighted.count; ++s)
    weighted.add(s, 1, 0.5, 2e-16);
  check(weighted.response(1) == 1.0 && weighted.weight(1) == 2.0,
        "a node's weighted sums are added in turn");
  check(weighted.response(0) == 0.0 && weighted.weight(0) == 0.0,
        "a node's weighted sums are its own");
  weighted.reset(3, {});
  check(weighted.response(1) == 0.0 && weighted.weight(1) == 0.0,
        "reset zeroes the weighted sums");
}

}  // namespace

void runRowPassTests() {
  const std::uint64_t savedRngState = rngState;
  rngState = 20261220u;
  for (std::size_t n : {0u, 1u, 2u, 3u, 4u, 5u, 6u, 7u, 8u, 9u, 10u, 11u, 15u,
                        16u, 17u, 1000u, 1001u, 1002u, 1003u, 1004u, 1005u,
                        1006u, 1007u}) {
    testValues<double>(n, "double");
    testValues<float>(n, "float");
    testLeafSums<double>(n, "double");
    testLeafSums<float>(n, "float");
    testCalls<1, double>(n, "double");
    testCalls<4, float>(n, "float");
    testCalls<8, double>(n, "double");
    testFolds(n);
  }
  for (std::size_t n : {3u, 8u, 2047u, 2048u, 2049u, 5003u})
    for (const double scale : {1.0, 1e-40, 1e40}) {
      testSinglePass(n, scale, inBytes, "bytes");
      testSinglePass(n, scale, std::identity{}, "wide");
    }
  testSingleWeights();
  testNumSums();
  testFloatRows();
  testSumOrder();
  static_assert(passBatch<StoreRow<double>>() == 4 &&
                  passBatch<StoreRow<float>, Recorder<8, float>>() == 8,
                "a pass takes the batch its consumers fix");
  rngState = savedRngState;
  printf("ok: row passes against written-out loops\n");
}
