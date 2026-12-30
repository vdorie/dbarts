#ifndef TESTS_CPP_TEST_PEER_HPP
#define TESTS_CPP_TEST_PEER_HPP

// The one definition of bartcore::TestPeer, the friend each engine class
// declares for the state no production path reads. Only the component tests
// include it, so production code cannot name these hooks.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <utility>
#include <vector>

#include <external/random.h>

#include <bartcore/chain.hpp>
#include <bartcore/model.hpp>

#include "rowed_tree.hpp"

/// Has no row of a large total take gamma latents, for a test of the
/// Polya-Gamma draws such a row would otherwise not make.
inline constexpr bartcore::GammaRowTestSettings everyRowPolyaGamma{
  .leastTotal = std::numeric_limits<double>::infinity()
};

namespace bartcore {

struct TestPeer {
  // Chain

  /// The working response the chain's trees are fitted to.
  template <IntegrableLeafModel L, typename R>
  static const double* workingResponse(Chain<L, R>& chain) {
    return chain.response_->workingResponse();
  }

  /// The dense per-tree fit slab of forest 0, materialized (the constant leaf
  /// gathers its compact tables into the returned buffer).
  template <IntegrableLeafModel L, typename R>
  static std::vector<double> treeFits(const Chain<L, R>& chain) {
    std::vector<double> out(chain.data_.numObservations *
                            chain.forests_[0].numTrees);
    chain.forestTreeFits(0, out.data());
    return out;
  }
  /// Forest f's per-tree fit slabs, tree-major (numObservations x numTrees).
  template <IntegrableLeafModel L, typename R>
  static void forestTreeFits(const Chain<L, R>& chain, std::size_t f,
                             double* out) {
    chain.forestTreeFits(f, out);
  }
  /// Whether every mean tree's leaf table, the constant leaf's or the vector
  /// leaf's blocks, covers every node the tree holds, which a state read
  /// from the chain flattens.
  template <IntegrableLeafModel L, typename R>
  static bool leafTablesCoverTrees(const Chain<L, R>& chain) {
    for (const auto& forest : chain.forests_)
      for (std::size_t t = 0; t < forest.numTrees; ++t) {
        std::size_t nodes = forest.trees[t].nodes.size();
        if constexpr (Chain<L, R>::leafIsConstant) {
          if (forest.muByTree[t].size() < nodes) return false;
        } else if constexpr (L::hasVectorParams) {
          if (forest.paramsByTree[t].size() < nodes * forest.leaf.numParams())
            return false;
        }
      }
    return true;
  }
  /// One tree's leaf by row, as a LeafMap of either width holds it.
  struct HeldLeaves {
    const LeafMap* map;
    std::size_t tree;

    std::uint32_t operator[](std::size_t i) const {
      return static_cast<std::uint32_t>(map->at(tree, i));
    }
  };
  /// The rows of every tree \p map has room for, and the bytes it takes.
  static std::size_t numLeavesHeld(const LeafMap& map) {
    return std::visit([](const auto& leaves) { return leaves.size(); },
                      map.leaves_);
  }
  static std::size_t leafMapBytes(const LeafMap& map) {
    return std::visit(
      [](const auto& leaves) { return leaves.capacity() * sizeof(leaves[0]); },
      map.leaves_);
  }
  static bool leafMapIsWide(const LeafMap& map) {
    return map.leaves_.index() != 0;
  }
  /// Calls visit(map) for the map of the training rows of each mean forest,
  /// then for each map of the test rows, the variance forest's last.
  template <IntegrableLeafModel L, typename R, typename Visit>
  static void eachLeafMap(Chain<L, R>& chain, Visit&& visit) {
    for (auto& forest : chain.forests_) visit(forest.leafOf);
    for (auto& forest : chain.forests_) visit(forest.testLeaves.leafOf_);
    if (chain.varianceForest_) visit(chain.varianceForest_->testLeaves.leafOf_);
  }
  /// Has every map of the chain take four bytes a leaf from the first tree of
  /// more than \p maxByteNodes nodes, 0 for from the start.
  template <IntegrableLeafModel L, typename R>
  static void setMaxByteNodes(Chain<L, R>& chain, std::size_t maxByteNodes) {
    eachLeafMap(chain, [&](LeafMap& map) {
      map.maxByteNodes_ = maxByteNodes;
      if (maxByteNodes == 0) map.provideFor(1);
    });
  }
  /// The leaf forest \p f's tree \p t has each row in, by the chain's map.
  template <IntegrableLeafModel L, typename R>
  static std::vector<std::int32_t> leafOfRows(const Chain<L, R>& chain,
                                              std::size_t f, std::size_t t) {
    const auto& forest = chain.forests_[f];
    std::vector<std::int32_t> result(chain.data_.numObservations);
    for (std::size_t i = 0; i < result.size(); ++i)
      result[i] = static_cast<std::int32_t>(forest.leafOf.at(t, i));
    return result;
  }
  /// leafOfRows() for variance tree \p j, by its list: a row out of its leaf's
  /// ascending order is given none.
  template <IntegrableLeafModel L, typename R>
  static std::vector<std::int32_t> varianceLeafOfRows(const Chain<L, R>& chain,
                                                      std::size_t j) {
    const auto& vf = *chain.varianceForest_;
    return leafOfListed(vf.trees[j], vf.listOf(j), vf.numObservations());
  }
  static std::vector<std::int32_t> leafOfListed(const Tree& tree,
                                                const index_t* list,
                                                std::size_t numRows) {
    std::vector<std::int32_t> result(numRows, invalidNode);
    tree.forEachLeaf(0, list, [&](std::int32_t leaf, const index_t* rows,
                                  std::size_t count) {
      for (std::size_t k = 0; k < count; ++k)
        if (k == 0 || rows[k] > rows[k - 1]) result[rows[k]] = leaf;
    });
    return result;
  }
  /// Whether every tree, mean and variance, holds a row in every leaf, and
  /// holds in each leaf, ascending, the rows the store's codes send there;
  /// whether each mean tree's map and a vector leaf's fits are those its leaves
  /// give; and whether each variance tree's factor is one value over each leaf
  /// and the variance surface their product. The chain against its own store,
  /// for a step that moved the store.
  template <IntegrableLeafModel L, typename R>
  static bool treesRouteTheirRows(const Chain<L, R>& chain) {
    const ColumnStore& data = chain.data_;
    std::size_t n = data.numObservations;
    auto near = [](double a, double b) {
      return std::fabs(a - b) <= 1e-9 * (1.0 + std::fabs(b));
    };
    auto routes = [&](const Tree& tree, const std::vector<std::int32_t>& leafOf,
                      auto&& rowHolds) {
      if (tree.at(0).numObservations != n) return false;
      for (std::size_t obs = 0; obs < n; ++obs)
        if (tree.findBottomNodeForObservation(data, obs) != leafOf[obs])
          return false;
      std::vector<std::int32_t> bottoms;
      tree.fillBottom(0, bottoms);
      for (std::int32_t b : bottoms) {
        const std::vector<index_t> rows = rowsUnder(tree, leafOf, b);
        if (rows.empty() || rows.size() != tree.at(b).numObservations)
          return false;
        for (index_t obs : rows)
          if (!rowHolds(b, obs, rows[0])) return false;
      }
      return true;
    };
    for (const auto& forest : chain.forests_)
      for (std::size_t t = 0; t < forest.numTrees; ++t) {
        if (!forest.leafOf.holds(forest.trees[t].nodes.size())) return false;
        bool holds = routes(forest.trees[t],
                            leafOfRows(chain, static_cast<std::size_t>(
                              &forest - chain.forests_.data()), t),
                            [&](std::int32_t b, std::size_t obs, std::size_t) {
          if constexpr (L::hasVectorParams) {
            const std::size_t q = forest.leaf.numCovariates();
            const double* const params = forest.paramsByTree[t].data() +
                                         static_cast<std::size_t>(b) * (q + 1);
            const double* const u = forest.leaf.u_.data() + obs * q;
            return near(forest.treeFits[t * n + obs],
                        std::inner_product(u, u + q, params + 1, params[0]));
          } else {
            (void) b;
            (void) obs;
            return true;
          }
        });
        if (!holds) return false;
      }
    if (chain.varianceForest_) {
      const auto& vf = *chain.varianceForest_;
      for (std::size_t j = 0; j < vf.numTrees; ++j) {
        const double* factor = vf.factorByTree.data() + j * n;
        const Tree& tree = vf.trees[j];
        bool holds = routes(tree, varianceLeafOfRows(chain, j),
                            [&](std::int32_t, std::size_t obs,
                                std::size_t firstRow) {
          return factor[obs] == factor[firstRow];
        });
        if (!holds) return false;
      }
      for (std::size_t i = 0; i < n; ++i) {
        double product = 1.0;
        for (std::size_t j = 0; j < vf.numTrees; ++j)
          product *= vf.factorByTree[j * n + i];
        if (!near(vf.combinedVariance[i], product)) return false;
      }
    }
    return true;
  }
  /// Whether each forest's leaf covariates are the store's raw values under
  /// the centers and scales the leaf holds; true for a leaf that takes none.
  template <IntegrableLeafModel L, typename R>
  static bool leafCovariatesAreStandardized(const Chain<L, R>& chain) {
    if constexpr (VectorLeafModel<L>) {
      const ColumnStore& data = chain.data_;
      std::size_t n = data.numObservations;
      for (const auto& forest : chain.forests_) {
        const auto& leaf = forest.leaf;
        std::size_t p = leaf.numCovariates_;
        if (leaf.numObservations_ != n) return false;
        std::vector<double> scratch;
        for (std::size_t j = 0; j < p; ++j) {
          const double* raw = data.rawColumn(leaf.columns_[j], scratch);
          for (std::size_t i = 0; i < n; ++i) {
            double expected = std::isnan(raw[i])
              ? 0.0
              : (raw[i] - leaf.means_[j]) / leaf.sds_[j];
            double held = leaf.u_[i * p + j];
            if (!(std::fabs(held - expected) <=
                  1e-12 * (1.0 + std::fabs(expected))))
              return false;
          }
        }
      }
    }
    return true;
  }
  /// Calls visit(map, trees) for each forest's map of the test rows' leaves,
  /// the variance forest's last, where the chain keeps one.
  template <IntegrableLeafModel L, typename R, typename Visit>
  static void eachTestLeafMap(Chain<L, R>& chain, Visit&& visit) {
    if (chain.data_.numTestObservations == 0) return;
    for (auto& forest : chain.forests_)
      visit(forest.testLeaves, forest.trees);
    if (chain.varianceForest_)
      visit(chain.varianceForest_->testLeaves, chain.varianceForest_->trees);
  }
  /// The leaf each test row reaches in each tree eachTestLeafMap() visits, tree
  /// by tree, each row taken down the tree by itself.
  template <IntegrableLeafModel L, typename R>
  static std::vector<std::vector<std::uint32_t>>
  routedTestLeaves(Chain<L, R>& chain) {
    const ColumnStore& data = chain.data_;
    std::vector<std::vector<std::uint32_t>> routed;
    eachTestLeafMap(chain, [&](TestLeafMap&, const std::vector<Tree>& trees) {
      for (const Tree& tree : trees) {
        std::vector<std::uint32_t>& leaves = routed.emplace_back();
        for (std::size_t i = 0; i < data.numTestObservations; ++i) {
          std::int32_t at = 0;
          while (!tree.at(at).isBottom()) {
            const Rule& rule = tree.at(at).rule;
            const xint_t code = data.test.codeAt(
              static_cast<std::size_t>(rule.variableIndex), i);
            at = tree.at(at).leftChild +
              (tree.ruleSendsRight(data, rule, code) ? 1 : 0);
          }
          leaves.push_back(static_cast<std::uint32_t>(at));
        }
      }
    });
    return routed;
  }
  /// Whether each tree's map of the test rows' leaves, where it is not marked,
  /// is what routedTestLeaves() gives. A map without room has every tree marked.
  template <IntegrableLeafModel L, typename R>
  static bool testLeavesHold(Chain<L, R>& chain) {
    const auto routed = routedTestLeaves(chain);
    const std::size_t m = chain.data_.numTestObservations;
    bool hold = true;
    std::size_t k = 0;
    eachTestLeafMap(chain, [&](TestLeafMap& map,
                               const std::vector<Tree>& trees) {
      const std::size_t numRows = map.leafOf().numRows();
      hold = hold && (numRows == m || numRows == 0) &&
        map.stale_.size() == trees.size() &&
        numLeavesHeld(map.leafOf()) == numRows * trees.size();
      for (std::size_t t = 0; t < trees.size() && hold; ++t, ++k) {
        if (map.stale_[t] != 0) continue;
        hold = numRows == m;
        for (std::size_t i = 0; i < m && hold; ++i)
          hold = map.leafOf().at(t, i) == routed[k][i];
      }
    });
    return hold;
  }
  /// Whether each forest's test total is exactly its trees' fits at each
  /// test row, added in tree order: the leaf the row reaches by itself and
  /// that leaf's value there, a linear leaf's to rounding (linearRowFit). For a
  /// chain that has recorded a sweep and moves no leaf value once its forests
  /// are drawn.
  template <IntegrableLeafModel L, typename R>
  static bool testTotalsAreTheLeaves(Chain<L, R>& chain) {
    const auto routed = routedTestLeaves(chain);
    std::size_t k = 0;
    for (const auto& forest : chain.forests_) {
      std::vector<double> total(chain.data_.numTestObservations, 0.0);
      for (std::size_t t = 0; t < forest.numTrees; ++t, ++k)
        for (std::size_t i = 0; i < total.size(); ++i) {
          const std::size_t leaf = routed[k][i];
          if constexpr (L::hasVectorParams) {
            const std::size_t q = forest.leaf.numCovariates_;
            const double* params = forest.paramsByTree[t].data() + leaf * (q + 1);
            total[i] +=
              linearRowFit(params[0], params + 1, forest.leaf.uTest_, i * q, q);
          } else if constexpr (Chain<L, R>::leafIsConstant)
            total[i] += forest.muByTree[t][leaf];
        }
      const double tolerance = L::hasVectorParams ? 1e-12 : 0.0;
      for (std::size_t i = 0; i < total.size(); ++i)
        if (!(std::fabs(total[i] - forest.totalTestFits[i]) <=
              tolerance * (1.0 + std::fabs(total[i]))))
          return false;
    }
    return true;
  }
  /// The trees marked to route their test rows again.
  template <IntegrableLeafModel L, typename R>
  static std::size_t numTestLeavesStale(Chain<L, R>& chain) {
    std::size_t numStale = 0;
    eachTestLeafMap(chain, [&](TestLeafMap& map, const std::vector<Tree>&) {
      for (std::uint8_t stale : map.stale_) numStale += stale != 0;
    });
    return numStale;
  }
  /// What the maps eachTestLeafMap() visits hold, one after another, marked
  /// trees' leaves with the rest.
  template <IntegrableLeafModel L, typename R>
  static std::vector<std::uint32_t> heldTestLeaves(Chain<L, R>& chain) {
    std::vector<std::uint32_t> held;
    eachTestLeafMap(chain, [&](TestLeafMap& map, const std::vector<Tree>&) {
      std::visit(
        [&](const auto& leaves) {
          for (auto leaf : leaves)
            held.push_back(static_cast<std::uint32_t>(leaf));
        },
        map.leafOf_.leaves_);
    });
    return held;
  }
  /// The bytes the chain's maps of the test rows' leaves take.
  template <IntegrableLeafModel L, typename R>
  static std::size_t testLeafMapBytes(const Chain<L, R>& chain) {
    std::size_t bytes = 0;
    for (const auto& forest : chain.forests_)
      bytes += leafMapBytes(forest.testLeaves.leafOf());
    if (chain.varianceForest_)
      bytes += leafMapBytes(chain.varianceForest_->testLeaves.leafOf());
    return bytes;
  }
  /// Marks every tree, so the next recorded sweep routes every test row.
  template <IntegrableLeafModel L, typename R>
  static void markTestLeaves(Chain<L, R>& chain) {
    eachTestLeafMap(chain, [](TestLeafMap& map, const std::vector<Tree>&) {
      map.markEveryTreeStale();
    });
  }
  /// Routes the test rows of every marked tree, as a recorded sweep does, so
  /// that no tree is marked.
  template <IntegrableLeafModel L, typename R>
  static void routeTestLeaves(Chain<L, R>& chain) {
    const ColumnStore& data = chain.data_;
    eachTestLeafMap(chain, [&](TestLeafMap& map,
                               const std::vector<Tree>& trees) {
      map.provideFor(data.numTestObservations, trees);
      map.route(data, trees, 0, data.numTestObservations);
      map.clearMarks();
    });
  }
  /// Whether the chain's test fits, its variance surface and its leaf's
  /// test covariates are sized for the store's test rows, and it holds no map
  /// of them where the store has none.
  template <IntegrableLeafModel L, typename R>
  static bool testStorageCoversTheStore(const Chain<L, R>& chain) {
    std::size_t m = chain.data_.numTestObservations;
    if (m == 0 && testLeafMapBytes(chain) > 0) return false;
    for (const auto& forest : chain.forests_) {
      if (forest.totalTestFits.size() < m) return false;
      if constexpr (VectorLeafModel<L>)
        if (m > 0 && (forest.leaf.numTestObservations_ != m ||
                      forest.leaf.uTest_.size() !=
                        m * forest.leaf.numCovariates_))
          return false;
    }
    return !chain.varianceForest_ ||
           chain.varianceForest_->combinedVarianceTest.size() >= m;
  }
  /// Whether every tree, mean and variance, holds a row in every leaf.
  template <IntegrableLeafModel L, typename R>
  static bool everyLeafHoldsARow(const Chain<L, R>& chain) {
    for (const auto& forest : chain.forests_)
      for (std::size_t t = 0; t < forest.numTrees; ++t)
        if (!forest.trees[t].bottomNodesAreOccupied()) return false;
    if (chain.varianceForest_)
      for (const Tree& tree : chain.varianceForest_->trees)
        if (!tree.bottomNodesAreOccupied()) return false;
    return true;
  }
  /// Whether every monotone tree's leaf values lie in its order; true off the
  /// monotone leaf.
  template <IntegrableLeafModel L, typename R>
  static bool monotoneLeavesInOrder(const Chain<L, R>& chain) {
    MonotoneNeighborScratch scratch;
    return chain.monotoneLeavesInOrder(scratch);
  }
  /// Settles the chain with forest f's tree t in flight, as an exception out
  /// of a move on that tree leaves it.
  template <IntegrableLeafModel L, typename R>
  static void settleTreeInFlight(Chain<L, R>& chain, std::size_t f,
                                 std::size_t t) {
    chain.forestInFlight_ = f;
    chain.treeInFlight_ = t;
    chain.settleAfterAllocationFailure();
  }
  /// Forest f's cached total fits, over a bare chain; a site holding a sampler
  /// reads SamplerBase::forestTotalFits.
  template <IntegrableLeafModel L, typename R>
  static const std::vector<double>& totalFitsInForest(const Chain<L, R>& chain,
                                                      std::size_t f) {
    return chain.forests_[f].totalFits;
  }
  /// The largest working response forest f's debug cache check allows for.
  template <IntegrableLeafModel L, typename R>
  static double responseScaleSeen(const Chain<L, R>& chain, std::size_t f) {
    return chain.forestResponseScale_[f];
  }
  /// Forest f's leaf scale, the per-tree prior sd on the working scale.
  template <IntegrableLeafModel L, typename R>
  static double leafScale(const Chain<L, R>& chain, std::size_t f) {
    return chain.forests_[f].leaf.scale;
  }
  /// Mean forest f's tree prior in force.
  template <IntegrableLeafModel L, typename R>
  static const CGMTreePrior& forestTreePrior(const Chain<L, R>& chain,
                                             std::size_t f) {
    return chain.forests_[f].treePrior;
  }
  /// Map forest f's entry, the factor and divisor of its node scale.
  template <IntegrableLeafModel L, typename R>
  static const ForestMapEntry& mapEntry(const Chain<L, R>& chain,
                                        std::size_t f) {
    return chain.forestMap_[f].entry;
  }
  /// Map forest f's statement, and whether it keeps the map's held entry.
  template <IntegrableLeafModel L, typename R>
  static const ForestStatement& mapStatement(const Chain<L, R>& chain,
                                             std::size_t f) {
    return chain.forestMap_[f].statement;
  }
  template <IntegrableLeafModel L, typename R>
  static bool heldAtDefaultK(const Chain<L, R>& chain, std::size_t f) {
    return chain.forestMap_[f].heldAtDefaultK;
  }
  /// Forest f's coefficient prior as the combiner holds it, its variance the
  /// live mixing variance where it mixes, and its block.
  template <IntegrableLeafModel L, typename R>
  static const ForestAmplitudePrior& amplitudePrior(const Chain<L, R>& chain,
                                                    std::size_t f) {
    const auto* combiner =
      dynamic_cast<const AmplitudeForestCombiner<L, R>*>(chain.combiner_.get());
    return combiner->glue_.prior[f];
  }
  template <IntegrableLeafModel L, typename R>
  static std::vector<double> amplitudeBlock(const Chain<L, R>& chain,
                                            std::size_t f) {
    const auto* combiner =
      dynamic_cast<const AmplitudeForestCombiner<L, R>*>(chain.combiner_.get());
    const double* block = combiner->glue_.amplitudesOf(f);
    return std::vector<double>(block, block + combiner->glue_.numAmplitudes(f));
  }
  /// Tree t of forest f, and the location the chain hands a latent redraw.
  template <IntegrableLeafModel L, typename R>
  static const Tree& forestTree(const Chain<L, R>& chain, std::size_t f,
                                std::size_t t) {
    return chain.forests_[f].trees[t];
  }
  template <IntegrableLeafModel L, typename R>
  static const double* combinedFits(Chain<L, R>& chain) {
    return chain.combinedFits();
  }
  /// The per-observation precisions the chain's trees and sigma draw read.
  template <IntegrableLeafModel L, typename R>
  static const double* workingWeights(const Chain<L, R>& chain) {
    return chain.response_->workingWeights();
  }
  /// The residual scale on the working scale, which is the one the chain
  /// hands a latent redraw.
  template <IntegrableLeafModel L, typename R>
  static double workingSigma(const Chain<L, R>& chain) {
    return chain.sigma_;
  }
  /// The per-observation weight installed on forest f, or null when none is.
  template <IntegrableLeafModel L, typename R>
  static const double* forestWeights(const Chain<L, R>& chain, std::size_t f) {
    return chain.forestWeights_.empty() ? nullptr : chain.forestWeights_[f];
  }
  /// Tree t's obs-to-leaf map (constant leaf, forest 0), where entry i is the
  /// arena bottom-node index owning observation i.
  template <IntegrableLeafModel L, typename R>
  static HeldLeaves leafOf(const Chain<L, R>& chain, std::size_t t) {
    return forestLeafOf(chain, 0, t);
  }
  /// The running residual forest f rolls across a sweep, and the working
  /// response it is rolled against. Together with treeFits they pin the
  /// unrolled mu[leafOf] gathers elementwise, tail included.
  template <IntegrableLeafModel L, typename R>
  static const std::vector<R>& residual(const Chain<L, R>& chain,
                                        std::size_t f = 0) {
    return chain.forests_[f].treeY;
  }
  template <IntegrableLeafModel L, typename R>
  static const double* workingResponse(const Chain<L, R>& chain) {
    return chain.response_->workingResponse();
  }
  /// The current combined variance s^2(x_i), working scale, over the training
  /// or test rows, or null when homoscedastic. Original-scale reporting
  /// multiplies by sigmaScale^2.
  template <IntegrableLeafModel L, typename R>
  static const double* varianceFits(const Chain<L, R>& chain) {
    return chain.varianceForest_
             ? chain.varianceForest_->combinedVariance.data()
             : nullptr;
  }
  template <IntegrableLeafModel L, typename R>
  static const double* varianceTestFits(const Chain<L, R>& chain) {
    return chain.varianceForest_
             ? chain.varianceForest_->combinedVarianceTest.data()
             : nullptr;
  }
  /// The surface the response model holds, which must be varianceFits by
  /// pointer identity after every allocation of the combined-variance storage
  /// (installVarianceSurface is what keeps it so). Null for a family that
  /// keeps no surface.
  template <IntegrableLeafModel L, typename R>
  static const double* installedVarianceSurface(const Chain<L, R>& chain) {
    const ResponseModel* response = chain.response_.get();
    if (auto* gaussian = dynamic_cast<const GaussianResponse*>(response))
      return gaussian->variance_;
    if (auto* aft = dynamic_cast<const AFTResponse*>(response))
      return aft->variance_;
    return nullptr;
  }
  /// The sigma posterior's degrees of freedom, nu_0 plus the count of positive
  /// precisions on the RESPONSE model. A per-forest weight lives on the chain
  /// and must never reach them. Zero for a family that draws no sigma.
  template <IntegrableLeafModel L, typename R>
  static double sigmaDegreesOfFreedom(const Chain<L, R>& chain) {
    const ResponseModel* response = chain.response_.get();
    if (auto* gaussian = dynamic_cast<const GaussianResponse*>(response))
      return sigmaDegreesOfFreedom(*gaussian);
    if (auto* aft = dynamic_cast<const AFTResponse*>(response))
      return sigmaDegreesOfFreedom(*aft);
    return 0.0;
  }
  /// The per-tree factor slab h_j(x_i), tree-major (numVarianceTrees x n),
  /// whose product over j is the combined variance varianceFits reports.
  template <IntegrableLeafModel L, typename R>
  static const double* varianceFactors(const Chain<L, R>& chain) {
    return chain.varianceForest_->factorByTree.data();
  }
  /// The scale leaf's calibration (nu', lambda'^2) in force, which is what a
  /// re-anchoring swap must restate.
  template <IntegrableLeafModel L, typename R>
  static const ConstantVarianceLeaf& varianceLeaf(const Chain<L, R>& chain) {
    return chain.varianceForest_->leaf;
  }
  /// The variance forest, for the tree-move probabilities, perturb width and
  /// tree prior in force on it. Dereferences the forest.
  template <IntegrableLeafModel L, typename R>
  static const VarianceForest& varianceForest(const Chain<L, R>& chain) {
    return *chain.varianceForest_;
  }
  /// Mean forest f's move settings in force, read off its fields.
  template <IntegrableLeafModel L, typename R>
  static MoveSettings forestMoveSettings(const Chain<L, R>& chain,
                                         std::size_t f) {
    const Forest<L, R>& forest = chain.forests_[f];
    MoveSettings s;
    s.birthOrDeathProbability = forest.birthOrDeathProbability;
    s.swapProbability = forest.swapProbability;
    s.changeProbability = forest.changeProbability;
    s.perturbProbability = forest.perturbProbability;
    s.perturbWidth = forest.perturbWidth;
    s.ruleGibbsProbability = forest.ruleGibbsProbability;
    s.birthProbability = forest.birthProbability;
    s.levelGibbs = forest.levelGibbs;
    return s;
  }
  /// The variance forest's move settings in force; its mode is unread and
  /// left at the default.
  template <IntegrableLeafModel L, typename R>
  static MoveSettings varianceMoveSettings(const Chain<L, R>& chain) {
    const VarianceForest& vf = *chain.varianceForest_;
    MoveSettings s;
    s.birthOrDeathProbability = vf.birthOrDeathProbability;
    s.swapProbability = vf.swapProbability;
    s.changeProbability = vf.changeProbability;
    s.perturbProbability = vf.perturbProbability;
    s.perturbWidth = vf.perturbWidth;
    s.ruleGibbsProbability = vf.ruleGibbsProbability;
    s.birthProbability = vf.birthProbability;
    return s;
  }
  template <IntegrableLeafModel L, typename R>
  static std::pair<double, double> accountStrandedLeafKStats(
    Chain<L, R>& chain, int32_t variableIndex, int32_t splitIndex) {
    return chain.accountStrandedLeafKStats(variableIndex, splitIndex);
  }
  /// Forest 0's level-fiber shift, drawn once against the leaf tables as they
  /// stand and applied to them. shiftOut receives one c_t per tree, zero where
  /// the tree declined; the return says whether the forest as a whole was
  /// eligible.
  template <IntegrableLeafModel L, typename R>
  static bool drawLevelShift(Chain<L, R>& chain, double* shiftOut) {
    return chain.drawLevelShift(chain.forests_[0], shiftOut);
  }
  /// The zero-sum step on forest f.
  template <IntegrableLeafModel L, typename R>
  static bool drawForestLevelShift(Chain<L, R>& chain, std::size_t f) {
    return chain.drawLevelShift(chain.forests_[f]);
  }
  /// The probit rescaling step on forest 0, and its predicate; alphaOut
  /// receives the factor applied, 1 on a decline.
  template <IntegrableLeafModel L, typename R>
  static bool drawForestRescale(Chain<L, R>& chain, double* alphaOut) {
    return chain.drawForestRescale(alphaOut);
  }
  template <IntegrableLeafModel L, typename R>
  static bool forestRescaleApplies(const Chain<L, R>& chain) {
    return chain.forestRescaleApplies();
  }
  /// The collapsed rescaling move on the orbit's forests without its coin,
  /// the move on its schedule, and the predicate; factorOut receives the
  /// factor applied, 1 on a decline.
  template <IntegrableLeafModel L, typename R>
  static bool drawCollapsedRescale(Chain<L, R>& chain, double* factorOut) {
    return chain.drawCollapsedRescale(factorOut);
  }
  template <IntegrableLeafModel L, typename R>
  static bool maybeDrawCollapsedRescale(Chain<L, R>& chain) {
    return chain.maybeDrawCollapsedRescale();
  }
  template <IntegrableLeafModel L, typename R>
  static bool collapsedRescaleApplies(const Chain<L, R>& chain) {
    return chain.collapsedRescaleApplies();
  }
  /// The chain's copy of the rescaling toggle both steps read, writable.
  template <IntegrableLeafModel L, typename R>
  static bool& rescaleTrees(Chain<L, R>& chain) {
    return chain.options_.rescaleTrees;
  }
  /// The augmentation draw a sweep takes after the collapsed move, against
  /// the fits as they stand, with no cancel armed.
  template <IntegrableLeafModel L, typename R>
  static void drawAugmentation(Chain<L, R>& chain) {
    chain.drawAugmentation();
  }
  /// Forest 0's k and its hyperprior, writable, so a gate can move a frozen
  /// state along the step's orbit.
  template <IntegrableLeafModel L, typename R>
  static double& forestK(Chain<L, R>& chain) {
    return chain.forests_[0].k;
  }
  template <IntegrableLeafModel L, typename R>
  static bool& forestUpdateK(Chain<L, R>& chain) {
    return chain.forests_[0].updateK;
  }
  template <IntegrableLeafModel L, typename R>
  static KHyperprior& kHyperprior(Chain<L, R>& chain) {
    return chain.forests_[0].kHyperprior;
  }
  /// The family's response model, and the first forest's DART prior.
  template <IntegrableLeafModel L, typename R>
  static const ResponseModel& response(const Chain<L, R>& chain) {
    return *chain.response_;
  }
  template <IntegrableLeafModel L, typename R>
  static DartPrior& dart(Chain<L, R>& chain) {
    return chain.forests_[0].dart;
  }
  /// The first forest's count of its splits, as its last DART update took it.
  template <IntegrableLeafModel L, typename R>
  static const DartSplits& dartSplits(const Chain<L, R>& chain) {
    return chain.forests_[0].dartSplits;
  }
  /// The direction of the first forest's sweeps that are a block, writable.
  template <IntegrableLeafModel L, typename R>
  static SweepDirection& sweepDirection(Chain<L, R>& chain, std::size_t f = 0) {
    return chain.forests_[f].direction;
  }
  /// Whether no sweep of the chain has copied its trees for a block.
  template <IntegrableLeafModel L, typename R>
  static bool blockCopiesNothing(const Chain<L, R>& chain) {
    return chain.blockStart_.trees.capacity() == 0 &&
           chain.blockStart_.leafTables.capacity() == 0 &&
           chain.blockStart_.totalFits.capacity() == 0;
  }
  /// The family's latents and offset, and a restore of the former that
  /// rebuilds the working response.
  template <IntegrableLeafModel L, typename R>
  static const double* latents(const Chain<L, R>& chain) {
    return chain.response_->latents();
  }
  template <IntegrableLeafModel L, typename R>
  static const double* offset(const Chain<L, R>& chain) {
    return chain.response_->offset();
  }
  template <IntegrableLeafModel L, typename R>
  static void restoreLatents(Chain<L, R>& chain, const double* latents) {
    chain.response_->restoreLatents(latents);
  }
  /// Marks every row, as a setter that cannot tell which rows it moved does.
  template <IntegrableLeafModel L, typename R>
  static void markEveryRow(Chain<L, R>& chain) {
    chain.response_->markEveryRow();
  }
  /// The family's augmentation draw made by hand on the chain's generator,
  /// against its combined fits and working sigma as they stand.
  template <IntegrableLeafModel L, typename R>
  static void refreshLatents(Chain<L, R>& chain) {
    chain.response_->refreshLatents(chain.rng_, chain.combinedFits(),
                                    chain.sigma_);
  }
  /// Has every forest's linear leaf hold no sums, so that each is taken over the
  /// rows of its leaf when it is read.
  template <typename R>
  static void holdNoSums(Chain<LinearGaussianLeaf, R>& chain) {
    for (Forest<LinearGaussianLeaf, R>& forest : chain.forests_)
      forest.leaf.heldSums_.setBudget(0);
  }
  /// totalFits re-derived from the leaf tables in tree order, for a test that
  /// writes the tables directly.
  template <IntegrableLeafModel L, typename R>
  static void rebuildTotalFits(Chain<L, R>& chain) {
    chain.rebuildTotalFitsFromTrees();
  }
  /// Forest f's totalFits with tree t's fits added to them, or taken from them.
  template <IntegrableLeafModel L, typename R>
  static void addTreeFits(Chain<L, R>& chain, std::size_t f, std::size_t t) {
    chain.addTreeFitsToTotal(chain.forests_[f], t);
  }
  template <IntegrableLeafModel L, typename R>
  static void subtractTreeFits(Chain<L, R>& chain, std::size_t f,
                               std::size_t t) {
    chain.subtractTreeFitsFromTotal(chain.forests_[f], t);
  }
  /// Tree t of forest f's fit at training row i, read where its leaf model
  /// keeps it: its leaf's value, or its place in the dense slab.
  template <IntegrableLeafModel L, typename R>
  static double heldTreeFit(const Chain<L, R>& chain, std::size_t f,
                            std::size_t t, std::size_t i) {
    const auto& forest = chain.forests_[f];
    if constexpr (Chain<L, R>::leafIsConstant)
      return forest.muByTree[t][forest.leafOf.at(t, i)];
    else
      return forest.treeFits[t * chain.data_.numObservations + i];
  }
  /// The chain's generator, so a test can read the stream a kernel left.
  template <IntegrableLeafModel L, typename R>
  static ext_rng* rng(Chain<L, R>& chain) {
    return chain.rng_;
  }
  /// Strands an empty leaf in forest 0, which no public mutation does: the
  /// first leaf that ordinal column 0 can still split below its rows' lowest
  /// code is split there, so every row goes right. A cut its ancestors have used
  /// up, or a column its tree may not use, would make a split no sampler makes,
  /// whose node may have no column left for a move to draw. The right child
  /// keeps the leaf's value, the empty left one takes emptyValue, and the map
  /// and totalFits are rebuilt, so the fits do not move. Returns the empty
  /// leaf as (tree, node), or (numTrees, -1) when no leaf qualifies.
  template <IntegrableLeafModel L, typename R>
  static std::pair<std::size_t, std::int32_t>
  strandEmptyLeaf(Chain<L, R>& chain, double emptyValue) {
    auto& forest = chain.forests_[0];
    std::vector<std::int32_t> bottoms;
    for (std::size_t t = 0; t < forest.numTrees; ++t) {
      Tree& tree = forest.trees[t];
      bottoms.clear();
      tree.fillBottom(0, bottoms);
      for (std::int32_t b : bottoms) {
        if (tree.at(b).numObservations == 0) continue;
        xint_t lowest = naCode;
        for (index_t i : rowsUnder(tree, leafOfRows(chain, 0, t), b))
          lowest = std::min(lowest, chain.data_.codeAt(0, i));
        std::int32_t first, last;
        tree.splitInterval(chain.data_, b, 0, &first, &last);
        if (!tree.variableAvailable(chain.data_, b, 0) || lowest == naCode ||
            static_cast<std::int32_t>(lowest) <= first)
          continue;
        Rule rule;
        rule.variableIndex = 0;
        rule.setSplitIndex(static_cast<std::int32_t>(lowest) - 1);
        tree.splitLeaf(b, rule);
        chain.treeRows(forest, t).place(chain.data_, tree);
        std::int32_t left = tree.at(b).leftChild;
        std::vector<double>& mu = forest.muByTree[t];
        mu.resize(tree.nodes.size(), 0.0);
        mu[static_cast<std::size_t>(left)] = emptyValue;
        mu[static_cast<std::size_t>(left + 1)] = mu[static_cast<std::size_t>(b)];
        forest.testLeaves.markStale(t);
        chain.rebuildTotalFitsFromTrees();
        return {t, left};
      }
    }
    return {forest.numTrees, -1};
  }
  /// Forest 0's tree t leaf table, writable, so a distributional gate can
  /// restore a frozen leaf state between repeated draws.
  template <IntegrableLeafModel L, typename R>
  static std::vector<double>& muByTree(Chain<L, R>& chain, std::size_t t) {
    return chain.forests_[0].muByTree[t];
  }
  /// Forest f's tree t leaf table.
  template <IntegrableLeafModel L, typename R>
  static const std::vector<double>& forestMuByTree(const Chain<L, R>& chain,
                                                   std::size_t f,
                                                   std::size_t t) {
    return chain.forests_[f].muByTree[t];
  }
  /// Forest f's tree t parameter blocks (a vector-parameter leaf), one block
  /// of the leaf's numParams per node.
  template <IntegrableLeafModel L, typename R>
  static const std::vector<double>& forestParamsByTree(const Chain<L, R>& chain,
                                                       std::size_t f,
                                                       std::size_t t) {
    return chain.forests_[f].paramsByTree[t];
  }
  /// Forest f's k, whether it is drawn, and its k prior, writable.
  template <IntegrableLeafModel L, typename R>
  static double& forestKAt(Chain<L, R>& chain, std::size_t f) {
    return chain.forests_[f].k;
  }
  template <IntegrableLeafModel L, typename R>
  static bool forestUpdateKAt(const Chain<L, R>& chain, std::size_t f) {
    return chain.forests_[f].updateK;
  }
  template <IntegrableLeafModel L, typename R>
  static const KHyperprior& kHyperpriorAt(const Chain<L, R>& chain,
                                          std::size_t f) {
    return chain.forests_[f].kHyperprior;
  }
  /// Forest f's obs-to-leaf map for tree t.
  template <IntegrableLeafModel L, typename R>
  static HeldLeaves forestLeafOf(const Chain<L, R>& chain, std::size_t f,
                                 std::size_t t) {
    return {&chain.forests_[f].leafOf, t};
  }
  /// The forests sharing one total, and the group's k draw against the
  /// statistics the last sweep left.
  template <IntegrableLeafModel L, typename R>
  static const std::vector<std::size_t>& sharers(const Chain<L, R>& chain) {
    return chain.sharers_;
  }
  template <IntegrableLeafModel L, typename R>
  static void drawSharedK(Chain<L, R>& chain) {
    chain.drawForestK(chain.sharers_.front());
  }
  /// Forest f's blocks() group factors on its leaf scale, empty where none is
  /// stored.
  template <IntegrableLeafModel L, typename R>
  static const std::vector<double>& blockScaleFactor(const Chain<L, R>& chain,
                                                     std::size_t f) {
    return chain.forests_[f].blockScaleFactor;
  }
  /// Forest f's k statistic as the last sweep left it: the sum of squares and
  /// the leaf count the k draw reads.
  template <IntegrableLeafModel L, typename R>
  static std::pair<double, double> kStatistic(const Chain<L, R>& chain,
                                              std::size_t f) {
    return {chain.forests_[f].kSumSquaredParams, chain.forests_[f].kNumLeaves};
  }
  /// The combiner's after-sweep step (the multinomial grand-level shift),
  /// drawn from \p rng against the leaf tables as they stand.
  template <IntegrableLeafModel L, typename R>
  static void afterCombine(Chain<L, R>& chain, ext_rng* rng) {
    chain.combiner_->afterCombine(chain.forests_, false, 0, rng);
  }
  template <IntegrableLeafModel L, typename R>
  static FusedSuffstatCheck checkFusedSuffstatAgainstStock(Chain<L, R>& chain) {
    return chain.checkFusedSuffstatAgainstStock();
  }

  /// bcf's (a, b0, b1) reading of the amplitude channel, for the conditionals
  /// and component pins written in its spelling; false off a chain or combiner
  /// whose amplitude layout is not bcf's K = 2, q = (1, 2).
  template <IntegrableLeafModel L, typename R>
  static bool bcfGlue(const Chain<L, R>& chain, double& a, double& b0,
                      double& b1) {
    if (chain.totalAmplitudes() != 3 || chain.numForestAmplitudes(0) != 1)
      return false;
    double out[3];
    chain.combiner_->amplitudes(out);
    a = out[0]; b0 = out[1]; b1 = out[2];
    return true;
  }
  template <IntegrableLeafModel L, typename R>
  static bool bcfGlue(const AmplitudeForestCombiner<L, R>& combiner, double& a,
                      double& b0, double& b1) {
    const auto& glue = combiner.glue_;
    if (glue.amplitudes.size() != 3 || glue.numAmplitudes(0) != 1)
      return false;
    a = glue.a(); b0 = glue.b0(); b1 = glue.b1();
    return true;
  }
  /// States forest f of a combining chain by hand before its first sweep: its
  /// leaf scale, its coefficient's prior and its block, as no map resolves them.
  template <IntegrableLeafModel L, typename R>
  static void setForestUnits(Chain<L, R>& chain, std::size_t f, double leafScale,
                             const ForestAmplitudePrior& prior,
                             const std::vector<double>& block) {
    chain.forests_[f].leaf.scale = leafScale;
    auto* combiner =
      dynamic_cast<AmplitudeForestCombiner<L, R>*>(chain.combiner_.get());
    combiner->glue_.prior[f] = prior;
    double* amplitudes = combiner->glue_.amplitudesOf(f);
    for (std::size_t j = 0; j < block.size(); ++j) amplitudes[j] = block[j];
  }
  /// Writes bcf's (a, b0, b1) whatever the forests' update switches say,
  /// which restoreGlue does not: a pinned amplitude is model there.
  template <IntegrableLeafModel L, typename R>
  static void setBcfGlue(AmplitudeForestCombiner<L, R>& combiner, double a,
                         double b0, double b1) {
    auto& glue = combiner.glue_;
    glue.a() = a; glue.b0() = b0; glue.b1() = b1;
  }

  // Sweep check

  /// The chain's end-of-sweep check, as a sweep's end runs it, \p kept being
  /// whether the sweep's draw is one the run keeps.
  template <IntegrableLeafModel L, typename R>
  static void checkSweep(Chain<L, R>& chain, std::size_t chainIndex,
                         std::size_t sweep, bool kept = true) {
    chain.checkSweep(chainIndex, sweep, false, kept);
  }
  /// The chain's end-of-sweep check as it stands, without the test knob:
  /// forms the reported training fits, as checkSweep does, and reads them.
  template <IntegrableLeafModel L, typename R>
  static std::pair<NonFiniteQuantity, std::size_t>
  firstNonFinite(Chain<L, R>& chain) {
    auto found = chain.firstNonFinite(chain.formReportedFits());
    return {found.quantity, found.forest};
  }
  /// The values the check reads, writable, so a test puts a value where the
  /// check must find it: forest f's totals, the drawn sigma, the variance
  /// surface, the coupling's amplitudes and forest f's k statistic.
  template <IntegrableLeafModel L, typename R>
  static std::vector<double>& forestTotals(Chain<L, R>& chain, std::size_t f) {
    return chain.forests_[f].totalFits;
  }
  template <IntegrableLeafModel L, typename R>
  static double& sigma(Chain<L, R>& chain) {
    return chain.sigma_;
  }
  template <IntegrableLeafModel L, typename R>
  static bool sigmaIsDrawn(const Chain<L, R>& chain) {
    return !chain.sigmaIsFixed_;
  }
  template <IntegrableLeafModel L, typename R>
  static std::vector<double>& varianceSurface(Chain<L, R>& chain) {
    return chain.varianceForest_->combinedVariance;
  }
  template <IntegrableLeafModel L, typename R>
  static std::vector<double>& varianceTestSurface(Chain<L, R>& chain) {
    return chain.varianceForest_->combinedVarianceTest;
  }
  template <IntegrableLeafModel L, typename R>
  static std::vector<double>& amplitudes(Chain<L, R>& chain) {
    auto* combiner =
      dynamic_cast<AmplitudeForestCombiner<L, R>*>(chain.combiner_.get());
    return combiner->glue_.amplitudes;
  }
  template <IntegrableLeafModel L, typename R>
  static double& kSumSquares(Chain<L, R>& chain, std::size_t f) {
    return chain.forests_[f].kSumSquaredParams;
  }
  template <IntegrableLeafModel L, typename R>
  static double& kNumLeaves(Chain<L, R>& chain, std::size_t f) {
    return chain.forests_[f].kNumLeaves;
  }
  /// Forest f's k prior, writable, as a change to the model writes it.
  template <IntegrableLeafModel L, typename R>
  static KHyperprior& mutableKHyperpriorAt(Chain<L, R>& chain,
                                           std::size_t f) {
    return chain.forests_[f].kHyperprior;
  }
  /// Whether forest f's k draw reads a statistic of its own (kStatisticOf).
  template <IntegrableLeafModel L, typename R>
  static bool readsKStatistic(const Chain<L, R>& chain, std::size_t f) {
    typename Chain<L, R>::KStatistic statistic;
    return chain.kStatisticOf(f, statistic);
  }
  /// Forest f's test totals, which a run fills only for a draw that stores or
  /// names the test channel.
  template <IntegrableLeafModel L, typename R>
  static std::vector<double>& forestTestTotals(Chain<L, R>& chain,
                                               std::size_t f) {
    return chain.forests_[f].totalTestFits;
  }
  /// The sampling sweeps the chain has finished since it was built or set.
  template <IntegrableLeafModel L, typename R>
  static std::size_t sweepCount(const Chain<L, R>& chain) {
    return chain.sweepCount_;
  }
  /// The working response, writable, so a test can put a value no input
  /// would where the next sweep fits it.
  template <IntegrableLeafModel L, typename R>
  static double* mutableWorkingResponse(Chain<L, R>& chain) {
    return chain.response_->workingResponse();
  }

  // Leaf and response models

  /// Drops the sums the linear leaf holds and gives it \p numBytes for more.
  static void setHeldSumBudget(LinearGaussianLeaf& leaf,
                               std::size_t numBytes) {
    leaf.heldSums_.setBudget(numBytes);
  }
  /// The bytes of sums the linear leaf holds.
  static std::size_t heldSumBytes(const LinearGaussianLeaf& leaf) {
    return leaf.heldSums_.numBytesUsed();
  }
  /// The linear leaf's standardized training covariates, row-major.
  static const double* linearCovariates(const LinearGaussianLeaf& leaf) {
    return leaf.u_.data();
  }
  /// The same, writable, so a test can sum values that sum exactly.
  static double* linearCovariates(LinearGaussianLeaf& leaf) {
    return leaf.u_.data();
  }
  /// A node's U'WU and U'Wz as the score and the draw read them.
  static void linearNodeSums(const LinearGaussianLeaf& leaf, const Tree& tree,
                             std::int32_t node, const index_t* rows,
                             const double* y, const double* weights,
                             double* crossproduct, double* projection) {
    leaf.accumulateNodeStatistics(tree, rows, y, weights, node, crossproduct,
                                  projection);
  }
  /// The same over rows, by the loop that takes any number of covariates, the
  /// upper triangle alone.
  template <bool withCrossproduct>
  static void linearRowSumsOfAny(const LinearGaussianLeaf& leaf,
                                 const index_t* rows, std::size_t n,
                                 const double* y, const double* weights,
                                 double* crossproduct, double* projection) {
    leaf.sumRowsOfAny<withCrossproduct>(rows, n, y, weights, crossproduct,
                                        projection);
  }
  static bool choleskyIsAccurate(const double* crossproduct, std::size_t p,
                                 double ridge) {
    return LinearGaussianLeaf::choleskyIsAccurate(crossproduct, p, ridge);
  }
  /// The linear leaf's M for a node, U'WU + ridge I, into its crossproduct
  /// scratch and b into \p b, as the score and the draw form them; returns
  /// the ridge.
  static double linearNodeSystem(const LinearGaussianLeaf& leaf,
                                 const RowedTree& tree, const double* y,
                                 const double* weights, double k,
                                 double residualVariance, int32_t nodeIndex,
                                 double* b) {
    std::size_t p = leaf.numParams();
    double* crossproduct = leaf.crossproductScratch_.data();
    leaf.accumulateNodeStatistics(tree, tree.rowsAt(nodeIndex), y, weights,
                                  nodeIndex, crossproduct, b);
    const double ridge = leaf.ridgeOf(k, residualVariance);
    for (std::size_t a = 0; a < p; ++a) crossproduct[a * p + a] += ridge;
    return ridge;
  }
  /// Which side of the switch a node's M falls on.
  static bool linearTakesCholesky(const LinearGaussianLeaf& leaf,
                                  const RowedTree& tree, const double* y,
                                  const double* weights, double k,
                                  double residualVariance, int32_t nodeIndex) {
    leaf.accumulateNodeStatistics(tree, tree.rowsAt(nodeIndex), y, weights,
                                  nodeIndex, leaf.crossproductScratch_.data(),
                                  leaf.projectionScratch_.data());
    return LinearGaussianLeaf::choleskyIsAccurate(
      leaf.crossproductScratch_.data(), leaf.numParams(),
      leaf.ridgeOf(k, residualVariance));
  }
  /// A node's score by the path \p cholesky names, whichever side of the
  /// switch it lies on, through the leaf's own arithmetic.
  static double linearScoreByPath(const LinearGaussianLeaf& leaf,
                                  const RowedTree& tree, const double* y,
                                  const double* weights, double k,
                                  double residualVariance, int32_t nodeIndex,
                                  bool cholesky) {
    double ridge = linearNodeSystem(leaf, tree, y, weights, k,
                                    residualVariance, nodeIndex,
                                    leaf.projectionScratch_.data());
    double rho0 = (k / leaf.scale) * std::sqrt(residualVariance);
    return cholesky ? leaf.scoreAboveSwitch(ridge, residualVariance)
                    : leaf.scoreBelowSwitch(tree.rowsAt(nodeIndex),
                                            tree.at(nodeIndex).numObservations,
                                            y, weights, residualVariance, rho0);
  }
  /// The rounding check's predicate on a factor (R' in \p lower) and M's
  /// diagonal.
  static bool linearIsSetByRounding(const double* diagonal,
                                    const double* lower, std::size_t p) {
    return LinearGaussianLeaf::isSetByRounding(diagonal, lower, p);
  }
  /// A node's min_j R_jj / sqrt(M_jj) from the square-root factor, whichever
  /// side of the switch it lies on: the ratio the rounding check bounds.
  static double linearRelativePivot(const LinearGaussianLeaf& leaf,
                                    const RowedTree& tree, const double* y,
                                    const double* weights, double k,
                                    double residualVariance,
                                    int32_t nodeIndex) {
    std::size_t p = leaf.numParams();
    double* c = leaf.projectionScratch_.data();
    linearNodeSystem(leaf, tree, y, weights, k, residualVariance, nodeIndex,
                     c);
    double* m = leaf.crossproductScratch_.data();
    std::vector<double> diagonal(p);
    for (std::size_t a = 0; a < p; ++a) diagonal[a] = m[a * p + a];
    leaf.factorBelowSwitch(tree.rowsAt(nodeIndex),
                           tree.at(nodeIndex).numObservations, y, weights,
                           (k / leaf.scale) * std::sqrt(residualVariance), m,
                           c);
    double ratio = std::numeric_limits<double>::infinity();
    for (std::size_t a = 0; a < p; ++a)
      ratio = std::min(ratio, m[a * p + a] / std::sqrt(diagonal[a]));
    return ratio;
  }
  /// A node's draw by the path \p cholesky names, as linearScoreByPath.
  static void linearDrawByPath(const LinearGaussianLeaf& leaf, ext_rng* rng,
                               const RowedTree& tree, const double* y,
                               const double* weights, double k,
                               double residualVariance, int32_t nodeIndex,
                               bool cholesky, double* out) {
    linearNodeSystem(leaf, tree, y, weights, k, residualVariance, nodeIndex,
                     out);
    double* crossproduct = leaf.crossproductScratch_.data();
    double sigma = std::sqrt(residualVariance);
    if (cholesky)
      leaf.factorAboveSwitch(crossproduct, out);
    else
      leaf.factorBelowSwitch(tree.rowsAt(nodeIndex),
                           tree.at(nodeIndex).numObservations, y, weights,
                             (k / leaf.scale) * sigma, crossproduct, out);
    leaf.drawGivenFactor(rng, sigma, crossproduct, out);
  }
  /// A RowSorter's sort by marks, the rule that picks it and the marks,
  /// writable so a test can leave one set and read whether the walk ran.
  static void sortByMarks(RowSorter& sorter, const index_t* rows,
                          std::size_t count, index_t* out) {
    sorter.sortByMarks(rows, count, out);
  }
  static bool sortsByMarks(std::size_t count, std::size_t numWords) {
    return RowSorter::sortsByMarks(count, numWords);
  }
  static std::vector<std::uint64_t>& marks(RowSorter& sorter) {
    return sorter.marks_;
  }
  /// The residual-variance posterior's degrees of freedom, nu_0 + #{w_i > 0}
  /// over the model's own precisions, nu_0 + sum of the counts over the rows
  /// in under frequency; AFT's is its contained Gaussian's.
  static double sigmaDegreesOfFreedom(const GaussianResponse& response) {
    return response.sigmaSqPrior_.degreesOfFreedom + response.rowCount_;
  }
  static double sigmaDegreesOfFreedom(const AFTResponse& response) {
    return sigmaDegreesOfFreedom(*response.gaussian_);
  }
  /// The ordinal log Metropolis acceptance for moving free cutpoint gamma_s to
  /// proposal, and a sweep's two draws in isolation (refreshLatents runs them
  /// at once), each at the fits given.
  static double ordinalThresholdLogAcceptance(
    OrdinalResponse& response,
    const double* totalFits,
    std::size_t s,
    double proposal
  ) {
    response.placeRows(totalFits);
    return response.ordinalThresholdLogAcceptance(s, proposal);
  }
  static void updateOrdinalThresholds(OrdinalResponse& response, ext_rng* rng,
                                      const double* totalFits) {
    response.placeRows(totalFits);
    response.updateOrdinalThresholds(rng);
  }
  static void drawLatents(OrdinalResponse& response, ext_rng* rng,
                          const double* totalFits) {
    response.placeRows(totalFits);
    response.drawLatents(rng);
  }
  /// The free cutpoints' proposal scales, that of gamma_s at s - 1.
  static const double* proposalScales(const OrdinalResponse& response) {
    return response.proposalScale_.data();
  }
  /// The distinct counts a drawn negative-binomial shape reads, each with its
  /// rows, by count; and those a response has tallied.
  static std::vector<std::pair<double, double>>
  tally(const NBShapeConditional& conditional) {
    std::vector<std::pair<double, double>> result;
    for (const NBShapeConditional::Tally& t : conditional.tally_)
      result.emplace_back(t.count, t.rows);
    return result;
  }
  static std::vector<std::pair<double, double>>
  tally(const NBResponse& response) {
    return tally(response.shapeConditional_);
  }
  /// The log density a draw of the shape reads, at each of \p shapes.
  static std::vector<double> logDensity(NBShapeConditional& conditional,
                                        const NBRows& rows,
                                        const std::vector<double>& shapes) {
    conditional.takeMeans(rows);
    std::vector<double> result;
    for (double r : shapes) result.push_back(conditional.logDensity(r, rows));
    return result;
  }
  /// Row \p i's log-odds less its fit: offset, shift and -log r.
  static double anchor(const NBResponse& response, std::size_t i) {
    return response.anchor(i);
  }

  // pgdensity::TargetDensity

  /// The node exponent at \p y and the form that formed it.
  static pgdensity::CBall nodeExponent(const pgdensity::TargetDensity& f,
                                       double y, pgdensity::NodeForm& form) {
    return f.formNodeExponent(y, &form);
  }
  /// Whether the second-order form's coefficients are formed at the prepared
  /// point (W0 < 1), and its coefficient c = 2 x - b T1(W0) and S_n / n,
  /// 2 <= n <= kSecondNMax, as balls.
  static bool secondOrder(const pgdensity::TargetDensity& f) {
    return f.second_;
  }
  static pgdensity::RBall secondOrderSlope(const pgdensity::TargetDensity& f) {
    return f.c_;
  }
  static pgdensity::RBall
  secondOrderCoefficient(const pgdensity::TargetDensity& f, int n) {
    return f.sigma_[n];
  }
  /// Whether the lean second-order form's coefficient is formed at the
  /// prepared point (w0 >= 1), and that coefficient ct = 4 x w0 - b tanh w0
  /// as a ball.
  static bool leanSecondOrder(const pgdensity::TargetDensity& f) {
    return f.leanSecond_;
  }
  static pgdensity::RBall
  leanSecondOrderSlope(const pgdensity::TargetDensity& f) {
    return f.ct_;
  }
  /// Forms the second-order form's coefficients, or the lean one's, at the
  /// prepared point whatever the shape, as prepare does from
  /// kSecondOrderMinShape: the coefficients' enclosures hold at every shape.
  static void prepareSecondOrderAnyShape(pgdensity::TargetDensity& f) {
    f.second_ = f.leanSecond_ = false;
    if (f.lean_)
      f.prepareLeanSecondOrder();
    else
      f.prepareSecondOrder();
  }

  // Sampler

  /// Sampler::installAcrossGrids with an install step of the test's own.
  template <typename S, typename Install>
  static bool installAcrossGrids(
      S& sampler, const std::vector<std::vector<double>>& storedCutPoints,
      const double* currentPredictors, Install&& install) {
    return sampler.installAcrossGrids(storedCutPoints, currentPredictors,
                                      std::forward<Install>(install));
  }
};

/// Every chain's every forest's totalFits against its trees' fits summed in
/// tree order, and every value finite.
template <typename S>
bool totalsAreTheTrees(S& sampler, double tolerance) {
  std::size_t n = sampler.data().numObservations;
  std::size_t numForests = sampler.numForests();
  for (std::size_t c = 0; c < sampler.numChains(); ++c) {
    auto& chain = sampler.chain(c);
    for (std::size_t f = 0; f < numForests; ++f) {
      std::size_t numTrees = chain.numTreesInForest(f);
      std::vector<double> fits(n * numTrees);
      TestPeer::forestTreeFits(chain, f, fits.data());
      const std::vector<double>& total = TestPeer::totalFitsInForest(chain, f);
      for (std::size_t i = 0; i < n; ++i) {
        double sum = 0.0;
        for (std::size_t t = 0; t < numTrees; ++t) sum += fits[t * n + i];
        if (!std::isfinite(total[i]) || !std::isfinite(sum) ||
            std::fabs(total[i] - sum) > tolerance * (1.0 + std::fabs(sum)))
          return false;
      }
    }
  }
  return true;
}

}  // namespace bartcore

#endif  // TESTS_CPP_TEST_PEER_HPP
