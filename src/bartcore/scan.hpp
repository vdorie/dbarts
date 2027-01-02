#ifndef BARTCORE_SCAN_HPP
#define BARTCORE_SCAN_HPP

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <utility>
#include <vector>

#include "compiler.hpp"
#include "data.hpp"
#include "model.hpp"
#include "rowtest.hpp"

// Leaf-model-templated cut-scan primitive: for one ordinal variable over a
// node's rows, sum per code what the leaf model scores rows by
// (CutScanLeafModel), prefix-scan those sums into every candidate cut's two
// sides, and score each cut by the leaf's integrated log-likelihood. The
// shared building block of grow-from-root (grow.hpp) and the rule_gibbs move
// (moves.hpp).
//
// Occupancy-aware: a cut with a zero-count side gets the never-selected
// sentinel, so a scan-based builder never creates an empty leaf and the MH
// empty-leaf veto (logLikelihoodForBranch) never fires on this path.
// A score leaves out what every leaf model's does, a sum over the rows (of wz^2
// for a Gaussian leaf) that is additive over any partition of a node's fixed
// member set, so it cancels in every within-node comparison, cut-vs-cut and
// split-vs-no-split.

namespace bartcore {

/// The never-selected weight of an occupancy-empty cut: -inf, so exp of it is
/// exactly zero after the caller's max-shift, and the cut is never drawn.
inline constexpr double cutScanEmptySentinel =
  -std::numeric_limits<double>::infinity();

/// The cuts of ordinal variable \c variable scored over some rows of a node: the
/// rows are summed by their codes as it is made, and scoreCuts() scores every
/// cut from those sums. It works in \c scratch, the caller's to reuse, which it
/// sizes to numCuts[variable] + 2 slots and a few more.
///
/// RNG-free and residual-only: it reads y (the current tree residual) and
/// weights exactly as a leaf's own sums do, so a builder's cut scores are
/// consistent with the leaf sums taken once the tree is split, missing rows
/// included.
template <CutScanLeafModel L>
class CutScan {
public:
  /// Sums the \p numRows rows that \p rows lists, in any order.
  template <typename ResidT>
  CutScan(const ColumnStore& data, std::size_t variable, const index_t* rows,
          std::size_t numRows, const ResidT* y, const double* weights,
          const L& leaf, double k, double residualVariance,
          std::vector<double>& scratch)
    : leaf_(leaf), k_(k), residualVariance_(residualVariance),
      numCuts_(static_cast<std::size_t>(data.numCuts[variable])) {
    const std::size_t missingSlot = numCuts_ + 1;
    scratch.assign((missingSlot + 1 + numOwnSlots) * slotSize(), 0.0);
    slots_ = scratch.data();
    withColumnCodes(data.train, variable, [&](auto codes) {
      const auto addRows = [&](auto slotOf) {
        leaf.slots().addRows(rows, numRows, y, weights, slotOf, slots_);
      };
      // a column that has never held a missing value takes no test for one
      if (data.hasMissing[variable] == 0)
        addRows([=](std::size_t row) BARTCORE_ALWAYS_INLINE {
          return std::size_t{codes.at(row)};
        });
      else
        addRows([=](std::size_t row) BARTCORE_ALWAYS_INLINE {
          const xint_t code = codes.at(row);
          return code == naCode ? missingSlot : std::size_t{code};
        });
    });
    // in the order scoreCuts() adds up a left side, so that the right side of a
    // cut with no weight there, total - left, has a weight of exactly 0
    double* const sumOfCodes = total();
    for (std::size_t code = 0; code <= numCuts_; ++code)
      setSum(sumOfCodes, sumOfCodes, slot(code));
  }

  /// Whether the leaf model scores the sides of the cuts accurately from sums,
  /// asked of all the rows, missing ones included, and so of no one cut.
  bool sumsSuffice() {
    auto joined = ownSide(ofJoined);
    setSum(joined, total(), missing());
    return leaf_.slots().suffice(&joined[0], k_, residualVariance_);
  }

  /// Writes the scores to \p logLikelihood and returns how many: one a cut, or
  /// two where a row is missing. scanOrdinalCuts() has what they are.
  std::size_t scoreCuts(double* logLikelihood, bool routedOccupancy) {
    const bool routesMissing = count(missing()) > 0.0;
    auto left = ownSide(ofLeft), right = ownSide(ofRight),
         joined = ownSide(ofJoined);
    const auto scoreWithMissing = [&](const auto& side) {
      setSum(joined, side, missing());
      return score(joined);
    };
    forEachNumber([&](std::size_t e) { left[e] = 0.0; });
    for (std::size_t cut = 0; cut < numCuts_; ++cut) {
      setSum(left, left, slot(cut));  // codes 0..cut go left
      forEachNumber([&](std::size_t e) { right[e] = total()[e] - left[e]; });
      // Occupancy is membership, the moves' own emptiness: a side holding none
      // but zero-weight members is a legal leaf, scored at no weight, so a
      // weight or a mask moves a candidate's score and never the candidate set.
      // The counts are whole numbers, so the subtraction is exact.
      const bool bothOccupied = count(left) > 0.0 && count(right) > 0.0;
      if (!routesMissing) {
        logLikelihood[cut] = bothOccupied ? score(left) + score(right)
                                          : cutScanEmptySentinel;
        continue;
      }
      // the missing rows occupy the side they are routed to, which only the
      // moves' reading counts
      const bool leftRoutedLegal =
        bothOccupied || (routedOccupancy && count(right) > 0.0);
      const bool rightRoutedLegal =
        bothOccupied || (routedOccupancy && count(left) > 0.0);
      double* const entry = logLikelihood + 2 * cut;
      entry[0] = leftRoutedLegal ? scoreWithMissing(left) + score(right)
                                 : cutScanEmptySentinel;
      entry[1] = rightRoutedLegal ? score(left) + scoreWithMissing(right)
                                  : cutScanEmptySentinel;
    }
    return routesMissing ? 2 * numCuts_ : numCuts_;
  }

private:
  /// The slots after those of the codes and of the missing rows: the sum over
  /// the codes, a cut's two sides, and a side with the missing rows added.
  enum OwnSlot : std::size_t {
    ofAllCodes, ofLeft, ofRight, ofJoined, numOwnSlots
  };

  /// A constant where the leaf model's is.
  auto slotSize() const { return leaf_.slots().size(); }
  using SlotSize = decltype(std::declval<const L&>().slots().size());
  static constexpr bool sizeIsConstant = requires { SlotSize::value; };

  double* slot(std::size_t code) { return slots_ + code * slotSize(); }
  double* missing() { return slot(numCuts_ + 1); }
  double* own(OwnSlot which) { return slot(numCuts_ + 2 + which); }
  double* total() { return own(ofAllCodes); }

  /// A slot to work in: an array where the leaf model's slots are of a constant
  /// size, which the compiler keeps in registers, and \p which of the scan's own
  /// elsewhere.
  auto ownSide(OwnSlot which) {
    if constexpr (sizeIsConstant)
      return std::array<double, SlotSize::value>{};
    else
      return own(which);
  }

  /// Calls each(e) for every number e of a slot, with no loop left where their
  /// count is a constant.
  void forEachNumber(auto each) const {
    if constexpr (sizeIsConstant) {
      BARTCORE_UNROLL
      for (std::size_t e = 0; e < SlotSize::value; ++e) each(e);
    } else {
      for (std::size_t e = 0; e < slotSize(); ++e) each(e);
    }
  }

  // a slot these take is ownSide()'s or a pointer to one in slots_
  double count(const auto& slot) const { return slot[slotSize() - 1]; }

  void setSum(auto& to, const auto& a, const double* b) const {
    forEachNumber([&](std::size_t e) { to[e] = a[e] + b[e]; });
  }

  double score(const auto& slot) const {
    return leaf_.scoreSlot(&slot[0], k_, residualVariance_);
  }

  const L& leaf_;
  double k_, residualVariance_;
  std::size_t numCuts_;
  double* slots_ = nullptr;
};

/// Scan every candidate cut of ordinal variable `variable` over the member ids
/// in indices[0, numMembers), returning how many entries it wrote into
/// logLikelihood. The caller sizes that buffer for the worst case: numCuts
/// entries when no member of the node is missing, 2 * numCuts when one is.
///
/// Entry k of the plain layout scores the split "codes <= k go left"; where the
/// node holds missing members the layout doubles and entry 2k + s scores that
/// same cut with the missing rows routed LEFT (s = 0) or RIGHT (s = 1). A
/// candidate scores as the sum of the leaf's scores of its two sides
/// (CutScanLeafModel), or cutScanEmptySentinel when a side holds no member.
///
/// Constraint the two layouts exist to hold: a candidate's children must
/// partition the SAME member set the caller's no-split term covers. Under MIA a
/// missing row is routed by the rule's own missing direction, so the direction
/// belongs to the candidate wherever it moves a statistic, and the missing
/// rows' sums join the child that direction names - the rule
/// scanCategoricalPartitions already follows, a missing value there being the
/// column's reserved pseudo-category and a real histogram bin the partition
/// routes like any other. Scoring a cut over the non-missing members alone
/// leaves every split score short the missing rows' leaf marginal, which then
/// no longer cancels against the no-split term. Where the node holds NO missing
/// member the direction moves nothing, the plain layout stands, and the caller
/// draws the direction from the prior after the fact.
///
/// Occupancy is read off the NON-MISSING members of both sides rather than
/// the children's totals. That is what keeps a cut every non-missing member
/// falls to one side of undrawable, which is how the scan subsumes the ancestor
/// split interval (grow.hpp); a candidate that survives it leaves neither child
/// empty a fortiori, routing only ever adding members to the side it joins.
///
/// routedOccupancy asks for the MOVES' reading of occupancy instead, which
/// differs from the one above only where the node routes missing rows:
/// Tree::leafIsEmpty asks of each child's ACTUAL members, routed rows
/// included, so a cut every non-missing member falls to one side of is legal
/// in the direction that sends the missing rows to the other. A caller that
/// holds the ancestor interval itself and draws on the distribution the
/// acceptance would have applied passes true; the sentinel then marks
/// exactly the candidates logLikelihoodForBranch would refuse, and every
/// other entry is the sum that function forms for the same split, before what
/// it takes off where the residual is in single precision.
///
/// A leaf model of one parameter alone: another's slots may not suffice, which
/// the caller of a CutScan asks.
template <CutScanLeafModel L, typename ResidT = double>
  requires ScalarLeafModel<L>
std::size_t scanOrdinalCuts(const ColumnStore& data, std::size_t variable,
                            const index_t* indices, std::size_t numMembers,
                            const ResidT* y, const double* weights,
                            const L& leaf, double k, double residualVariance,
                            std::vector<double>& scratch,
                            double* logLikelihood,
                            bool routedOccupancy = false) {
  return CutScan<L>(data, variable, indices, numMembers, y, weights, leaf, k,
                    residualVariance, scratch)
    .scoreCuts(logLikelihood, routedOccupancy);
}

// ---------------------------------------------------------------------------
// The categorical sibling of scanOrdinalCuts.
//
// INIT-ONLY. The candidate set below is not a valid Metropolis-Hastings
// neighborhood and must not be reused as one: above the cap it is truncated to
// a sorted-prefix family and REWEIGHTED so the family carries the whole
// variable's prior mass, and even below it the enumeration is over the
// partitions of the categories PRESENT at the node, with the absent reachable
// positions filled in by post-draw coins - which changes the reverse move's
// reachable sets. The grown forest is handed to the exact MH sweeps, which own
// stationarity; a proposal kernel needs the full 2^R - 2 mask space
// (CGMTreePrior::drawRuleForVariable) instead.

/// Constant-leaf histogram bin: the (count, sum w, sum wz) reduction the
/// ConstantGaussianLeaf marginal consumes. count is the member tally, and is
/// what the occupancy contract reads: emptiness is membership
/// (Tree::leafIsEmpty), so a bin of zero-weight members is occupied and its
/// side scores the marginal at no weight, 0.
struct ConstantLeafScanBin {
  double count = 0.0;
  double sumWeights = 0.0;
  double sumWeightedResponse = 0.0;

  void addObservation(double weight, double response) {
    count += 1.0;
    sumWeights += weight;
    sumWeightedResponse += weight * response;
  }
  void addBin(const ConstantLeafScanBin& other) {
    count += other.count;
    sumWeights += other.sumWeights;
    sumWeightedResponse += other.sumWeightedResponse;
  }
};

/// One category PRESENT at a node: its code and the (count, sum w, sum wz)
/// reduction over the members carrying it.
struct CategoricalScanEntry {
  std::uint32_t code = 0;
  ConstantLeafScanBin bin;
};

/// Present-category count above which the exact enumeration gives way to the
/// sorted-prefix family. 2^(P-1) - 1 = 511 candidates already cover every
/// factor an R user constructs, and raising the cap relocates the boundary
/// rather than removing it: the candidate set doubles per level, so no finite
/// cap makes a 40-level factor enumerable.
///
/// Nothing breaks AT the cap; what changes above it is the proposal
/// distribution, which sees P - 1 sorted prefixes instead of the full
/// balanced-partition set. Cost is not what the cap is protecting:
/// enumerating 511 candidates costs the same as emitting 11 prefixes,
/// because the per-proposal cost is the O(node members) histogram ahead of
/// the enumeration and not the candidate loop.
/// Read only on the grow-from-root path; MH birth draws its categorical
/// rules from the prior and never enumerates. The DEFAULT of
/// SamplerOptions::categoricalExhaustiveCap, which a caller may move.
inline constexpr std::size_t categoricalExhaustiveCap = 10;

/// Caller-owned scratch for the categorical scan. `bins` and `seen` are
/// indexed by CATEGORY CODE and are never cleared wholesale: a column may
/// declare 65536 levels, so an O(K) clear at every node of every tree would
/// dominate the O(numMembers) histogram it precedes. First sight of a code
/// initializes its bin and pushes the code onto `touched`; the clear at the end
/// of the pass walks `touched` alone. Both arrays only ever grow, so the
/// zero-fill invariant on `seen` survives a variable with fewer categories.
struct CategoricalScanScratch {
  /// The present-category count above which this scan emits prefixes instead
  /// of the full partition set: categoricalExhaustiveCap unless a caller
  /// moved it (SamplerOptions::categoricalExhaustiveCap). It rides the
  /// scratch because the scratch is what every enumeration entry point
  /// already has in hand, and it is per chain, so no scan reads another's.
  std::size_t exhaustiveCap = categoricalExhaustiveCap;
  std::vector<ConstantLeafScanBin> bins;
  std::vector<std::uint8_t> seen;
  std::vector<std::uint32_t> touched;
  std::vector<CategoricalScanEntry> present;  // compact, sorted
};

/// How many candidates the enumeration emits for P present categories: the
/// full partition set below the cap, the sorted prefixes above it, and nothing
/// at all when the node holds fewer than two distinct categories (the variable
/// still counts in availableSplitProbability, exactly as an ordinal column all
/// of whose cuts are occupancy-empty already does).
inline std::size_t categoricalNumEmitted(
  std::size_t numPresent, std::size_t cap = categoricalExhaustiveCap) {
  if (numPresent < 2) return 0;
  return numPresent <= cap
    ? (static_cast<std::size_t>(1) << (numPresent - 1)) - 1
    : numPresent - 1;
}

/// Exact branch: whether sorted present position `position` lies on the side
/// candidate `s` accumulates. The enumeration is a PLAIN BINARY COUNTER
/// s = 0 .. 2^(P-1) - 2 over the P - 1 non-anchor positions with position 0
/// (the anchor) always in, so every emitted candidate leaves both sides
/// non-empty, no partition repeats, and the full non-anchor mask - the one
/// that would empty a child - is outside the range by construction. Scoring
/// and the post-draw mask reconstruction call this same function, so a grown
/// mask cannot disagree with the candidate that was scored.
inline bool exactPartitionHoldsPosition(std::int32_t candidate,
                                        std::size_t position) {
  return position == 0 ||
         ((candidate >> (position - 1)) & 1) != 0;
}

/// Fisher branch: candidate c names the sorted prefix of length c + 1.
inline bool prefixPartitionHoldsPosition(std::int32_t candidate,
                                         std::size_t position) {
  return position <= static_cast<std::size_t>(candidate);
}

/// Pass 1 of the categorical scan, and the post-draw reconstruction: histogram
/// the members in indices[0, numMembers) by category code, compact the occupied
/// bins into scratch.present, and sort them ascending by the singleton-category
/// leaf posterior mean sum wz / (a s2 + sum w) - the shrunken analog of
/// LightGBM's cat_smooth, with a s2 > 0 always, so a zero-weight category needs
/// no special case - breaking ties on the code so the order is a deterministic
/// function of the inputs. Returns P, the number of distinct categories present.
///
/// Unlike scanOrdinalCuts there is NO naCode skip: a missing value takes the
/// column's reserved pseudo-category (63 inline, K pooled) and a categorical
/// rule routes it by another bit of the same mask, so it is a real category
/// here and a real histogram bin.
///
/// RNG-free and a pure function of the member set, which is what lets the
/// caller rebuild the winning variable's order AFTER the discrete draw rather
/// than carry it through. `leaf.scale` supplies the leaf prior's scale; every
/// constant leaf the grow path instantiates carries one.
template <ScalarLeafModel L, typename ResidT = double>
std::size_t scanCategoryHistogram(const ColumnStore& data, std::size_t variable,
                                  const index_t* indices,
                                  std::size_t numMembers, const ResidT* y,
                                  const double* weights, const L& leaf,
                                  double k, double residualVariance,
                                  CategoricalScanScratch& scratch) {
  std::size_t numBins =
    data.hasMissing[variable]
      ? static_cast<std::size_t>(
          missingCategoryCode(data.categoryCounts[variable])) + 1
      : static_cast<std::size_t>(data.categoryCounts[variable]);
  if (scratch.bins.size() < numBins) scratch.bins.resize(numBins);
  if (scratch.seen.size() < numBins) scratch.seen.resize(numBins, 0);
  scratch.touched.clear();

  withColumnCodes(data.train, variable, [&](auto codes) {
    for (std::size_t i = 0; i < numMembers; ++i) {
      std::size_t obs = indices[i];
      std::size_t code = codes.at(obs);
      if (scratch.seen[code] == 0) {
        scratch.seen[code] = 1;
        scratch.touched.push_back(static_cast<std::uint32_t>(code));
        scratch.bins[code] = ConstantLeafScanBin{};
      }
      scratch.bins[code].addObservation(weights == nullptr ? 1.0 : weights[obs],
                                        y[obs]);
    }
  });

  scratch.present.clear();
  scratch.present.reserve(scratch.touched.size());
  for (std::uint32_t code : scratch.touched) {
    scratch.seen[code] = 0;  // the only clear the pass performs
    scratch.present.push_back(CategoricalScanEntry{code, scratch.bins[code]});
  }

  double priorVariance = (k / leaf.scale) * (k / leaf.scale) * residualVariance;
  std::sort(scratch.present.begin(), scratch.present.end(),
            [priorVariance](const CategoricalScanEntry& a,
                            const CategoricalScanEntry& b) {
              double keyA =
                a.bin.sumWeightedResponse / (priorVariance + a.bin.sumWeights);
              double keyB =
                b.bin.sumWeightedResponse / (priorVariance + b.bin.sumWeights);
              return keyA != keyB ? keyA < keyB : a.code < b.code;
            });
  return scratch.present.size();
}

/// Scan the partition candidates of categorical variable `variable` over the
/// member ids in indices[0, numMembers), resizing logLikelihood to the emitted
/// count (data-dependent, unlike an ordinal column's fixed numCuts) and
/// returning it. Entry c scores the partition candidate c decodes to as
/// leaf.logIntegratedLikelihood(left) + logIntegratedLikelihood(right), on
/// exactly the scale scanOrdinalCuts and the caller's no-split term use: the
/// omitted sum wz^2 is additive over ANY partition of the node's member set, so
/// it cancels against both.
///
/// Below the cap the enumeration is exact over the present partitions; above it
/// the sorted prefixes stand in for the family. The sentinel is one compare per
/// candidate on each side's member COUNT, and never fires: the enumeration
/// domain puts a present category on each side, so neither child is empty. It
/// is there because the marginal cannot tell a legal side of only zero-weight
/// members from an empty one - both score 0.0 (logIntegratedLikelihood at
/// sumWeights == 0) - so a defect in the enumeration would otherwise be a
/// silently wrong score rather than an undrawable candidate.
template <ScalarLeafModel L, typename ResidT = double>
std::size_t scanCategoricalPartitions(const ColumnStore& data,
                                      std::size_t variable,
                                      const index_t* indices,
                                      std::size_t numMembers, const ResidT* y,
                                      const double* weights, const L& leaf,
                                      double k, double residualVariance,
                                      CategoricalScanScratch& scratch,
                                      std::vector<double>& logLikelihood) {
  std::size_t numPresent =
    scanCategoryHistogram(data, variable, indices, numMembers, y, weights, leaf,
                          k, residualVariance, scratch);
  std::size_t numEmitted =
    categoricalNumEmitted(numPresent, scratch.exhaustiveCap);
  logLikelihood.resize(numEmitted);
  if (numEmitted == 0) return 0;

  const std::vector<CategoricalScanEntry>& present = scratch.present;
  ConstantLeafScanBin total;
  for (const CategoricalScanEntry& entry : present) total.addBin(entry.bin);

  auto score = [&](const ConstantLeafScanBin& left,
                   const ConstantLeafScanBin& right) {
    return left.count <= 0.0 || right.count <= 0.0
      ? cutScanEmptySentinel
      : leaf.logIntegratedLikelihood(k, residualVariance, left.sumWeights,
                                     left.sumWeightedResponse) +
        leaf.logIntegratedLikelihood(k, residualVariance, right.sumWeights,
                                     right.sumWeightedResponse);
  };

  if (numPresent <= scratch.exhaustiveCap) {
    // both sides accumulated from the compact array, so a candidate's suffstat
    // is a pure function of its index: no path-dependent add/subtract sequence,
    // no last-ulp drift into a negative sumWeights, and a trivial decode
    for (std::size_t c = 0; c < numEmitted; ++c) {
      ConstantLeafScanBin left, right;
      for (std::size_t position = 0; position < numPresent; ++position)
        (exactPartitionHoldsPosition(static_cast<std::int32_t>(c), position)
           ? left : right).addBin(present[position].bin);
      logLikelihood[c] = score(left, right);
    }
    return numEmitted;
  }

  // above the cap the prefixes nest, so they accumulate like the ordinal prefix
  // scan; recomputing each in O(P) would be quadratic in a 65536-level column
  ConstantLeafScanBin left;
  for (std::size_t c = 0; c + 1 < numPresent; ++c) {
    left.addBin(present[c].bin);
    ConstantLeafScanBin right;
    right.count = total.count - left.count;
    right.sumWeights = total.sumWeights - left.sumWeights;
    right.sumWeightedResponse =
      total.sumWeightedResponse - left.sumWeightedResponse;
    logLikelihood[c] = score(left, right);
  }
  return numEmitted;
}

}  // namespace bartcore

#endif  // BARTCORE_SCAN_HPP
