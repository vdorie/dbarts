#ifndef BARTCORE_MOVES_HPP
#define BARTCORE_MOVES_HPP

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <type_traits>
#include <vector>

#ifdef BARTCORE_MOVE_CENSUS
#include <chrono>
#include <cstdio>
#include <cstdlib>
#endif

#include <external/random.h>

#include "data.hpp"
#include "leaf_loops.hpp"
#include "model.hpp"
#include "paths.hpp"
#include "scan.hpp"
#include "tree.hpp"
#include "tree_rows.hpp"

// The conjugate Metropolis-Hastings tree moves: birth/death, change, swap,
// perturb and the nog-node rule draw, with their acceptance ratios.

namespace bartcore {

/// One candidate rule in a nog node's closed neighborhood: an ordinal
/// (variable, cut) pair, the missing direction where the node routes a missing
/// row, and the enumeration's log weight. Only a rule that leaves neither
/// child empty is a candidate. missingDirection is -1 where the scan did not
/// score the direction,
/// which is where the node holds no missing member and the direction is drawn
/// from its own conditional afterwards.
struct NogRuleCandidate {
  int32_t variableIndex;
  int32_t splitIndex;
  int missingDirection;
  double logWeight;
};

/// Per-chain scratch for the moves; reused across calls to avoid allocation.
struct MoveScratch {
  std::vector<int32_t> nodeScratch;
  std::vector<double> probabilityScratch;
  Tree::SubtreeSnapshot snapshot;
  // pooled categorical masks: the changed node's reachable set, the pattern
  // draw, and a depth-indexed arena for the validity walk's left-side masks
  std::vector<std::uint64_t> reachableWords;
  std::vector<std::uint64_t> patternWords;
  std::vector<std::uint64_t> maskArena;
  // the nog neighborhood: the candidates, the per-variable availability flags
  // and the cut scan's own buffers, each grown once to the widest column and
  // reused, so an enumeration allocates nothing
  std::vector<NogRuleCandidate> candidates;
  std::vector<std::uint8_t> available;
  std::vector<double> scanSlots;
  std::vector<double> scanScores;
};

/// Default window half-width for the perturb move, in GRID POSITIONS: a
/// displacement is drawn from the cuts within the width of the current one.
/// The width in force is MoveContext::perturbWidth, set per forest from the
/// host's control; it must be positive and at most the cut cap, which keeps
/// current + width inside int32_t. Measured: on a perturb-dominant mixture
/// cut acceptance falls monotonically with the window at every n tried, and
/// effective sample size shows no consistent gain with a wider window, which
/// is why the default stays one.
inline constexpr int32_t perturbWidth = 1;

struct MoveContext {
  const ColumnStore& data;
  const CGMTreePrior& treePrior;
  double birthOrDeathProbability;
  double swapProbability;
  double perturbProbability;
  double ruleGibbsProbability;
  double birthProbability;
  const double* weights;
  double k;
  MoveScratch& scratch;
  // the tree's current leaf-parameter vector M, handed to the scoring of a
  // ParamScoringLeafModel (monotone reads frozen neighbor mu here); null and
  // unread for the conjugate leaves, which integrate every leaf out.
  const double* leafParams = nullptr;
  // the perturb window half-width, in grid positions; read by perturbMove only
  int32_t perturbWidth = ::bartcore::perturbWidth;
  // the weights as sums in single precision read them, unread where there are
  // none (weightsToSum)
  HeldWeights<float> singleWeights{};
};

/// The weights as the sums of residuals held in \p ResidT read them.
template <typename ResidT>
HeldWeights<ResidT> weightsToSum(const MoveContext& ctx) {
  if constexpr (sumsInSingle<ResidT>) {
    assert((ctx.weights == nullptr) == (ctx.singleWeights.values == nullptr));
    return ctx.singleWeights;
  } else {
    return {ctx.weights};
  }
}

/// A branch's score: whether any of its leaves is empty (Tree::leafIsEmpty),
/// which the moves compare FIRST, then the log-likelihood summed over its
/// leaves.
///
/// Emptiness is membership and reads no weight. A leaf whose members all carry
/// zero weight is an ordinary leaf that no likelihood term reaches: the
/// conjugate leaves score it exactly 0, so the branch compares on its other
/// leaves and on prior x transition. An empty leaf's marginal is not taken at
/// all, its branch being refused whatever it would score.
struct BranchScore {
  bool empty;
  double logLikelihood;
};

/// Whether a leaf's score reads its count and its sums and nothing else of its
/// rows. A split into two such leaves is scored from sums taken where the rows
/// lie, and no list of them is made.
template <typename L>
inline constexpr bool scoresFromSums = ScalarLeafModel<L>;

/// Whether the score or the draw of one of the leaves at and below
/// \p branchIndex reads its rows: never where the leaf scoresFromSums, else
/// where one of them has not its sums at hand.
template <typename L>
bool readsRowsBelow(const L& leaf, Tree& tree, int32_t branchIndex, double k,
                    double residualVariance) {
  if constexpr (scoresFromSums<L>) {
    return false;
  } else {
    std::vector<int32_t>& bottoms(tree.bottomScratch);
    bottoms.clear();
    tree.fillBottom(branchIndex, bottoms);
    return std::any_of(bottoms.begin(), bottoms.end(), [&](int32_t i) {
      return leaf.readsRows(tree, i, k, residualVariance);
    });
  }
}

/// The score of the leaves at and below \p branchIndex, \p rows being the
/// branch's as Tree::forEachLeaf() takes them, or null where none of them is
/// read (readsRowsBelow).
///
/// Where the sums are in single precision (sumsInSingle) it is the score over
/// that of one leaf with the same sums, so a lone leaf scores 0. A move compares
/// two sets of leaves over the same rows, whose sums need not add up to the same
/// number: each set takes off its own. Left in, that leaf's score, which grows
/// with the rows, would bring its rounding into the ratio. Where the leaf is
/// bounded by frozen neighbors the one leaf is too, and where they leave it no
/// room nothing is taken off: no move then compares with that leaf.
template <IntegrableLeafModel L, typename ResidT = double>
BranchScore logLikelihoodForBranch(const MoveContext& ctx, const L& leaf,
                                   Tree& tree, int32_t branchIndex,
                                   const index_t* rows, const ResidT* y,
                                   double sigma) {
  std::vector<int32_t>& bottoms(tree.bottomScratch);
  bottoms.clear();
  tree.fillBottom(branchIndex, bottoms);

  // Emptiness is leaf-model independent - it reads membership only - so it is
  // taken here for every leaf model, the branch-owning ones included.
  bool empty = false;
  double result = 0.0;
  for (int32_t i : bottoms) {
    bool leafEmpty = tree.leafIsEmpty(i);
    empty |= leafEmpty;
    // a leaf whose score reads M owns the branch marginal outright (the
    // constrained joint over the touched leaves given frozen neighbors); the
    // conjugate leaves take the per-leaf marginal sum.
    if constexpr (scoresFromSums<L>) {
      if constexpr (!ParamScoringLeafModel<L>)
        if (!leafEmpty)
          result += leaf.logIntegratedLikelihoodForNode(
            tree, y, ctx.weights, ctx.k, sigma * sigma, i);
    } else {
      if (!leafEmpty)
        result += leaf.logIntegratedLikelihoodForNode(
          tree, rows, y, ctx.weights, ctx.k, sigma * sigma, i);
      if (rows != nullptr) rows += tree.at(i).numObservations;
    }
  }

  if constexpr (ParamScoringLeafModel<L>)
    result = leaf.logLikelihoodForBranchWithParams(
      tree, branchIndex, ctx.k, sigma * sigma, ctx.leafParams);
  if constexpr (sumsInSingle<ResidT>) {
    RowSums ofAll;
    for (int32_t i : bottoms) {
      ofAll.weight += tree.at(i).sumWeights;
      ofAll.response += tree.at(i).sumWeightedResponse;
    }
    double ofOneLeaf;
    if constexpr (ParamScoringLeafModel<L>)
      ofOneLeaf = leaf.oneLeafLogMarginal(tree, branchIndex, ofAll,
                                          ctx.leafParams, ctx.k, sigma * sigma,
                                          bottoms);
    else
      ofOneLeaf = leaf.logIntegratedLikelihood(ctx.k, sigma * sigma,
                                               ofAll.weight, ofAll.response);
    if (ofOneLeaf != -HUGE_VAL) result -= ofOneLeaf;
  }
  return {empty, result};
}

/// The rows under \p nodeIndex, which \p rows has chosen, as
/// logLikelihoodForBranch() takes them for the tree they were chosen in.
template <typename L>
const index_t* rowsToScore(const MoveContext& ctx, const L& leaf, Tree& tree,
                           MappedRows& rows, int32_t nodeIndex, double sigma) {
  if (!readsRowsBelow(leaf, tree, nodeIndex, ctx.k, sigma * sigma))
    return nullptr;
  BARTCORE_COUNT_PATH(L, Path::leafSumsByLeaf);
  return rows.listLeaves(ctx.data, tree);
}

/// Readies the leaves below \p nodeIndex, whose rows \p rows has chosen, to be
/// scored under rules that have just changed there: they get their counts and
/// the sums leaf model L reads. Returns the rows as
/// logLikelihoodForBranch() takes them.
template <typename L, typename ResidT>
const index_t* applyRules(const MoveContext& ctx, Tree& tree, MappedRows& rows,
                          int32_t nodeIndex, const ResidT* y) {
  const bool intoTwoLeaves = tree.childrenAreBottom(nodeIndex);
  [[maybe_unused]] const HeldWeights<ResidT> weights =
    weightsToSum<ResidT>(ctx);
  if constexpr (scoresFromSums<L>) {
    // asked first, so that a processor without the loops makes no call for them
    if (leafLoops() != nullptr &&
        rows.sumBelow(ctx.data, tree, y, weights)) {
      BARTCORE_COUNT_PATH(L, intoTwoLeaves ? Path::splitInPlace
                                           : Path::branchInPlace);
      return nullptr;
    }
    if (intoTwoLeaves) {
      BARTCORE_COUNT_PATH(L, Path::splitInPlace);
      rows.sumChildren(ctx.data, tree, y, weights);
      return nullptr;
    }
  }
  BARTCORE_COUNT_PATH(L, intoTwoLeaves ? Path::splitListed
                                       : Path::branchListed);
  const index_t* const list = rows.split(ctx.data, tree);
  if constexpr (scoresFromSums<L>)
    tree.sumLeaves(nodeIndex, list, y, weights);
  return list;
}

/// Resolves a (current, proposal) score pair into the two log-likelihoods the
/// move's acceptance expression consumes: a branch holding an empty leaf
/// against one holding none takes -HUGE_VAL and the comparison is decided
/// there; otherwise it is the arithmetic on the finite parts.
///
/// -HUGE_VAL rather than a finite penalty keeps empty leaves out of the chain
/// state at every scale: a valid branch's log-likelihood is unbounded below,
/// so a finite penalty would be out-penalized by a big node or a small sigma
/// and the empty leaf accepted. No live tree holds an empty leaf - every
/// install of a tree or of data merges or refuses one, and weights and masks
/// cannot make one, emptiness reading neither - so the current branch never
/// carries the penalty and a proposal that does is rejected.
inline void resolveEmptyLeafVeto(const BranchScore& current,
                                 const BranchScore& proposal,
                                 double* currentLogLikelihood,
                                 double* proposalLogLikelihood) {
  *currentLogLikelihood =
    current.empty && !proposal.empty ? -HUGE_VAL : current.logLikelihood;
  *proposalLogLikelihood =
    proposal.empty && !current.empty ? -HUGE_VAL : proposal.logLikelihood;
  // -HUGE_VAL on both sides is the leaf model's own FEASIBILITY sentinel (the
  // monotone empty cone), not the veto; the difference would be NaN, which
  // rejects by comparison but reports an acceptance probability of 1. Reject
  // explicitly instead.
  if (*currentLogLikelihood == -HUGE_VAL && *proposalLogLikelihood == -HUGE_VAL)
    *currentLogLikelihood = 0.0;
}

/// Enumerate the closed rule neighborhood at a nog node - an interior node
/// whose two children are both leaves - into ctx.scratch.candidates, and
/// return whether any candidate survived, \p members being the node's rows, in
/// any order. The candidates are every (available ORDINAL variable, admissible
/// cut) pair, with the missing direction joining the pair wherever the node
/// routes a missing row; the categorical variables are left out, which is what
/// makes a node whose own rule is categorical a fixed point of the move rather
/// than a node it approximates.
///
/// The set reads ANCESTORS only. Tree::collectAvailableVariables and
/// Tree::splitInterval both ignore the node's own rule, and at a nog node
/// there is no descendant to keep satisfiable, so findGoodOrdinalRules
/// coincides with splitInterval and the enumeration is identical from every
/// state in it. Neither does the node's member set move: a rule change parts
/// those rows anew, it does not change which rows are there. That is
/// what closes the neighborhood, and it is why the caller needs no reverse
/// count.
///
/// A candidate's weight is the tree posterior restricted to the node's rule,
/// every factor that does not read it having canceled:
///
///     log w = S                                the scan's marginal over the
///                                              two children
///           + log P(split variable)            constant unless DART is on
///           - log |SI| (- log 2 if routed)     the node's own rule prior
///           + log(1 - growth(left))
///           + log(1 - growth(right))           the prior strictly below
///
/// What cancels: growth at the node itself, every prior factor at or above it,
/// the marginals of every other leaf, and the residual sum of squares the scan
/// omits, which is additive over any partition of a fixed member set. Where
/// the node holds no missing member the two directions score identically, so
/// the cut is enumerated ONCE at prior 1/|SI| - the exact collapsed weight -
/// and the direction is left to its own conditional afterwards; that is why
/// this differs by log 2 per such variable from
/// CGMTreePrior::ruleForVariableLogProbability, which takes its factor two
/// from the COLUMN rather than the node.
///
/// Occupancy comes from the scan, asked for the moves' reading of it (each
/// child's actual members, routed rows included: scanOrdinalCuts): a rule
/// that leaves a child empty is dropped, no move being allowed to install an
/// empty leaf, and a child of only zero-weight members is a child like any
/// other, scoring 0.
///
/// The candidates are scored from sums by code. Whether the leaf model scores
/// the node's cuts accurately that way (CutScan::sumsSuffice) is asked once, of
/// all the node's rows and before any candidate is scored, so the answer does
/// not depend on the rule held: asked of each candidate, it could leave that
/// rule out. Where it is no, there is no candidate.
///
/// Under the private BARTCORE_RULE_GIBBS_CUT_ONLY build the variable loop is
/// held at the incumbent's own variable and the set is that variable's cuts
/// alone, one scan a proposal; the note below the function states why that
/// restriction is still an exact Gibbs step and what it gives up.
template <CutScanLeafModel L, typename ResidT = double>
bool enumerateNogRuleNeighborhood(const MoveContext& ctx, const L& leaf,
                                  Tree& tree, int32_t node,
                                  const index_t* members, const ResidT* y,
                                  double sigma,
                                  std::size_t* numVariablesScanned = nullptr) {
  const ColumnStore& data(ctx.data);
  MoveScratch& scratch(ctx.scratch);
  scratch.candidates.clear();
  if (numVariablesScanned != nullptr) *numVariablesScanned = 0;

  scratch.available.resize(data.numPredictors);
  std::uint8_t* available = scratch.available.data();
  tree.collectAvailableVariables(data, node, available);

  const Node& target(tree.at(node));
  std::size_t numMembers = target.numObservations;
  int32_t leftChild = target.leftChild;
  const Rule incumbent = target.rule;

  // the split-variable prior normalizes over the whole available set, the
  // categorical variables included, so under the uniform prior it is one
  // constant across the candidates and drops out of the normalization; under
  // DART it varies by variable and does not
  const bool weightsColumns = ctx.treePrior.splitProbabilities != nullptr;
  const CGMTreePrior::AvailableWeight availableWeight =
    ctx.treePrior.availableWeight(available, data.numPredictors);

  bool sumsSuffice = false;

  // a throw part way, out of a scan or a candidate's push, puts the incumbent
  // back before it goes on, so the node's rule routes the rows it holds
  try {
    for (std::size_t j = 0; j < data.numPredictors; ++j) {
      if (available[j] == 0 || data.splitsBySubset(j)) continue;
#ifdef BARTCORE_RULE_GIBBS_CUT_ONLY
      // the private cut-only variant: hold the incumbent variable and enumerate
      // its cuts alone, one scan a proposal (the note below the enumerator)
      if (static_cast<int32_t>(j) != incumbent.variableIndex) continue;
#endif
      int32_t low, high;
      tree.splitInterval(data, node, static_cast<int32_t>(j), &low, &high);
      if (high < low) continue;  // availability is this test; belt and braces

      std::size_t numCuts = static_cast<std::size_t>(data.numCuts[j]);
      if (scratch.scanScores.size() < 2 * numCuts)
        scratch.scanScores.resize(2 * numCuts);
      CutScan<L> scan(data, j, members, numMembers, y, ctx.weights, leaf, ctx.k,
                      sigma * sigma, scratch.scanSlots);
      if (numVariablesScanned != nullptr) ++*numVariablesScanned;
      if (!sumsSuffice) {
        sumsSuffice = scan.sumsSuffice();
        if (!sumsSuffice) return false;
      }
      std::size_t written = scan.scoreCuts(scratch.scanScores.data(), true);

      // the doubled layout says the node routes missing rows, so the direction
      // is part of the candidate and the rule prior widens by the same factor
      // two the candidate count does
      bool doubled = numCuts > 0 && written == 2 * numCuts;
      double logRulePrior = -std::log(data.cutIntervalMass(j, low, high)) -
                            (doubled ? std::log(2.0) : 0.0);
      const bool weighted = data.cutsWeighted(j);
      double logVariablePrior =
        weightsColumns
          ? ctx.treePrior.logProbabilityOfColumn(j, availableWeight)
          : 0.0;
      int directions = doubled ? 2 : 1;

      for (int32_t c = low; c <= high; ++c) {
        for (int direction = 0; direction < directions; ++direction) {
          std::size_t entry =
            doubled ? 2 * static_cast<std::size_t>(c) +
                        static_cast<std::size_t>(direction)
                    : static_cast<std::size_t>(c);
          // the rule would leave a child empty
          if (scratch.scanScores[entry] == cutScanEmptySentinel) continue;

          // the below-node prior reads the node's rule through the children's
          // availability, so the candidate is installed to score it and the
          // incumbent restored once the enumeration ends; nothing else here
          // touches membership, a leaf statistic or a draw
          Rule& rule(tree.at(node).rule);
          rule.variableIndex = static_cast<int32_t>(j);
          rule.setSplitIndex(c);
          if (doubled) rule.setMissingGoesRight(direction == 1);
          double below =
            ctx.treePrior.growth(tree, data, leftChild).logComplement +
            ctx.treePrior.growth(tree, data, leftChild + 1).logComplement;
          scratch.candidates.push_back(
            NogRuleCandidate{static_cast<int32_t>(j), c,
                             doubled ? direction : -1,
                             scratch.scanScores[entry] + logVariablePrior +
                               logRulePrior + below +
                               (weighted ? std::log(data.cutWeight(j, c))
                                         : 0.0)});
        }
      }
    }
  } catch (...) {
    tree.at(node).rule = incumbent;
    throw;
  }
  tree.at(node).rule = incumbent;

  return !scratch.candidates.empty();
}

// ===========================================================================
// BARTCORE_RULE_GIBBS_CUT_ONLY: the private cut-only rule draw.
//
// Off in every shipped build and taken only on a private -D build, the way
// the census scaffolding below is. With the macro unset the enumeration and
// the kernel are the joint draw verbatim, the restriction sitting behind an
// ifdef rather than a runtime test.
//
// When it is defined, enumerateNogRuleNeighborhood holds the node's
// INCUMBENT variable and enumerates that variable's admissible cuts alone, so
// a proposal takes ONE CutScan pass rather than one per available
// ordinal variable. Nothing else in the distribution moves: a candidate's
// weight is the same marginal times the same prior factors, the missing
// direction is scored or coined exactly as before, and a node whose own rule
// is categorical is the same fixed point.
//
// It is still an exact Gibbs step. The restricted set is a deterministic
// function of state that the move cannot change - the variable is held, and
// one variable's cuts at a nog node are ancestor-determined exactly as the
// joint set is - so it is the same set from every state in it, its normalizer
// is the same before and after the draw, and no proposal count survives into
// an acceptance. The draw is the full conditional restricted to the set.
//
// Two of the weight's factors cancel outright over one variable's cuts - the
// split-variable prior, and the rule prior 1/|SI| with the log 2 a routed
// node takes beside it - and both are KEPT rather than dropped, so a
// candidate's weight stays on the joint kernel's own scale and the census
// identity reads the same. Only the marginal and the two
// log(1 - growth(child)) factors vary across the restricted set.
//
// What it gives up: the split VARIABLE never moves through this kernel. A
// node reaches another variable only through the change move, at change's own
// share, so a mixture handing change's whole share to this kernel would
// strand the variable axis.
// ===========================================================================

#ifdef BARTCORE_MOVE_CENSUS
// ===========================================================================
// Stage 0 move census: SCAFFOLDING, not part of the sampler.
//
// Compiled only under -DBARTCORE_MOVE_CENSUS. With the macro unset every hook
// expands to nothing and its arguments go unevaluated, so the ordinary build
// carries no code and no cost. Nothing here draws and the probe restores every
// byte it touches, so both builds walk the same RNG stream.
//
// One comma-separated line per structural proposal is appended to the file
// named by BARTCORE_MOVE_CENSUS_FILE; with the variable unset nothing is
// written. Six record kinds, told apart by the first field:
//
//   p,sweep,forest,tree,move,noop,accepted,nodeDepth,treeDepth,interior,
//     logLikelihood,logPrior,logCorrection
//   d,sweep,forest,tree,nodeDepth,displacement,logRatio
//   g,sweep,forest,tree,node,nodeDepth,isNog,interior,nog,scanned,
//     jointCandidates,jointEntropy,jointIncumbent,jointMaximum,jointRank,
//     cutCandidates,cutEntropy,cutIncumbent,cutMaximum,cutRank
//   x,sweep,forest,tree,candidates,entropy,pickWeight,pickRank,maxWeight
//   r,sweep,forest,tree,node,current,target,accepted
//   n,sweep,forest,tree,eligible,scanned,candidates,drew
//   t,sweep,forest,tree,leaves,interior,nog
//   z,sweep,forest,tree,move,accepted,m,pairComponents,needed,counted,
//     logNormalizer,seconds,downSets,work,peakBytes,switched,barkerShare,
//     mergedDownSets
//
// A 'p' record's three log terms are that move's own acceptance expression:
// the veto-resolved log-likelihood difference, the log prior ratio (birth and
// death the growth factors, change and perturb the subtree strictly below the
// node, swap the swapped subtree), and the surviving proposal-density ratio
// (birth and death the transition ratio, change and perturb
// logProposalCorrection, swap 0). All three
// are NA when the proposal never reached a score (noop = 1: pi(T') = 0, an
// unsatisfiable rule draw, or no eligible node), where nodeDepth is -1 if it
// had no target node. treeDepth and interior are the shape the proposal saw,
// which for an accepted birth or death is not the shape it left.
//
// A 'd' record prices the same-variable cut move at a fixed schedule of signed
// displacements of the change proposal's target node, clipped to that node's
// descendant-valid interval and deduplicated after clipping. Same variable, so
// the correction of the move being priced is identically 1 and the log ratio
// is the subtree-below prior difference plus the resolved likelihood
// difference.
//
// A 'g' record rides the same change proposal and prices the CLOSED
// neighborhood a collapsed rule draw at a nog node would have: every
// (available ordinal variable, admissible cut) pair, weighted by the cut
// scan's collapsed marginal times the prior factors that survive - the node's
// own rule prior 1/|SI| (its split-variable factor is uniform over the
// available set and cancels, and both children being leaves the good set IS
// the ancestor interval, so no proposal count enters) and the two
// log(1 - growth(child)) terms that are exactly changeMove's below-node prior.
// jointRank is the incumbent's position by weight, 1 being the largest. The
// cut* fields repeat the summary restricted to the incumbent variable.
// scanned is 0 - and the ten summary fields NA - when the node is not a nog
// node, when any variable available there is categorical, or when the scan
// does not score the leaf model's cuts there.
//
// An 'x' record prices informed death: at every death proposal the nog nodes
// are weighted by exp of the merged-leaf marginal ratio, the merged leaf's
// statistic formed as the two children's sum (its own rows' need a pass this
// probe does not take), and the realized uniform pick is located in that
// distribution.
//
// An 'n' record is written once per rule_gibbs proposal, no-ops included: the
// eligible nog nodes, the ordinal variables scanned at the chosen one, the
// candidates that leave no child empty, and 0 where a rule was drawn among
// them or -1 where there was none to draw. It is the
// move's cost instrument - the first two multiplied and summed over a sweep
// are its cut-scan count - and it is the only record that carries it, the 'g'
// probe riding changeMove, which a nonzero rule_gibbs share is the branch the
// dispatch does not take. A rule_gibbs 'p' record carries no log terms: the
// draw is exact and its acceptance is one, so there is no acceptance
// expression to decompose.
//
// An 'r' record carries the perturb proposal's node and its signed
// displacement, so a run of same-direction accepted displacements at one node
// can be counted offline. Node ids are arena slots a released pair can reuse,
// so a run is only as long as the tree's own identity holds.
//
// A 't' record is per tree per sweep, written after the tree's move settles.
//
// A 'z' record rides every birth/death of a normalized leaf (the monotone
// "leaf" prior): m bounds the move's Z ratio; needed is whether the free
// bound left the decision to the count; counted whether a count ran, which
// with BARTCORE_MOVE_CENSUS_COUNT_ALL set is every move (the decision is
// the same, only the time moves); logNormalizer is log(Z_T0 / Z_T*), the
// term the 'p' record's logPrior carries with a birth's sign (NA there
// when no count ran); seconds, downSets and peakBytes are the count's wall
// time, down-sets and most bytes held at once; work is the Barker hybrid's
// W(U), switched whether W(U) > 2^22 would switch the move, and
// barkerShare a_B / a_MH at the move's full ratio. pairComponents is how many
// of T*'s components hold the pair. mergedDownSets, on an accepted death
// only, is the down-sets of the component the merge leaves in the state,
// counted up to 2^20 (a value past 2^20 means past it).
//
// The location, the shape and the probe's snapshot are per-thread singletons,
// so a threaded run is correct but writes every chain's records to the one
// file interleaved: run the census one chain at a time.
inline void findGoodOrdinalRules(const MoveContext& ctx, const Tree& tree,
                                 int32_t nodeIndex, int32_t variableIndex,
                                 int32_t* lower, int32_t* upper);

namespace census {

inline std::FILE* stream() {
  static std::FILE* file = []() {
    const char* path = std::getenv("BARTCORE_MOVE_CENSUS_FILE");
    return path != nullptr ? std::fopen(path, "a") : nullptr;
  }();
  return file;
}

/// Where the current proposal sits and the shape it saw. The sweep loop sets
/// the location; the hooks stash the shape before the move disturbs it.
struct State {
  long sweep = -1;
  int forest = -1;
  int tree = -1;
  int nodeDepth = -1;
  int treeDepth = 0;
  int interior = 0;
};

inline State& state() {
  static thread_local State s;
  return s;
}

inline void setLocation(long sweep, int forest, int tree) {
  State& s = state();
  s.sweep = sweep;
  s.forest = forest;
  s.tree = tree;
}

inline void walk(const Tree& tree, int32_t i, int depth, State& s) {
  if (depth > s.treeDepth) s.treeDepth = depth;
  if (tree.at(i).isBottom()) return;
  ++s.interior;
  walk(tree, tree.at(i).leftChild, depth + 1, s);
  walk(tree, tree.at(i).leftChild + 1, depth + 1, s);
}

inline void shape(const Tree& tree, int32_t node) {
  State& s = state();
  s.treeDepth = 0;
  s.interior = 0;
  s.nodeDepth = node == invalidNode ? -1 : static_cast<int>(tree.depthOf(node));
  walk(tree, 0, 0, s);
}

/// R-readable numerics: NA for a term the proposal never had, Inf/-Inf for the
/// veto's sentinel, %.17g otherwise.
inline const char* number(double x, char* buffer, std::size_t size) {
  if (std::isnan(x)) return "NA";
  if (std::isinf(x)) return x > 0.0 ? "Inf" : "-Inf";
  std::snprintf(buffer, size, "%.17g", x);
  return buffer;
}

inline void proposal(const char* move, bool noop, bool accepted,
                     double logLikelihood, double logPrior,
                     double logCorrection) {
  std::FILE* file = stream();
  if (file == nullptr) return;
  const State& s = state();
  char b[3][32];
  std::fprintf(file, "p,%ld,%d,%d,%s,%d,%d,%d,%d,%d,%s,%s,%s\n", s.sweep,
               s.forest, s.tree, move, noop ? 1 : 0, accepted ? 1 : 0,
               s.nodeDepth, s.treeDepth, s.interior,
               number(logLikelihood, b[0], sizeof(b[0])),
               number(logPrior, b[1], sizeof(b[1])),
               number(logCorrection, b[2], sizeof(b[2])));
}

/// One normalized birth/death's Z ratio and its count, for the 'z' record.
struct NormalizerRecord {
  int pairComponents = 0;
  double mergedDownSets = std::nan("");
  double logBound = std::nan("");
  double logNormalizer = std::nan("");
  double ratio = std::nan("");
  double seconds = std::nan("");
  double work = std::nan("");
  std::size_t downSets = 0, peakBytes = 0;
  bool needed = false, counted = false;
};

inline bool countAll() {
  static const bool all =
    std::getenv("BARTCORE_MOVE_CENSUS_COUNT_ALL") != nullptr;
  return all;
}

inline void normalizer(const char* move, bool accepted,
                       const NormalizerRecord& r) {
  std::FILE* file = stream();
  if (file == nullptr) return;
  const State& s = state();
  char b[5][32];
  double share = std::nan("");
  if (r.counted && std::isfinite(r.ratio) && r.ratio > 0.0)
    share = r.ratio < 1.0 ? 1.0 / (1.0 + r.ratio) : r.ratio / (1.0 + r.ratio);
  std::fprintf(file,
               "z,%ld,%d,%d,%s,%d,%.0f,%d,%d,%d,%s,%s,%lu,%s,%lu,%s,%s,%s\n",
               s.sweep, s.forest, s.tree, move, accepted ? 1 : 0,
               std::exp(r.logBound), r.pairComponents, r.needed ? 1 : 0,
               r.counted ? 1 : 0,
               number(r.logNormalizer, b[0], sizeof(b[0])),
               number(r.seconds, b[1], sizeof(b[1])),
               static_cast<unsigned long>(r.downSets),
               number(r.work, b[2], sizeof(b[2])),
               static_cast<unsigned long>(r.peakBytes),
               r.counted ? (r.work > 4194304.0 ? "1" : "0") : "NA",
               number(share, b[3], sizeof(b[3])),
               number(r.mergedDownSets, b[4], sizeof(b[4])));
}

/// How many of T*'s components hold the move's pair, from the order the
/// leaf built for the move.
template <typename L>
void notePairComponents(const L& leaf, NormalizerRecord& r) {
  if constexpr (requires { leaf.pendingPair; }) {
    const auto& order = leaf.count.order;
    r.pairComponents = order.componentOf[leaf.pendingPair.first] ==
                               order.componentOf[leaf.pendingPair.second]
                         ? 1 : 2;
  }
}

/// The down-sets of the component holding `node` after an accepted death,
/// counted up to 2^20 in a scratch of the census's own.
template <typename L>
void noteMergedDownSets(const L& leaf, const Tree& tree, int32_t node,
                        NormalizerRecord& r) {
  if constexpr (requires { leaf.directions; }) {
    static thread_local MonotoneCountScratch scratch;
    buildMonotoneLeafOrder(tree, *leaf.data, leaf.directions.data(),
                           scratch.order);
    const MonotoneOrderComponent& c =
      scratch.order.components[scratch.order.componentOf[
        scratch.order.positionOf(node)]];
    monotoneLogExtensions(c, scratch, false, std::size_t(1) << 20);
    r.mergedDownSets = static_cast<double>(scratch.downSets);
  }
}

/// Count a move's Z ratio, timed.
template <typename L>
double timedNormalizer(const L& leaf, NormalizerRecord& r) {
  auto start = std::chrono::steady_clock::now();
  double result = leaf.logNormalizerRatio();
  r.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() -
                                            start).count();
  r.counted = true;
  if constexpr (requires { leaf.pendingWork; }) {
    r.work = leaf.pendingWork.work;
    r.downSets = leaf.pendingWork.downSets;
    r.peakBytes = leaf.pendingWork.peakBytes;
  }
  return result;
}

/// A proposal that never reached a score.
inline void noop(const char* move, const Tree& tree, int32_t node) {
  shape(tree, node);
  double na = std::nan("");
  proposal(move, true, false, na, na, na);
}

template <IntegrableLeafModel L, typename ResidT>
void cutProbe(const MoveContext& ctx, const L& leaf, Tree& tree,
              MappedRows& rows, int32_t node, const ResidT* y, double sigma) {
  std::FILE* file = stream();
  if (file == nullptr) return;
  Rule rule = tree.at(node).rule;
  if (ctx.data.splitsBySubset(static_cast<std::size_t>(rule.variableIndex)))
    return;  // a first cut move is ordinal-only

  int32_t lower, upper;
  findGoodOrdinalRules(ctx, tree, node, rule.variableIndex, &lower, &upper);
  if (upper < lower) return;
  int32_t current = rule.splitIndex();
  int32_t leftChild = tree.at(node).leftChild;

  const CGMTreePrior& prior(ctx.treePrior);
  double belowX = prior.treeLogProbability(tree, ctx.data, leftChild) +
                  prior.treeLogProbability(tree, ctx.data, leftChild + 1);
  rows.choose(tree, node);
  BranchScore xScore = logLikelihoodForBranch(
    ctx, leaf, tree, node, rowsToScore(ctx, leaf, tree, rows, node, sigma), y,
    sigma);

  static thread_local Tree::SubtreeSnapshot snapshot;
  const State& s = state();
  char b[32];
  int32_t last = 0;
  for (int32_t step : {-8, -4, -2, -1, 1, 2, 4, 8}) {
    int32_t target = std::clamp(current + step, lower, upper);
    if (target - current == 0 || target - current == last) continue;
    last = target - current;

    tree.snapshotSubtree(node, snapshot);
    tree.at(node).rule.setSplitIndex(target);
    const index_t* proposed = applyRules<L>(ctx, tree, rows, node, y);
    double belowY = prior.treeLogProbability(tree, ctx.data, leftChild) +
                    prior.treeLogProbability(tree, ctx.data, leftChild + 1);
    BranchScore yScore =
      logLikelihoodForBranch(ctx, leaf, tree, node, proposed, y, sigma);
    double xLogL, yLogL;
    resolveEmptyLeafVeto(xScore, yScore, &xLogL, &yLogL);
    tree.restoreSubtree(snapshot);

    std::fprintf(file, "d,%ld,%d,%d,%d,%d,%s\n", s.sweep, s.forest, s.tree,
                 static_cast<int>(tree.depthOf(node)), last,
                 number((belowY - belowX) + (yLogL - xLogL), b, sizeof(b)));
  }
}

/// A discrete neighborhood, summarized: how many candidates carry finite
/// weight, the entropy of the normalized weights in nats, the incumbent's
/// share and its rank by weight (1 the largest), and the largest share.
struct Neighborhood {
  double candidates = 0.0;
  double entropy = 0.0;
  double incumbent = 0.0;
  double maximum = 0.0;
  double rank = 0.0;
};

/// Normalize log weights and summarize them. A candidate whose weight is the
/// scan's occupancy sentinel counts for nothing: the empty-leaf veto scores it
/// -inf, so it is in the neighborhood at weight zero. Entries are restricted
/// to those tagged `tag` when that is non-negative, which is how the
/// single-variable neighborhood reuses the joint enumeration.
inline Neighborhood summarizeNeighborhood(const std::vector<double>& logWeight,
                                          const std::vector<int32_t>& tags,
                                          int32_t tag,
                                          std::size_t incumbentIndex) {
  Neighborhood out;
  double largest = -HUGE_VAL;
  for (std::size_t i = 0; i < logWeight.size(); ++i) {
    if (tag >= 0 && tags[i] != tag) continue;
    if (!std::isfinite(logWeight[i])) continue;
    out.candidates += 1.0;
    if (logWeight[i] > largest) largest = logWeight[i];
  }
  if (out.candidates == 0.0) return out;

  double total = 0.0;
  for (std::size_t i = 0; i < logWeight.size(); ++i) {
    if (tag >= 0 && tags[i] != tag) continue;
    if (!std::isfinite(logWeight[i])) continue;
    total += std::exp(logWeight[i] - largest);
  }
  double incumbentWeight = std::isfinite(logWeight[incumbentIndex])
    ? std::exp(logWeight[incumbentIndex] - largest) / total
    : 0.0;
  double entropy = 0.0;
  double rank = 1.0;
  for (std::size_t i = 0; i < logWeight.size(); ++i) {
    if (tag >= 0 && tags[i] != tag) continue;
    if (!std::isfinite(logWeight[i])) continue;
    double p = std::exp(logWeight[i] - largest) / total;
    if (p > 0.0) entropy -= p * std::log(p);
    if (p > incumbentWeight) rank += 1.0;
  }
  out.entropy = entropy;
  out.incumbent = incumbentWeight;
  out.maximum = std::exp(0.0) / total;
  out.rank = rank;
  return out;
}

inline void countShape(const Tree& tree, int32_t i, int* leaves, int* interior,
                       int* nog) {
  if (tree.at(i).isBottom()) {
    ++*leaves;
    return;
  }
  ++*interior;
  if (tree.childrenAreBottom(i)) ++*nog;
  countShape(tree, tree.at(i).leftChild, leaves, interior, nog);
  countShape(tree, tree.at(i).leftChild + 1, leaves, interior, nog);
}

/// The closed rule neighborhood at the change proposal's target node, priced
/// but not drawn from. Enumerates (available ordinal variable, admissible cut)
/// and weights each by the cut scan's collapsed marginal times the surviving
/// prior factors; the node's rule is written and restored, and no membership,
/// leaf statistic or draw is touched.
template <IntegrableLeafModel L, typename ResidT>
void nogProbe(const MoveContext& ctx, const L& leaf, Tree& tree,
              MappedRows& rows, int32_t node, const ResidT* y, double sigma) {
  std::FILE* file = stream();
  if (file == nullptr) return;

  int leaves = 0, interior = 0, nog = 0;
  countShape(tree, 0, &leaves, &interior, &nog);
  bool isNog = tree.childrenAreBottom(node);
  bool scanned = false;
  Neighborhood joint, cut;

  if constexpr (!ParamScoringLeafModel<L>) {
    const ColumnStore& data(ctx.data);
    static thread_local std::vector<std::uint8_t> available;
    static thread_local std::vector<double> logWeight;
    static thread_local std::vector<int32_t> tags;

    available.resize(data.numPredictors);
    std::size_t numAvailable =
      tree.collectAvailableVariables(data, node, available.data());
    bool allOrdinal = isNog && numAvailable > 0;
    for (std::size_t j = 0; allOrdinal && j < data.numPredictors; ++j)
      if (available[j] != 0 && data.splitsBySubset(j)) allOrdinal = false;

    if (allOrdinal) {
      // the kernel's own enumeration, so the probe cannot drift from the
      // weights the move draws from
      const Rule incumbent = tree.at(node).rule;
      rows.choose(tree, node);
      enumerateNogRuleNeighborhood(ctx, leaf, tree, node,
                                   rows.listLeaves(ctx.data, tree), y, sigma);
      std::size_t incumbentIndex = 0;
      bool foundIncumbent = false;
      logWeight.clear();
      tags.clear();
      for (const NogRuleCandidate& candidate : ctx.scratch.candidates) {
        if (!foundIncumbent &&
            candidate.variableIndex == incumbent.variableIndex &&
            candidate.splitIndex == incumbent.splitIndex() &&
            (candidate.missingDirection < 0 ||
             (candidate.missingDirection == 1) ==
               incumbent.missingGoesRight())) {
          incumbentIndex = logWeight.size();
          foundIncumbent = true;
        }
        logWeight.push_back(candidate.logWeight);
        tags.push_back(candidate.variableIndex);
      }

      if (foundIncumbent) {
        joint = summarizeNeighborhood(logWeight, tags, -1, incumbentIndex);
        cut = summarizeNeighborhood(logWeight, tags, incumbent.variableIndex,
                                    incumbentIndex);
        scanned = true;
      }
    }
  }

  const State& s = state();
  double na = std::nan("");
  char b[10][32];
  std::fprintf(file,
               "g,%ld,%d,%d,%d,%d,%d,%d,%d,%d,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s\n",
               s.sweep, s.forest, s.tree, node,
               static_cast<int>(tree.depthOf(node)), isNog ? 1 : 0, interior,
               nog, scanned ? 1 : 0,
               number(scanned ? joint.candidates : na, b[0], sizeof(b[0])),
               number(scanned ? joint.entropy : na, b[1], sizeof(b[1])),
               number(scanned ? joint.incumbent : na, b[2], sizeof(b[2])),
               number(scanned ? joint.maximum : na, b[3], sizeof(b[3])),
               number(scanned ? joint.rank : na, b[4], sizeof(b[4])),
               number(scanned ? cut.candidates : na, b[5], sizeof(b[5])),
               number(scanned ? cut.entropy : na, b[6], sizeof(b[6])),
               number(scanned ? cut.incumbent : na, b[7], sizeof(b[7])),
               number(scanned ? cut.maximum : na, b[8], sizeof(b[8])),
               number(scanned ? cut.rank : na, b[9], sizeof(b[9])));
}

/// Scalar leaves whose marginal is a function of (k, sigma^2, sum w, sum wz),
/// so that of several leaves put together can be taken from their nodes' sums.
/// The variance forest's scale leaf is none.
template <typename L>
concept ScannableLeafModel =
  ScalarLeafModel<L> && requires(const L leaf, double d) {
    { leaf.logIntegratedLikelihood(d, d, d, d) } -> std::same_as<double>;
  };

/// Informed death, priced but not drawn from: the nog nodes weighted by exp of
/// the merged-leaf marginal ratio, with the uniform pick located in that
/// distribution. Pure arithmetic on the cached leaf statistics - the merged
/// leaf's pair is the two children's sum, which is what makes the weight
/// vector free.
template <IntegrableLeafModel L>
void deathProbe(const MoveContext& ctx, const L& leaf, const Tree& tree,
                int32_t picked, double sigma) {
  std::FILE* file = stream();
  if (file == nullptr) return;

  bool scored = false;
  Neighborhood out;
  if constexpr (ScannableLeafModel<L>) {
    static thread_local std::vector<int32_t> nogNodes;
    static thread_local std::vector<double> logWeight;
    static thread_local std::vector<int32_t> tags;
    nogNodes.clear();
    tree.fillNoGrand(0, nogNodes);
    logWeight.clear();
    tags.clear();
    std::size_t incumbentIndex = 0;
    double residualVariance = sigma * sigma;
    for (int32_t v : nogNodes) {
      const Node& left(tree.at(tree.at(v).leftChild));
      const Node& right(tree.at(tree.at(v).leftChild + 1));
      double merged = leaf.logIntegratedLikelihood(
        ctx.k, residualVariance, left.sumWeights + right.sumWeights,
        left.sumWeightedResponse + right.sumWeightedResponse);
      double split =
        leaf.logIntegratedLikelihood(ctx.k, residualVariance, left.sumWeights,
                                     left.sumWeightedResponse) +
        leaf.logIntegratedLikelihood(ctx.k, residualVariance, right.sumWeights,
                                     right.sumWeightedResponse);
      if (v == picked) incumbentIndex = logWeight.size();
      logWeight.push_back(merged - split);
      tags.push_back(-1);
    }
    if (!logWeight.empty()) {
      out = summarizeNeighborhood(logWeight, tags, -1, incumbentIndex);
      scored = true;
    }
  }

  const State& s = state();
  double na = std::nan("");
  char b[5][32];
  std::fprintf(file, "x,%ld,%d,%d,%s,%s,%s,%s,%s\n", s.sweep, s.forest, s.tree,
               number(scored ? out.candidates : na, b[0], sizeof(b[0])),
               number(scored ? out.entropy : na, b[1], sizeof(b[1])),
               number(scored ? out.incumbent : na, b[2], sizeof(b[2])),
               number(scored ? out.rank : na, b[3], sizeof(b[3])),
               number(scored ? out.maximum : na, b[4], sizeof(b[4])));
}

/// The perturb proposal's node and signed displacement, so consecutive
/// same-direction accepted displacements at one node can be counted offline.
inline void perturbProbe(int32_t node, int32_t current, int32_t target,
                         bool accepted) {
  std::FILE* file = stream();
  if (file == nullptr) return;
  const State& s = state();
  std::fprintf(file, "r,%ld,%d,%d,%d,%d,%d,%d\n", s.sweep, s.forest, s.tree,
               node, current, target, accepted ? 1 : 0);
}

/// The rule-Gibbs kernel's own cost record: the eligible nog nodes the
/// proposal chose among, the ordinal variables it scanned at the node it
/// chose, the candidates that enumeration left standing and whether a rule
/// was drawn among them (0, or -1 where there was nothing to draw from). The
/// product of
/// the first two summed over a sweep is the move's cut-scan cost, which no
/// other record carries: the 'g' probe rides changeMove, which a nonzero
/// rule_gibbs share is the branch the dispatch does not take.
inline void gibbsProbe(std::size_t eligible, std::size_t scanned,
                       std::size_t candidates, int drew) {
  std::FILE* file = stream();
  if (file == nullptr) return;
  const State& s = state();
  std::fprintf(file, "n,%ld,%d,%d,%lu,%lu,%lu,%d\n", s.sweep, s.forest, s.tree,
               static_cast<unsigned long>(eligible),
               static_cast<unsigned long>(scanned),
               static_cast<unsigned long>(candidates), drew);
}

/// One tree's settled shape, written once per tree per sweep.
inline void treeShape(const Tree& tree) {
  std::FILE* file = stream();
  if (file == nullptr) return;
  int leaves = 0, interior = 0, nog = 0;
  countShape(tree, 0, &leaves, &interior, &nog);
  const State& s = state();
  std::fprintf(file, "t,%ld,%d,%d,%d,%d,%d\n", s.sweep, s.forest, s.tree,
               leaves, interior, nog);
}

}  // namespace census

#define BARTCORE_CENSUS_NOOP(move, tree, node) census::noop(move, tree, node)
#define BARTCORE_CENSUS_SHAPE(tree, node) census::shape(tree, node)
#define BARTCORE_CENSUS_PROPOSAL(...) census::proposal(__VA_ARGS__)
#define BARTCORE_CENSUS_CUTS(...) census::cutProbe(__VA_ARGS__)
#define BARTCORE_CENSUS_LOCATION(...) census::setLocation(__VA_ARGS__)
#define BARTCORE_CENSUS_NOG(...) census::nogProbe(__VA_ARGS__)
#define BARTCORE_CENSUS_DEATHS(...) census::deathProbe(__VA_ARGS__)
#define BARTCORE_CENSUS_PERTURB(...) census::perturbProbe(__VA_ARGS__)
#define BARTCORE_CENSUS_GIBBS(...) census::gibbsProbe(__VA_ARGS__)
#define BARTCORE_CENSUS_TREE(tree) census::treeShape(tree)
#define BARTCORE_CENSUS_NORMALIZER(...) census::normalizer(__VA_ARGS__)
#else
#define BARTCORE_CENSUS_NOOP(move, tree, node) ((void)0)
#define BARTCORE_CENSUS_SHAPE(tree, node) ((void)0)
#define BARTCORE_CENSUS_PROPOSAL(...) ((void)0)
#define BARTCORE_CENSUS_CUTS(...) ((void)0)
#define BARTCORE_CENSUS_LOCATION(...) ((void)0)
#define BARTCORE_CENSUS_NOG(...) ((void)0)
#define BARTCORE_CENSUS_DEATHS(...) ((void)0)
#define BARTCORE_CENSUS_PERTURB(...) ((void)0)
#define BARTCORE_CENSUS_GIBBS(...) ((void)0)
#define BARTCORE_CENSUS_TREE(tree) ((void)0)
#define BARTCORE_CENSUS_NORMALIZER(...) ((void)0)
#endif  // BARTCORE_MOVE_CENSUS

inline double probabilityOfBirthStep(const MoveContext& ctx, const Tree& tree,
                                     bool birthableNodeExists) {
  if (!birthableNodeExists) return 0.0;
  if (tree.hasSingleNode()) return 1.0;
  return ctx.birthProbability;
}

inline bool birthableNodeExists(const MoveContext& ctx, Tree& tree) {
  if (ctx.treePrior.everyNodeCanSplit(tree)) return true;
  std::vector<int32_t>& bottoms(tree.bottomScratch);
  bottoms.clear();
  tree.fillBottom(0, bottoms);
  for (int32_t i : bottoms)
    if (ctx.treePrior.canSplit(tree, ctx.data, i)) return true;
  return false;
}

inline double probabilityOfSelectingNodeForDeath(Tree& tree,
                                                 std::vector<int32_t>& scratch) {
  scratch.clear();
  tree.fillNoGrand(0, scratch);
  if (scratch.empty()) return 0.0;
  return 1.0 / static_cast<double>(scratch.size());
}

inline double probabilityOfSelectingNodeForBirth(const MoveContext& ctx,
                                                 Tree& tree) {
  if (tree.hasSingleNode()) return 1.0;

  std::vector<int32_t>& bottoms(tree.bottomScratch);
  bottoms.clear();
  tree.fillBottom(0, bottoms);

  double totalProbability = 0.0;
  for (int32_t i : bottoms)
    totalProbability += ctx.treePrior.canSplit(tree, ctx.data, i) ? 1.0 : 0.0;

  if (totalProbability <= 0.0) return 0.0;
  return 1.0 / totalProbability;
}

inline int32_t drawBirthableNode(const MoveContext& ctx, ext_rng* rng, Tree& tree,
                                 double* nodeSelectionProbability) {
  if (tree.hasSingleNode()) {
    *nodeSelectionProbability = 1.0;
    return 0;
  }

  std::vector<int32_t>& bottoms(ctx.scratch.nodeScratch);
  bottoms.clear();
  tree.fillBottom(0, bottoms);

  std::vector<double>& probabilities(ctx.scratch.probabilityScratch);
  probabilities.resize(bottoms.size());
  double totalProbability = 0.0;
  for (size_t i = 0; i < bottoms.size(); ++i) {
    probabilities[i] =
      ctx.treePrior.canSplit(tree, ctx.data, bottoms[i]) ? 1.0 : 0.0;
    totalProbability += probabilities[i];
  }

  if (totalProbability <= 0.0) {
    *nodeSelectionProbability = 0.0;
    return invalidNode;
  }

  misc_scalarMultiplyVectorInPlace(probabilities.data(), probabilities.size(),
                                   1.0 / totalProbability);
  size_t index = ext_rng_drawFromDiscreteDistribution(rng, probabilities.data(),
                                                      probabilities.size());
  *nodeSelectionProbability = probabilities[index];
  return bottoms[index];
}

/// The Metropolis-Hastings decision of a normalized leaf's birth or death,
/// ratio the move's ratio without the Z term. Z_T0 / Z_T* = m theta with
/// theta <= 1 (logBound = log m), so a birth's full ratio is at most
/// ratio m and a death's at least ratio / m: a birth with u >= ratio m is
/// rejected, and a death with u < ratio / m accepted, without counting.
/// Otherwise the count runs and the decision is plain MH on the full ratio,
/// which is written back. The count is held to the bound, so rounding can
/// never make the count and the bound disagree for one u. logNormalizer is
/// NaN when no count ran.
template <typename L>
bool decideNormalizedMove(const L& leaf, double u, double logBound,
                          bool birth, double* ratio, double* logNormalizer
#ifdef BARTCORE_MOVE_CENSUS
                          , census::NormalizerRecord* censusRecord = nullptr
#endif
) {
#ifdef BARTCORE_MOVE_CENSUS
  census::NormalizerRecord unused;
  census::NormalizerRecord& record =
    censusRecord != nullptr ? *censusRecord : unused;
#endif
  *logNormalizer = std::numeric_limits<double>::quiet_NaN();
  bool decided = false, accept = false;
  if (birth && !(u < *ratio * std::exp(logBound))) {
    decided = true;  // rejected by the bound
  } else if (!birth && !(*ratio > 0.0)) {
    decided = true;  // the merged cone is empty
  } else if (!birth && u < *ratio * std::exp(-logBound)) {
    decided = accept = true;  // accepted by the bound
  }
#ifdef BARTCORE_MOVE_CENSUS
  record.logBound = logBound;
  record.needed = !decided;
  census::notePairComponents(leaf, record);
  if (decided && census::countAll() && (birth || *ratio > 0.0)) {
    double counted = std::min(census::timedNormalizer(leaf, record), logBound);
    record.logNormalizer = counted;
    record.ratio = *ratio * std::exp(birth ? counted : -counted);
  }
#endif
  if (decided) return accept;
#ifdef BARTCORE_MOVE_CENSUS
  double logRatio = census::timedNormalizer(leaf, record);
#else
  double logRatio = leaf.logNormalizerRatio();
#endif
  logRatio = std::min(logRatio, logBound);
  *logNormalizer = logRatio;
  *ratio *= std::exp(birth ? logRatio : -logRatio);
#ifdef BARTCORE_MOVE_CENSUS
  record.logNormalizer = logRatio;
  record.ratio = *ratio;
#endif
  return u < *ratio;
}

template <IntegrableLeafModel L, typename ResidT = double>
double birthOrDeathMove(const MoveContext& ctx, const L& leaf, ext_rng* rng,
                        Tree& tree, MappedRows& rows, const ResidT* y,
                        double sigma, bool* stepTaken, bool* stepWasBirth,
                        int32_t* changedNode = nullptr) {
  // A root-only tree whose lone leaf admits no split variable can neither birth
  // (no rule to draw) nor die (no children); its move is a no-op this sweep.
  // The single-node branch below would otherwise force a birth and draw a rule
  // for invalidVariable. A movable tree never reaches here, so RNG is untouched.
  if (tree.hasSingleNode() && !birthableNodeExists(ctx, tree)) {
    *stepTaken = false;
    *stepWasBirth = false;
    BARTCORE_CENSUS_NOOP("death", tree, invalidNode);
    return 0.0;
  }

  double ratio;

  double transitionProbabilityOfSelectingNodeForBirth;
  int32_t nodeToChange =
    drawBirthableNode(ctx, rng, tree, &transitionProbabilityOfSelectingNodeForBirth);

  double transitionProbabilityOfBirthStep =
    probabilityOfBirthStep(ctx, tree, nodeToChange != invalidNode);

  if (ext_rng_simulateBernoulli(rng, transitionProbabilityOfBirthStep) == 1) {
    *stepWasBirth = true;
    BARTCORE_CENSUS_SHAPE(tree, nodeToChange);

    double parentPriorGrowthProbability =
      ctx.treePrior.growthProbability(tree, ctx.data, nodeToChange);
    double oldPriorProbability = 1.0 - parentPriorGrowthProbability;
    rows.choose(tree, nodeToChange);
    BranchScore oldScore = logLikelihoodForBranch(
      ctx, leaf, tree, nodeToChange,
      rowsToScore(ctx, leaf, tree, rows, nodeToChange, sigma), y, sigma);

    // The proposal rule is drawn from the prior, so its density cancels with
    // the prior's in the acceptance ratio.
    size_t maskPoolMark = tree.maskPoolMark();
    Rule newRule = ctx.treePrior.drawRuleAndVariable(tree, ctx.data, rng, nodeToChange);
    tree.splitLeaf(nodeToChange, newRule);
    const index_t* newRows = applyRules<L>(ctx, tree, rows, nodeToChange, y);

    // A rejected pooled draw is the last pool allocation, so the mark reclaims
    // it. No row has been moved.
    auto undoBirth = [&]() {
      tree.unsplitLeaf(nodeToChange);
      tree.truncateMaskPool(maskPoolMark);
    };

    // a throw from here to the decision, an allocation failure, a cancel
    // or a count's, leaves the tree at T0 before it goes on
    bool accept = false;
    [[maybe_unused]] double logNormalizer = 0.0;
    double priorRatio = 1.0, transitionRatio = 1.0;
    double oldLogLikelihood = 0.0, newLogLikelihood = 0.0;
#ifdef BARTCORE_MOVE_CENSUS
    census::NormalizerRecord record;
#endif
    [[maybe_unused]] bool normalized = false;
    try {
      double leftPriorGrowthProbability = ctx.treePrior.growthProbability(
        tree, ctx.data, tree.at(nodeToChange).leftChild);
      double rightPriorGrowthProbability = ctx.treePrior.growthProbability(
        tree, ctx.data, tree.at(nodeToChange).leftChild + 1);
      double newPriorProbability = parentPriorGrowthProbability *
                                   (1.0 - leftPriorGrowthProbability) *
                                   (1.0 - rightPriorGrowthProbability);

      BranchScore newScore = logLikelihoodForBranch(
        ctx, leaf, tree, nodeToChange, newRows, y, sigma);

      // T* is in place: the normalized leaf builds its order here, and counts
      // off it only if the bound leaves the decision open
      [[maybe_unused]] double logBound = 0.0;
      if constexpr (NormalizedLeafModel<L>) {
        normalized = leaf.normalizerIsActive();
        if (normalized)
          logBound = leaf.prepareLogNormalizerRatio(tree, nodeToChange);
      }

      double transitionProbabilityOfDeathStep =
        1.0 - probabilityOfBirthStep(ctx, tree, birthableNodeExists(ctx, tree));
      double transitionProbabilityOfSelectingNodeForDeath =
        probabilityOfSelectingNodeForDeath(tree, ctx.scratch.nodeScratch);

      priorRatio = newPriorProbability / oldPriorProbability;
      transitionRatio =
        (transitionProbabilityOfDeathStep * transitionProbabilityOfSelectingNodeForDeath) /
        (transitionProbabilityOfBirthStep * transitionProbabilityOfSelectingNodeForBirth);
      resolveEmptyLeafVeto(oldScore, newScore, &oldLogLikelihood, &newLogLikelihood);
      double likelihoodRatio = std::exp(newLogLikelihood - oldLogLikelihood);

      ratio = priorRatio * likelihoodRatio * transitionRatio;

      double u = ext_rng_simulateContinuousUniform(rng);
      if constexpr (NormalizedLeafModel<L>) {
        if (normalized) {
          accept = decideNormalizedMove(leaf, u, logBound, true, &ratio,
                                        &logNormalizer
#ifdef BARTCORE_MOVE_CENSUS
                                        , &record
#endif
          );
        } else {
          accept = u < ratio;
        }
      } else {
        accept = u < ratio;
      }
    } catch (...) {
      undoBirth();
      throw;
    }

    if (accept) {
      rows.keep(ctx.data, tree);
      *stepTaken = true;
      if (changedNode != nullptr) *changedNode = nodeToChange;
    } else {
      undoBirth();
      *stepTaken = false;
    }
    BARTCORE_CENSUS_PROPOSAL("birth", false, *stepTaken,
                             newLogLikelihood - oldLogLikelihood,
                             std::log(priorRatio) + logNormalizer,
                             std::log(transitionRatio));
    if constexpr (NormalizedLeafModel<L>)
      if (normalized) BARTCORE_CENSUS_NORMALIZER("birth", *stepTaken, record);
  } else {
    *stepWasBirth = false;

    double transitionProbabilityOfDeathStep = 1.0 - transitionProbabilityOfBirthStep;

    double transitionProbabilityOfSelectingNodeForDeath;
    std::vector<int32_t>& noGrand(ctx.scratch.nodeScratch);
    noGrand.clear();
    tree.fillNoGrand(0, noGrand);
    size_t index =
      ext_rng_simulateUnsignedIntegerUniformInRange(rng, 0, noGrand.size());
    transitionProbabilityOfSelectingNodeForDeath =
      1.0 / static_cast<double>(noGrand.size());
    nodeToChange = noGrand[index];
    BARTCORE_CENSUS_SHAPE(tree, nodeToChange);
    BARTCORE_CENSUS_DEATHS(ctx, leaf, tree, nodeToChange, sigma);

    double parentPriorGrowthProbability =
      ctx.treePrior.growthProbability(tree, ctx.data, nodeToChange);
    double leftPriorGrowthProbability = ctx.treePrior.growthProbability(
      tree, ctx.data, tree.at(nodeToChange).leftChild);
    double rightPriorGrowthProbability = ctx.treePrior.growthProbability(
      tree, ctx.data, tree.at(nodeToChange).leftChild + 1);
    rows.choose(tree, nodeToChange);
    const index_t* const oldRows =
      rowsToScore(ctx, leaf, tree, rows, nodeToChange, sigma);
    BranchScore oldScore = logLikelihoodForBranch(ctx, leaf, tree, nodeToChange,
                                                  oldRows, y, sigma);

    // T* is the current tree: the normalized leaf builds its order before the
    // children are orphaned; the count, if needed, reads that order only
    [[maybe_unused]] bool normalized = false;
    [[maybe_unused]] double logBound = 0.0;
    if constexpr (NormalizedLeafModel<L>) {
      normalized = leaf.normalizerIsActive();
      if (normalized)
        logBound = leaf.prepareLogNormalizerRatio(tree, nodeToChange);
    }

    Node oldNode = tree.at(nodeToChange);
    tree.orphanChildren(nodeToChange);

    // the scores and the count run with the children orphaned, since the
    // bound needs the merged leaf's score; a throw before the decision, an
    // allocation failure, a cancel or a count's, reattaches them, as a
    // rejection does, before it goes on
    bool accept = false;
    [[maybe_unused]] double logNormalizer = 0.0;
    double priorRatio = 1.0, transitionRatio = 1.0;
    double oldLogLikelihood = 0.0, newLogLikelihood = 0.0;
#ifdef BARTCORE_MOVE_CENSUS
    census::NormalizerRecord record;
#endif
    try {
      const index_t* newRows = nullptr;
      if constexpr (!scoresFromSums<L>) newRows = rows.split(ctx.data, tree);
      BranchScore newScore = logLikelihoodForBranch(
        ctx, leaf, tree, nodeToChange, newRows, y, sigma);
      double transitionProbabilityOfBirthStepReverse =
        probabilityOfBirthStep(ctx, tree, true);
      double reverseTransitionProbabilityOfSelectingNodeForBirth =
        probabilityOfSelectingNodeForBirth(ctx, tree);

      double oldPriorProbability = parentPriorGrowthProbability *
                                   (1.0 - leftPriorGrowthProbability) *
                                   (1.0 - rightPriorGrowthProbability);
      double newPriorProbability = 1.0 - parentPriorGrowthProbability;

      priorRatio = newPriorProbability / oldPriorProbability;
      transitionRatio =
        (transitionProbabilityOfBirthStepReverse * reverseTransitionProbabilityOfSelectingNodeForBirth) /
        (transitionProbabilityOfDeathStep * transitionProbabilityOfSelectingNodeForDeath);
      resolveEmptyLeafVeto(oldScore, newScore, &oldLogLikelihood, &newLogLikelihood);
      double likelihoodRatio = std::exp(newLogLikelihood - oldLogLikelihood);

      ratio = priorRatio * likelihoodRatio * transitionRatio;

      double u = ext_rng_simulateContinuousUniform(rng);
      if constexpr (NormalizedLeafModel<L>) {
        if (normalized) {
          accept = decideNormalizedMove(leaf, u, logBound, false, &ratio,
                                        &logNormalizer
#ifdef BARTCORE_MOVE_CENSUS
                                        , &record
#endif
          );
        } else {
          accept = u < ratio;
        }
      } else {
        accept = u < ratio;
      }
    } catch (...) {
      tree.at(nodeToChange) = oldNode;
      throw;
    }

    if (accept) {
      // a later sweep may read the sum of the weights where it stands, and is
      // to find what it would sum
      if constexpr (scoresFromSums<L>) {
        const HeldWeights<ResidT> weights = weightsToSum<ResidT>(ctx);
        if (weights.values != nullptr)
          tree.at(nodeToChange).sumWeights =
            weights.unit * rows.sumOfWeights(weights.values);
      }
      rows.keep(ctx.data, tree);
      tree.releasePair(oldNode.leftChild);
      *stepTaken = true;
      if (changedNode != nullptr) *changedNode = nodeToChange;
#ifdef BARTCORE_MOVE_CENSUS
      if constexpr (NormalizedLeafModel<L>)
        if (normalized)
          census::noteMergedDownSets(leaf, tree, nodeToChange, record);
#endif
    } else {
      tree.at(nodeToChange) = oldNode;  // reattaches children unchanged
      *stepTaken = false;
    }
    BARTCORE_CENSUS_PROPOSAL("death", false, *stepTaken,
                             newLogLikelihood - oldLogLikelihood,
                             std::log(priorRatio) - logNormalizer,
                             std::log(transitionRatio));
    if constexpr (NormalizedLeafModel<L>)
      if (normalized) BARTCORE_CENSUS_NORMALIZER("death", *stepTaken, record);
  }

  return ratio < 1.0 ? ratio : 1.0;
}

/// Ordinal cut range at nodeIndex that keeps every descendant split on the
/// same variable logically satisfiable (findGoodOrdinalRules).
inline void findGoodOrdinalRules(const MoveContext& ctx, const Tree& tree,
                                 int32_t nodeIndex, int32_t variableIndex,
                                 int32_t* lower, int32_t* upper) {
  int32_t leftIndex, rightIndex;
  tree.splitInterval(ctx.data, nodeIndex, variableIndex, &leftIndex, &rightIndex);

  // min/max split index used for the variable in each child's subtree
  struct Walker {
    static void minMax(const Tree& tree, int32_t i, int32_t variableIndex,
                       int32_t* min, int32_t* max) {
      const Node& node(tree.at(i));
      if (node.isBottom()) return;
      if (node.rule.variableIndex == variableIndex) {
        if (node.rule.splitIndex() < *min) *min = node.rule.splitIndex();
        if (node.rule.splitIndex() > *max) *max = node.rule.splitIndex();
      }
      minMax(tree, node.leftChild, variableIndex, min, max);
      minMax(tree, node.leftChild + 1, variableIndex, min, max);
    }
  };

  int32_t leftMin = rightIndex + 1, leftMaxOut = leftIndex - 1;
  int32_t rightMinOut = rightIndex + 1, rightMax = leftIndex - 1;
  Walker::minMax(tree, tree.at(nodeIndex).leftChild, variableIndex, &leftMin,
                 &leftMaxOut);
  Walker::minMax(tree, tree.at(nodeIndex).leftChild + 1, variableIndex,
                 &rightMinOut, &rightMax);
  int32_t leftMax = leftMaxOut;
  int32_t rightMin = rightMinOut;

  *lower = std::max(leftIndex, leftMax + 1);
  *upper = std::min(rightIndex, rightMin - 1);
  // a split beneath keeps a level seen between it and this cut
  ctx.data.narrowToLevelsSeen(static_cast<size_t>(variableIndex), lower, upper);
}

inline bool categoricalSubtreeIsValid(const Tree& tree, int32_t nodeIndex,
                                      int32_t variableIndex,
                                      std::uint64_t reachable);
inline bool categoricalSubtreeIsValidWide(const Tree& tree, int32_t nodeIndex,
                                          int32_t variableIndex,
                                          const std::uint64_t* reachable,
                                          size_t numWords,
                                          std::uint64_t* arena, size_t depth);

/// Draw a categorical assignment straight from the node prior (the
/// propose-from-prior mechanism): a single unrestricted gauge-pattern draw
/// over the
/// reachable set, with no descendant-validity rejection loop. Returns true and
/// fills newRule when the draw leaves every same-variable descendant
/// satisfiable; returns false (pi(T') = 0, an automatic no-op) otherwise. The
/// prior density 1/(2^R - 2) cancels the node's rule prior exactly, so the
/// acceptance keeps only the subtree-below and likelihood ratios.
inline bool drawCategoricalRuleFromPrior(const MoveContext& ctx, ext_rng* rng,
                                         Tree& tree, int32_t nodeToChange,
                                         int32_t newVariableIndex, Rule& newRule,
                                         size_t maskPoolMark) {
  int32_t leftChild = tree.at(nodeToChange).leftChild;
  return tree.withReachableMask(
    ctx.data, nodeToChange, newVariableIndex, ctx.scratch.reachableWords,
    nullptr,
    [&](const std::uint64_t* reachable, size_t numWords) {
      size_t numReachable = maskPopcount(reachable, numWords);
      ctx.scratch.patternWords.resize(numWords);
      ctx.scratch.maskArena.resize((tree.nodes.size() + 1) * numWords);
      size_t offset = tree.allocateMask(numWords);
      CGMTreePrior::drawCategoryPatternWide(
        rng, numReachable, ctx.scratch.patternWords.data(), numWords);
      std::uint64_t* directions = tree.mutableMaskWordsFor(offset);
      CGMTreePrior::categoryDirectionsForPatternWide(
        reachable, ctx.scratch.patternWords.data(), directions, numWords);
      std::uint64_t* leftReachable = ctx.scratch.maskArena.data();
      maskAndNot(reachable, directions, leftReachable, numWords);
      if (!categoricalSubtreeIsValidWide(tree, leftChild, newVariableIndex,
                                         leftReachable, numWords,
                                         ctx.scratch.maskArena.data(), 1) ||
          !categoricalSubtreeIsValidWide(tree, leftChild + 1, newVariableIndex,
                                         directions, numWords,
                                         ctx.scratch.maskArena.data(), 1)) {
        tree.truncateMaskPool(maskPoolMark);
        return false;
      }
      newRule.setMaskOffset(offset);
      return true;
    },
    [&](std::uint64_t reachable) {
      int numReachable = std::popcount(reachable);
      std::uint64_t pattern =
        CGMTreePrior::drawCategoryPattern(rng, numReachable);
      std::uint64_t directions =
        CGMTreePrior::categoryDirectionsForPattern(reachable, pattern);
      if (!categoricalSubtreeIsValid(tree, leftChild, newVariableIndex,
                                     reachable & ~directions) ||
          !categoricalSubtreeIsValid(tree, leftChild + 1, newVariableIndex,
                                     directions))
        return false;  // narrow columns allocate no pool words to reclaim
      newRule.setCategoryDirections(directions);
      return true;
    });
}

/// Puts \p newRule in place of interior node \p nodeIndex's, the subtree below
/// keeping its shape and rules, or leaves the tree as it was: the
/// Metropolis-Hastings step of a move that replaces one rule. It is taken with
/// probability
///   alpha = exp( B(T') - B(T) + yLogL - xLogL + logProposalCorrection )
/// capped at one, which is returned. B is the tree-prior log-probability of the
/// subtree STRICTLY BELOW the node, the prior's other factors being the
/// caller's to cancel or to put into the correction.
///
/// \p maskPoolMark is the tree's from before newRule was drawn. A pooled rule's
/// words are the last allocation, so they go with the rule; where it is taken,
/// those of the rule it replaces are garbage the chain compacts later. \p move
/// names the move in the census.
template <IntegrableLeafModel L, typename ResidT>
double metropolisJumpToRule(const MoveContext& ctx, const L& leaf, ext_rng* rng,
                            Tree& tree, MappedRows& rows, int32_t nodeIndex,
                            const Rule& newRule,
                            size_t maskPoolMark, double logProposalCorrection,
                            const ResidT* y, double sigma, bool* stepTaken,
                            int32_t* changedNode,
                            [[maybe_unused]] const char* move) {
  const int32_t leftChild = tree.at(nodeIndex).leftChild;
  const auto logPriorBelow = [&] {
    return ctx.treePrior.treeLogProbability(tree, ctx.data, leftChild) +
           ctx.treePrior.treeLogProbability(tree, ctx.data, leftChild + 1);
  };
  const double belowX = logPriorBelow();
  rows.choose(tree, nodeIndex);
  const BranchScore xScore = logLikelihoodForBranch(
    ctx, leaf, tree, nodeIndex,
    rowsToScore(ctx, leaf, tree, rows, nodeIndex, sigma), y, sigma);

  tree.snapshotSubtree(nodeIndex, ctx.scratch.snapshot);
  const auto putBack = [&] {
    tree.restoreSubtree(ctx.scratch.snapshot);
    tree.truncateMaskPool(maskPoolMark);
  };

  // a throw while T' is in place, an allocation failure in its score, puts
  // T back before it goes on, as a rejection does
  tree.at(nodeIndex).rule = newRule;
  double belowY = 0.0;
  BranchScore yScore{};
  try {
    const index_t* newRows = applyRules<L>(ctx, tree, rows, nodeIndex, y);
    belowY = logPriorBelow();
    yScore = logLikelihoodForBranch(ctx, leaf, tree, nodeIndex, newRows, y,
                                    sigma);
  } catch (...) {
    putBack();
    throw;
  }

  // the veto gates the one exp the acceptance has always taken: the resolved
  // pair reproduces its exact argument wherever neither branch holds an empty
  // leaf
  double xLogL, yLogL;
  resolveEmptyLeafVeto(xScore, yScore, &xLogL, &yLogL);
  double alpha =
    std::exp((belowY - belowX) + (yLogL - xLogL) + logProposalCorrection);
  alpha = alpha > 1.0 ? 1.0 : alpha;

  if (ext_rng_simulateBernoulli(rng, alpha) == 1) {
    rows.keep(ctx.data, tree);
    *stepTaken = true;
    if (changedNode != nullptr) *changedNode = nodeIndex;
  } else {
    putBack();
  }
  BARTCORE_CENSUS_PROPOSAL(move, false, *stepTaken, yLogL - xLogL,
                           belowY - belowX, logProposalCorrection);
  return alpha;
}

/// Change-move proposal kernel: redraw the split variable and rule at an
/// internal node, keeping the subtree below in place. The acceptance satisfies
/// detailed balance,
///   alpha = exp( B(T') - B(T) + yLogL - xLogL + logProposalCorrection ),
/// where B is the tree-prior log-probability of the subtree STRICTLY BELOW the
/// changed node; every prior factor at or above the node cancels between T and
/// T', as in birth/death. The correction is the surviving proposal-density
/// ratio q(T|T')/q(T'|T) and composes PER SIDE, because the forward density
/// uses the new variable v''s mechanism and the reverse the old variable v's:
///   logProposalCorrection =
///       (v' ordinal ? log|Valid_T(v')| - log|SI(v')| : 0)
///     + (v  ordinal ? log|SI(v)| - log|Valid_T'(v)| : 0).
/// An ordinal side draws uniformly over the descendant-valid good set while
/// the node's rule prior normalizes over the ancestor-only interval, leaving
/// the counted ratio (|SI| the interval size, |Valid| the good-set count; the
/// variable prior and missing coin cancel within the side). On a weighted
/// column the draw and the prior are by weight, and each |.| is the set's
/// summed weight; the drawn rule's own weight cancels. A categorical side
/// draws straight from the node prior (drawCategoricalRuleFromPrior), whose
/// density cancels its side's prior factor exactly and contributes nothing; a
/// forward draw that strands a descendant split is an automatic no-op
/// (pi(T') = 0). findGoodOrdinalRules and splitInterval both ignore the node's
/// OWN rule, so the reverse ordinal count, re-enumerated on the current tree,
/// equals its value on the changed tree and always contains the old rule
/// (>= 1, never zero); a same-variable redraw gives correction 1. Omitting the
/// correction is the CGM-lineage defect this repairs.
template <IntegrableLeafModel L, typename ResidT = double>
double changeMove(const MoveContext& ctx, const L& leaf, ext_rng* rng, Tree& tree,
                  MappedRows& rows, const ResidT* y, double sigma,
                  bool* stepTaken, int32_t* changedNode = nullptr) {
  *stepTaken = false;

  std::vector<int32_t>& notBottom(ctx.scratch.nodeScratch);
  notBottom.clear();
  tree.fillNotBottom(0, notBottom);
  if (notBottom.empty()) {
    BARTCORE_CENSUS_NOOP("change", tree, invalidNode);
    return -1.0;
  }

  size_t nodeNumber =
    ext_rng_simulateUnsignedIntegerUniformInRange(rng, 0, notBottom.size());
  int32_t nodeToChange = notBottom[nodeNumber];
  BARTCORE_CENSUS_CUTS(ctx, leaf, tree, rows, nodeToChange, y, sigma);
  BARTCORE_CENSUS_NOG(ctx, leaf, tree, rows, nodeToChange, y, sigma);
  BARTCORE_CENSUS_SHAPE(tree, nodeToChange);

  int32_t newVariableIndex =
    ctx.treePrior.drawSplitVariable(tree, ctx.data, rng, nodeToChange);
  assert(newVariableIndex != invalidVariable);

  Rule newRule;
  newRule.variableIndex = newVariableIndex;
  // every exit that does not take the rule truncates the pool back to here
  size_t maskPoolMark = tree.maskPoolMark();

  const bool newIsCategorical =
    ctx.data.splitsBySubset(static_cast<size_t>(newVariableIndex));
  int32_t oldVariableIndex = tree.at(nodeToChange).rule.variableIndex;
  const bool oldIsCategorical =
    ctx.data.splitsBySubset(static_cast<size_t>(oldVariableIndex));
  // new-side and old-side ordinal masses: position counts on an unweighted
  // column, summed weights on a weighted one
  double forwardValid = 0.0, forwardInterval = 0.0;
  double reverseValid = 0.0, reverseInterval = 0.0;

  if (newIsCategorical) {
    // counting descendant-valid gauge patterns is exponential for wide masks,
    // so a categorical proposal draws from the prior; the density cancels the
    // node's rule prior and its side contributes no correction
    if (!drawCategoricalRuleFromPrior(ctx, rng, tree, nodeToChange,
                                      newVariableIndex, newRule,
                                      maskPoolMark)) {
      BARTCORE_CENSUS_NOOP("change", tree, nodeToChange);
      return -1.0;  // pi(T') = 0: an unsatisfiable prior draw is a no-op
    }
  } else {
    int32_t left, right;
    tree.splitInterval(ctx.data, nodeToChange, newVariableIndex, &left, &right);
    int32_t lower, upper;
    findGoodOrdinalRules(ctx, tree, nodeToChange, newVariableIndex, &lower, &upper);
    if (upper - lower + 1 <= 0) {
      BARTCORE_CENSUS_NOOP("change", tree, nodeToChange);
      return -1.0;
    }

    newRule.setSplitIndex(
      drawCutPosition(ctx.data, rng, newVariableIndex, lower, upper));
    // like the birth draw: the missing direction is a fresh symmetric coin
    // whenever the column can route a missing value
    if (ctx.data.hasMissing[static_cast<size_t>(newVariableIndex)])
      newRule.setMissingGoesRight(ext_rng_simulateBernoulli(rng, 0.5) == 1);

    size_t newColumn = static_cast<size_t>(newVariableIndex);
    forwardValid = ctx.data.cutIntervalMass(newColumn, lower, upper);
    forwardInterval = ctx.data.cutIntervalMass(newColumn, left, right);
  }

  if (!oldIsCategorical) {
    // the reverse count re-enumerates the OLD variable on the current tree;
    // splitInterval and findGoodOrdinalRules both ignore the node's own rule,
    // so it always contains the old rule and never vanishes. Never run these
    // ordinal counters on a categorical column - a categorical reverse side
    // is a prior draw whose density cancels, contributing nothing.
    int32_t oldLeft, oldRight, oldLower, oldUpper;
    tree.splitInterval(ctx.data, nodeToChange, oldVariableIndex, &oldLeft,
                       &oldRight);
    findGoodOrdinalRules(ctx, tree, nodeToChange, oldVariableIndex, &oldLower,
                         &oldUpper);
    size_t oldColumn = static_cast<size_t>(oldVariableIndex);
    reverseValid = ctx.data.cutIntervalMass(oldColumn, oldLower, oldUpper);
    reverseInterval = ctx.data.cutIntervalMass(oldColumn, oldLeft, oldRight);
  }

  // interaction constraint: the variable was drawn feasibly against
  // nodeToChange's ANCESTORS, but the unchanged subtree below may now strand a
  // descendant (a co-occurrence or order break the drawn variable introduces).
  // treeLogProbability delegates to the availability primitives, which cannot
  // self-detect a node whose OWN variable is barred, so score the -1.0 no-op
  // (pi(T') = 0) directly, exactly as the unsatisfiable categorical draw does.
  if (tree.hasInteractionConstraint()) {
    Rule savedRule = tree.at(nodeToChange).rule;
    tree.at(nodeToChange).rule = newRule;
    bool valid = false;
    try {
      valid = tree.interactionSubtreeIsValid(nodeToChange);
    } catch (...) {
      tree.at(nodeToChange).rule = savedRule;
      tree.truncateMaskPool(maskPoolMark);
      throw;
    }
    tree.at(nodeToChange).rule = savedRule;
    if (!valid) {
      tree.truncateMaskPool(maskPoolMark);
      BARTCORE_CENSUS_NOOP("change", tree, nodeToChange);
      return -1.0;
    }
  }

  double logProposalCorrection = 0.0;
  if (!newIsCategorical && !oldIsCategorical) {
    logProposalCorrection =
      std::log(reverseInterval) - std::log(forwardInterval) +
      std::log(forwardValid) - std::log(reverseValid);
  } else if (!newIsCategorical) {
    logProposalCorrection = std::log(forwardValid) - std::log(forwardInterval);
  } else if (!oldIsCategorical) {
    logProposalCorrection = std::log(reverseInterval) - std::log(reverseValid);
  }

  // the node's own split-variable and rule-prior factors cancel against the
  // proposal or are carried by logProposalCorrection
  return metropolisJumpToRule(ctx, leaf, rng, tree, rows, nodeToChange, newRule,
                              maskPoolMark, logProposalCorrection, y, sigma,
                              stepTaken, changedNode, "change");
}

/// ordinalRuleIsValid: every descendant split on variableIndex must fall
/// inside the interval implied by its ancestors, narrowed as splitInterval's
/// is.
inline bool ordinalRuleIsValid(const ColumnStore& data, const Tree& tree,
                               int32_t nodeIndex, int32_t variableIndex,
                               int32_t leftIndex, int32_t rightIndex) {
  const Node& node(tree.at(nodeIndex));
  if (node.isBottom()) return true;

  if (node.rule.variableIndex == variableIndex) {
    int32_t splitIndex = node.rule.splitIndex();
    data.narrowToLevelsSeen(static_cast<size_t>(variableIndex), &leftIndex,
                            &rightIndex);
    if (splitIndex < leftIndex || splitIndex > rightIndex) return false;
    return ordinalRuleIsValid(data, tree, node.leftChild, variableIndex,
                              leftIndex, splitIndex - 1) &&
           ordinalRuleIsValid(data, tree, node.leftChild + 1, variableIndex,
                              splitIndex + 1, rightIndex);
  }

  return ordinalRuleIsValid(data, tree, node.leftChild, variableIndex,
                            leftIndex, rightIndex) &&
         ordinalRuleIsValid(data, tree, node.leftChild + 1, variableIndex,
                            leftIndex, rightIndex);
}

/// categoricalSubtreeIsValid: every split on variableIndex in the subtree
/// must stay in the canonical gauge (its directions confined to the
/// categories reaching it) and keep at least one reachable category on each
/// side; reachable is the mask entering the subtree.
inline bool categoricalSubtreeIsValid(const Tree& tree, int32_t nodeIndex,
                                      int32_t variableIndex,
                                      std::uint64_t reachable) {
  const Node& node(tree.at(nodeIndex));
  if (node.isBottom()) return true;

  if (node.rule.variableIndex == variableIndex) {
    std::uint64_t directions = node.rule.categoryDirections();
    if ((directions & ~reachable) != 0 || directions == 0 ||
        directions == reachable)
      return false;
    return categoricalSubtreeIsValid(tree, node.leftChild, variableIndex,
                                     reachable & ~directions) &&
           categoricalSubtreeIsValid(tree, node.leftChild + 1, variableIndex,
                                     directions);
  }

  return categoricalSubtreeIsValid(tree, node.leftChild, variableIndex,
                                   reachable) &&
         categoricalSubtreeIsValid(tree, node.leftChild + 1, variableIndex,
                                   reachable);
}

/// The pooled-column analog: reachable spans numWords words, the left
/// branch's filtered set lives in the arena's slot at depth (deeper matching
/// rules use higher slots, so a frame's mask survives its subtree), and the
/// right branch reads the rule's own immutable pool words.
inline bool categoricalSubtreeIsValidWide(const Tree& tree, int32_t nodeIndex,
                                          int32_t variableIndex,
                                          const std::uint64_t* reachable,
                                          size_t numWords,
                                          std::uint64_t* arena, size_t depth) {
  const Node& node(tree.at(nodeIndex));
  if (node.isBottom()) return true;

  if (node.rule.variableIndex == variableIndex) {
    const std::uint64_t* directions = tree.maskWordsFor(node.rule);
    if (!maskIsSubsetOf(directions, reachable, numWords) ||
        maskIsZero(directions, numWords) ||
        maskEquals(directions, reachable, numWords))
      return false;
    std::uint64_t* leftReachable = arena + depth * numWords;
    maskAndNot(reachable, directions, leftReachable, numWords);
    return categoricalSubtreeIsValidWide(tree, node.leftChild, variableIndex,
                                         leftReachable, numWords, arena,
                                         depth + 1) &&
           categoricalSubtreeIsValidWide(tree, node.leftChild + 1,
                                         variableIndex, directions, numWords,
                                         arena, depth + 1);
  }

  return categoricalSubtreeIsValidWide(tree, node.leftChild, variableIndex,
                                       reachable, numWords, arena, depth) &&
         categoricalSubtreeIsValidWide(tree, node.leftChild + 1, variableIndex,
                                       reachable, numWords, arena, depth);
}

inline bool ruleIsValid(const MoveContext& ctx, const Tree& tree, int32_t nodeIndex,
                        int32_t variableIndex) {
  if (ctx.data.splitsBySubset(static_cast<size_t>(variableIndex))) {
    return tree.withReachableMask(
      ctx.data, nodeIndex, variableIndex, ctx.scratch.reachableWords, nullptr,
      [&](const std::uint64_t* reachable, size_t numWords) {
        ctx.scratch.maskArena.resize((tree.nodes.size() + 1) * numWords);
        return categoricalSubtreeIsValidWide(tree, nodeIndex, variableIndex,
                                             reachable, numWords,
                                             ctx.scratch.maskArena.data(), 0);
      },
      [&](std::uint64_t reachable) {
        return categoricalSubtreeIsValid(tree, nodeIndex, variableIndex,
                                         reachable);
      });
  }

  int32_t leftIndex, rightIndex;
  tree.splitInterval(ctx.data, nodeIndex, variableIndex, &leftIndex, &rightIndex);
  return ordinalRuleIsValid(ctx.data, tree, nodeIndex, variableIndex, leftIndex,
                            rightIndex);
}

template <IntegrableLeafModel L, typename ResidT = double>
double swapMove(const MoveContext& ctx, const L& leaf, ext_rng* rng, Tree& tree,
                MappedRows& rows, const ResidT* y, double sigma,
                bool* stepTaken, int32_t* changedNode = nullptr) {
  *stepTaken = false;

  std::vector<int32_t>& swappable(ctx.scratch.nodeScratch);
  swappable.clear();
  tree.fillSwappable(0, swappable);
  if (swappable.empty()) {
    BARTCORE_CENSUS_NOOP("swap", tree, invalidNode);
    return -1.0;
  }

  size_t nodeNumber =
    ext_rng_simulateUnsignedIntegerUniformInRange(rng, 0, swappable.size());
  int32_t parent = swappable[nodeNumber];
  BARTCORE_CENSUS_SHAPE(tree, parent);
  int32_t leftChild = tree.at(parent).leftChild;
  int32_t rightChild = leftChild + 1;

  bool leftHasRule = !tree.at(leftChild).isBottom();
  bool rightHasRule = !tree.at(rightChild).isBottom();
  bool childrenHaveSameRule = leftHasRule && rightHasRule &&
    tree.rulesAreEqual(ctx.data, tree.at(leftChild).rule,
                       tree.at(rightChild).rule);

  double alpha;

  // The swap gives the parent a child's rule and each swapped child the
  // parent's. When the two children share a rule both are swapped; otherwise
  // one is picked (a fair coin when both carry a rule, else the only one that
  // does). Either way every swapped child's original rule is childRule, so the
  // two cases differ only in which children move - captured in swapChildren.
  Rule parentRule = tree.at(parent).rule;
  Rule childRule;
  int32_t swapChildren[2];
  int numSwapChildren;
  if (!childrenHaveSameRule) {
    int32_t child;
    if (leftHasRule && rightHasRule) {
      child = ext_rng_simulateBernoulli(rng, 0.5) == 1 ? leftChild : rightChild;
    } else {
      child = leftHasRule ? leftChild : rightChild;
    }
    childRule = tree.at(child).rule;
    swapChildren[0] = child;
    numSwapChildren = 1;
  } else {
    childRule = tree.at(leftChild).rule;
    swapChildren[0] = leftChild;
    swapChildren[1] = rightChild;
    numSwapChildren = 2;
  }

  auto applySwap = [&]() {
    tree.at(parent).rule = childRule;
    for (int i = 0; i < numSwapChildren; ++i)
      tree.at(swapChildren[i]).rule = parentRule;
  };
  auto undoSwap = [&]() {
    tree.at(parent).rule = parentRule;
    for (int i = 0; i < numSwapChildren; ++i)
      tree.at(swapChildren[i]).rule = childRule;
  };

  // test the swap for logical consistency before scoring it
  applySwap();
  bool swapIsSensible = false;
  try {
    swapIsSensible = ruleIsValid(ctx, tree, parent, childRule.variableIndex);
    if (childRule.variableIndex != parentRule.variableIndex && swapIsSensible)
      swapIsSensible = ruleIsValid(ctx, tree, parent, parentRule.variableIndex);
    // interaction is a WHOLE-subtree, all-variables property the per-variable
    // ruleIsValid checks above cannot see (the swap sibling-strand break): a
    // swap that lifts x2 above x3 co-occurs a forbidden pair with neither
    // swapped variable equal to x3. Score it the -1.0 no-op (pi(T') = 0).
    if (swapIsSensible) swapIsSensible = tree.interactionSubtreeIsValid(parent);
  } catch (...) {
    undoSwap();
    throw;
  }
  undoSwap();

  if (!swapIsSensible) {
    BARTCORE_CENSUS_NOOP("swap", tree, parent);
    return -1.0;
  }

  // as in changeMove, prior terms outside the swapped subtree cancel
  double xLogPi = ctx.treePrior.treeLogProbability(tree, ctx.data, parent);
  rows.choose(tree, parent);
  BranchScore xScore = logLikelihoodForBranch(
    ctx, leaf, tree, parent,
    rowsToScore(ctx, leaf, tree, rows, parent, sigma), y, sigma);

  tree.snapshotSubtree(parent, ctx.scratch.snapshot);
  // as in metropolisJumpToRule, a throw while T' is in place puts T back
  applySwap();
  double yLogPi = 0.0;
  BranchScore yScore{};
  try {
    const index_t* newRows = applyRules<L>(ctx, tree, rows, parent, y);
    yLogPi = ctx.treePrior.treeLogProbability(tree, ctx.data, parent);
    yScore =
      logLikelihoodForBranch(ctx, leaf, tree, parent, newRows, y, sigma);
  } catch (...) {
    tree.restoreSubtree(ctx.scratch.snapshot);
    throw;
  }

  // as in metropolisJumpToRule, the veto gates the existing single exp
  double xLogL, yLogL;
  resolveEmptyLeafVeto(xScore, yScore, &xLogL, &yLogL);
  alpha = std::exp(yLogPi + yLogL - xLogPi - xLogL);
  alpha = alpha > 1.0 ? 1.0 : alpha;

  if (ext_rng_simulateBernoulli(rng, alpha) == 1) {
    rows.keep(ctx.data, tree);
    *stepTaken = true;
    if (changedNode != nullptr) *changedNode = parent;
  } else {
    tree.restoreSubtree(ctx.scratch.snapshot);
  }
  BARTCORE_CENSUS_PROPOSAL("swap", false, *stepTaken, yLogL - xLogL,
                           yLogPi - xLogPi, 0.0);

  return alpha;
}

/// Perturb-move proposal kernel: displace one interior node's ordinal cut by
/// at most ctx.perturbWidth grid positions, keeping its split VARIABLE and the
/// whole tree's shape. The acceptance is changeMove's with the node's own
/// prior factors canceling exactly rather than against a proposal density:
///   alpha = exp( B(T') - B(T) + yLogL - xLogL + logProposalCorrection ),
/// where B is the tree-prior log-probability of the subtree STRICTLY BELOW the
/// node. splitVariableLogProbability reads ancestors only and the rule prior
/// normalizes over the ancestor-constrained interval, both of which an
/// unchanged variable leaves fixed, so changeMove's per-side |Valid|/|SI|
/// machinery collapses to the window ratio alone:
///   W(c) = { j in [lo, hi] : 0 < |j - c| <= w },  |W(c)| = min(hi, c + w) -
///                                                          max(lo, c - w),
///   logProposalCorrection = log|W(c)| - log|W(c')|.
/// The correction is exact and needs no re-enumeration on T': splitInterval
/// and findGoodOrdinalRules both ignore the node's OWN rule and read only
/// ancestors and descendants, neither of which a displacement touches, so
/// [lo, hi] is identical on T and T' and the reverse count is taken on the
/// unmodified tree. Equaling or crossing an ancestor's or a descendant's cut
/// on the same variable is impossible rather than handled, [lo, hi] being set
/// one index inside both. hi == lo leaves an empty window and a no-op. On a
/// weighted column the node's rule prior is w(c) over a sum the move leaves
/// fixed, so the correction gains log w(c') - log w(c).
///
/// Eligible nodes are the interior nodes on an ORDINAL column, and the filter
/// is not an optimization: the selected set must be a tree function a
/// displacement cannot move, or its reciprocal stops canceling between T and
/// T'. For the same reason no width filter may skip a node - a degenerate
/// interval is a no-op INSIDE the kernel. A categorical rule has no cut to
/// displace and is never proposed, so the move is inert on an all-categorical
/// design.
///
/// Three of changeMove's checks drop with the variable held: no mask pool (an
/// ordinal rule allocates no words), no interaction walk (co-occurrence and
/// order are properties of the split VARIABLES), and no stranding check
/// ([lo, hi] strands none). The missing direction rides the displaced rule
/// unchanged - setSplitIndex preserves it - and contributes log 2 to both
/// sides of the prior ratio. [lo, hi] guarantees satisfiability but never
/// occupancy, so a displaced cut can still empty a descendant leaf; the veto
/// resolves that as it does for change.
template <IntegrableLeafModel L, typename ResidT = double>
double perturbMove(const MoveContext& ctx, const L& leaf, ext_rng* rng,
                   Tree& tree, MappedRows& rows, const ResidT* y, double sigma,
                   bool* stepTaken, int32_t* changedNode = nullptr) {
  *stepTaken = false;

  std::vector<int32_t>& eligible(ctx.scratch.nodeScratch);
  eligible.clear();
  tree.fillNotBottom(0, eligible);
  size_t numEligible = 0;
  for (int32_t i : eligible)
    if (!ctx.data.splitsBySubset(
          static_cast<size_t>(tree.at(i).rule.variableIndex)))
      eligible[numEligible++] = i;
  eligible.resize(numEligible);
  if (eligible.empty()) {
    BARTCORE_CENSUS_NOOP("perturb", tree, invalidNode);
    return -1.0;
  }

  size_t nodeNumber =
    ext_rng_simulateUnsignedIntegerUniformInRange(rng, 0, eligible.size());
  int32_t nodeToPerturb = eligible[nodeNumber];
  BARTCORE_CENSUS_SHAPE(tree, nodeToPerturb);

  int32_t variableIndex = tree.at(nodeToPerturb).rule.variableIndex;
  int32_t current = tree.at(nodeToPerturb).rule.splitIndex();
  int32_t lower, upper;
  findGoodOrdinalRules(ctx, tree, nodeToPerturb, variableIndex, &lower, &upper);

  // |W(c)|, the window less the current cut; zero at a degenerate interval
  const int32_t width = ctx.perturbWidth;
  int32_t forwardLow = std::max(lower, current - width);
  int32_t forwardCount = std::min(upper, current + width) - forwardLow;
  if (forwardCount <= 0) {
    BARTCORE_CENSUS_NOOP("perturb", tree, nodeToPerturb);
    return -1.0;
  }

  // one draw over W(c), the current cut skipped by shifting the upper half up
  int32_t target = forwardLow + static_cast<int32_t>(
    ext_rng_simulateIntegerUniformInRange(rng, 0, forwardCount));
  if (target >= current) ++target;

  int32_t reverseCount = std::min(upper, target + width) -
                         std::max(lower, target - width);
  double logProposalCorrection =
    std::log(static_cast<double>(forwardCount)) -
    std::log(static_cast<double>(reverseCount));
  // the window draw is uniform, so on a weighted column the node's own rule
  // prior no longer cancels: its ratio w(c') / w(c) stays
  size_t column = static_cast<size_t>(variableIndex);
  if (ctx.data.cutsWeighted(column))
    logProposalCorrection += std::log(ctx.data.cutWeight(column, target)) -
                             std::log(ctx.data.cutWeight(column, current));

  // the node's own split-variable and rule-prior factors cancel exactly, and an
  // ordinal rule holds no words of the pool
  Rule newRule = tree.at(nodeToPerturb).rule;
  newRule.setSplitIndex(target);
  const double alpha = metropolisJumpToRule(
    ctx, leaf, rng, tree, rows, nodeToPerturb, newRule, tree.maskPoolMark(),
    logProposalCorrection, y, sigma, stepTaken, changedNode, "perturb");
  BARTCORE_CENSUS_PERTURB(nodeToPerturb, current, target, *stepTaken);
  return alpha;
}

/// Rule-Gibbs kernel: replace the split rule at a nog node - an interior node
/// whose two children are both leaves - with a draw from its own full
/// conditional. There is no acceptance test and no reverse count.
///
/// The neighborhood enumerateNogRuleNeighborhood builds is closed: it reads
/// ancestors only, so it is identical from every state in it, its normalizer
/// is the same before and after the draw, and no proposal count survives into
/// an acceptance. The node is drawn uniformly among the eligible nog nodes and
/// that reciprocal cancels too, the set being invariant under the move - the
/// shape is preserved, so fillNoGrand's set does not move; no nog node is an
/// ancestor of another, so no other node's availability moves either; and the
/// drawn rule is ordinal, so the eligibility filter holds.
///
/// The draw runs over every candidate, a rule that leaves neither child
/// empty, and the incumbent is one of them wherever its own variable is still
/// available: the draw IS the node's full conditional restricted to the set,
/// acceptance one. A weight or a mask moves a candidate's weight and never the
/// set, which is why the kernel stays exact under one.
///
/// Three of changeMove's guards drop. No mask pool, an ordinal rule
/// allocating no words. No stranding walk. And no interaction walk: that
/// exists because a redrawn variable can strand a descendant SPLIT, and a nog
/// node has none, so collectAvailableVariables's own interaction test at the
/// node is the whole constraint.
///
/// Eligible nodes are the nog nodes whose own rule is ORDINAL. A categorical
/// rule is a fixed point of this component - the restricted candidate set is
/// still ancestor-determined, so the draw is a Gibbs step on the rule
/// conditional on the rule being ordinal - and the move is inert on an
/// all-categorical design, exactly as perturb is. A leaf model that scores
/// against the leaf-parameter vector is a no-op here that consumes no draw: the
/// monotone leaf's branch score is a constrained joint over the touched leaves
/// given frozen neighbors and NOT the sum of two unconstrained scan entries.
///
/// A node whose cuts the leaf model does not score accurately from sums keeps
/// its rule. It is one of the eligible nodes all the same, and is left alone
/// from every rule it could hold, so the step still leaves the posterior as it
/// is.
///
/// Under the private BARTCORE_RULE_GIBBS_CUT_ONLY build the draw runs over
/// the incumbent variable's cuts alone and the split variable never moves
/// through this kernel; the enumerator's own note carries that variant.
template <IntegrableLeafModel L, typename ResidT = double>
double ruleGibbsMove(const MoveContext& ctx, const L& leaf, ext_rng* rng,
                     Tree& tree, MappedRows& rows, const ResidT* y,
                     double sigma, bool* stepTaken,
                     int32_t* changedNode = nullptr) {
  *stepTaken = false;

  if constexpr (ParamScoringLeafModel<L>) {
    (void)ctx;
    (void)leaf;
    (void)rng;
    (void)tree;
    (void)rows;
    (void)y;
    (void)sigma;
    (void)changedNode;
    BARTCORE_CENSUS_NOOP("rule_gibbs", tree, invalidNode);
    BARTCORE_CENSUS_GIBBS(0, 0, 0, -1);
    return -1.0;
  } else {
    std::vector<int32_t>& eligible(ctx.scratch.nodeScratch);
    eligible.clear();
    tree.fillNoGrand(0, eligible);
    size_t numEligible = 0;
    for (int32_t i : eligible)
      if (!ctx.data.splitsBySubset(
            static_cast<size_t>(tree.at(i).rule.variableIndex)))
        eligible[numEligible++] = i;
    eligible.resize(numEligible);
    if (eligible.empty()) {
      BARTCORE_CENSUS_NOOP("rule_gibbs", tree, invalidNode);
      BARTCORE_CENSUS_GIBBS(0, 0, 0, -1);
      return -1.0;
    }

    size_t nodeNumber =
      ext_rng_simulateUnsignedIntegerUniformInRange(rng, 0, eligible.size());
    int32_t nodeToDraw = eligible[nodeNumber];
    BARTCORE_CENSUS_SHAPE(tree, nodeToDraw);

    std::size_t numScanned = 0;
    rows.choose(tree, nodeToDraw);
    bool anyCandidate = enumerateNogRuleNeighborhood(
      ctx, leaf, tree, nodeToDraw, rows.listLeaves(ctx.data, tree), y, sigma,
      &numScanned);
    const std::vector<NogRuleCandidate>& candidates(ctx.scratch.candidates);
    if (!anyCandidate) {
      // the node's cuts are not scored from sums, or there is no admissible
      // rule at all: a column mask bars every variable the node could split on,
      // the incumbent otherwise being a candidate of its own
      BARTCORE_CENSUS_NOOP("rule_gibbs", tree, nodeToDraw);
      BARTCORE_CENSUS_GIBBS(numEligible, numScanned, candidates.size(), -1);
      return -1.0;
    }

    // one uniform over the candidates' normalized weights, max-shifted
    double largest = -HUGE_VAL;
    for (const NogRuleCandidate& candidate : candidates)
      if (candidate.logWeight > largest) largest = candidate.logWeight;
    double total = 0.0;
    for (const NogRuleCandidate& candidate : candidates)
      total += std::exp(candidate.logWeight - largest);

    double cutoff = ext_rng_simulateContinuousUniform(rng) * total;
    double running = 0.0;
    const NogRuleCandidate* drawn = nullptr;
    for (const NogRuleCandidate& candidate : candidates) {
      drawn = &candidate;  // the last candidate takes any residual slack
      running += std::exp(candidate.logWeight - largest);
      if (running >= cutoff) break;
    }

    Rule newRule;
    newRule.variableIndex = drawn->variableIndex;
    newRule.setSplitIndex(drawn->splitIndex);
    if (drawn->missingDirection >= 0) {
      newRule.setMissingGoesRight(drawn->missingDirection == 1);
    } else if (ctx.data.hasMissing[static_cast<size_t>(
                 drawn->variableIndex)]) {
      // the node routes no missing row, so the two directions carry the same
      // collapsed weight and the direction is drawn from its own conditional:
      // the fair coin the birth and change draws take on the same column
      newRule.setMissingGoesRight(ext_rng_simulateBernoulli(rng, 0.5) == 1);
    }

    tree.at(nodeToDraw).rule = newRule;
    applyRules<L>(ctx, tree, rows, nodeToDraw, y);
    rows.keep(ctx.data, tree);
    *stepTaken = true;
    if (changedNode != nullptr) *changedNode = nodeToDraw;

    BARTCORE_CENSUS_PROPOSAL("rule_gibbs", false, true, std::nan(""),
                             std::nan(""), std::nan(""));
    BARTCORE_CENSUS_GIBBS(numEligible, numScanned, candidates.size(), 0);
    return 1.0;
  }
}

enum class StepType { birth, death, swap, change, perturb, ruleGibbs };

/// True when the move mixture proposes no structure at all: every structural
/// probability is exactly zero, so the trees stand as they are and only the
/// leaf values, the residual scale and the family's latents keep moving. A
/// sweep reads this once per forest and skips metropolisJumpForTree entirely
/// where it holds - the frozen path draws no uniform for the move choice.
inline bool structureIsFrozen(double birthOrDeathProbability,
                              double swapProbability, double changeProbability,
                              double perturbProbability,
                              double ruleGibbsProbability) {
  return birthOrDeathProbability == 0.0 && swapProbability == 0.0 &&
         changeProbability == 0.0 && perturbProbability == 0.0 &&
         ruleGibbsProbability == 0.0;
}

/// When the level-fiber Gibbs step runs on a forest (Forest::levelGibbs).
enum class LevelGibbsMode : std::uint8_t {
  /// Never; no generator draw is taken and the sweep is the shipped one.
  off,
  /// Every sweep, on a constant-leaf forest.
  on,
  /// Every sweep in which the forest's structural mixture is frozen. The
  /// step buys nothing a birth or a change does not already buy, and costs a
  /// draw sequence, so it earns its place exactly where no structure moves.
  automatic
};

/// One forest's move settings: the structural mixture, birth against death,
/// the perturb window and the level-step mode, each the engine's shipped
/// default. A sweep reads them off the forest every time, so an install
/// between sweeps takes effect at the next one. The variance forest takes no
/// level step and ignores the mode.
struct MoveSettings {
  double birthOrDeathProbability = 0.6;
  double swapProbability = 0.0;
  double changeProbability = 0.4;
  double perturbProbability = 0.0;
  /// The perturb window half-width in grid positions, at most the cut cap.
  int32_t perturbWidth = ::bartcore::perturbWidth;
  double ruleGibbsProbability = 0.0;
  double birthProbability = 0.5;
  LevelGibbsMode levelGibbs = LevelGibbsMode::automatic;
};

/// changedNode, when non-null, receives the index of the node below which an
/// ACCEPTED move changed the tree (the birthed/died node, or the changed,
/// swapped or perturbed subtree root); untouched on rejection or no-op, so gate
/// reads on stepTaken.
///
/// The perturb branch tests at birthOrDeath + swap + perturb and the
/// rule_gibbs branch at that sum plus rule_gibbs, with change left as the
/// else, so at a probability of exactly zero each added test IS the test above
/// it in IEEE, fails wherever that one failed, and control reaches changeMove
/// at the same stream position.
template <IntegrableLeafModel L, typename ResidT = double>
double metropolisJumpForTree(const MoveContext& ctx, const L& leaf, ext_rng* rng,
                             Tree& tree, MappedRows& rows, const ResidT* y,
                             double sigma, bool* stepTaken, StepType* stepType,
                             int32_t* changedNode = nullptr) {
  double alpha;
  double u = ext_rng_simulateContinuousUniform(rng);

  if (u < ctx.birthOrDeathProbability) {
    bool birthed;
    alpha = birthOrDeathMove(ctx, leaf, rng, tree, rows, y, sigma, stepTaken,
                             &birthed, changedNode);
    *stepType = birthed ? StepType::birth : StepType::death;
  } else if (u < ctx.birthOrDeathProbability + ctx.swapProbability) {
    alpha = swapMove(ctx, leaf, rng, tree, rows, y, sigma, stepTaken,
                     changedNode);
    *stepType = StepType::swap;
  } else if (u < ctx.birthOrDeathProbability + ctx.swapProbability +
                   ctx.perturbProbability) {
    alpha = perturbMove(ctx, leaf, rng, tree, rows, y, sigma, stepTaken,
                        changedNode);
    *stepType = StepType::perturb;
  } else if (u < ctx.birthOrDeathProbability + ctx.swapProbability +
                   ctx.perturbProbability + ctx.ruleGibbsProbability) {
    alpha =
      ruleGibbsMove(ctx, leaf, rng, tree, rows, y, sigma, stepTaken,
                    changedNode);
    *stepType = StepType::ruleGibbs;
  } else {
    alpha = changeMove(ctx, leaf, rng, tree, rows, y, sigma, stepTaken,
                       changedNode);
    *stepType = StepType::change;
  }

  return alpha;
}

}  // namespace bartcore

#endif  // BARTCORE_MOVES_HPP
