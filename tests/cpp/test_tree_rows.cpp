// Where a tree's rows are (tree_rows.hpp): MappedRows, held after every call to
// the rows a walk down the tree's rules gives each leaf,
// over trees that grow, change a rule and shrink, and over numbers of rows on
// either side of the block a map is searched by.

#include "common.hpp"

#include <algorithm>
#include <memory>
#include <numeric>
#include <string>
#include <unordered_map>

namespace {

/// Two columns cut at many points, one at few and one of five levels, a tenth
/// of its rows missing in the second and the last.
class Table {
public:
  explicit Table(std::size_t numRows)
    : numRows_(numRows), x_(4 * numRows), y(numRows), weights(numRows),
      yInSingle(numRows) {
    for (std::size_t i = 0; i < numRows; ++i) {
      x_[i] = runif01();
      x_[numRows + i] = runif01() < 0.1 ? NA : runif01();
      x_[2 * numRows + i] = std::floor(3.0 * runif01());
      x_[3 * numRows + i] = runif01() < 0.1 ? NA : std::floor(5.0 * runif01());
      y[i] = runif01() - 0.5;
      yInSingle[i] = static_cast<float>(y[i]);
      weights[i] = runif01() < 0.05 ? 0.0 : 0.05 + runif01();
    }
    const ColumnKind kinds[] = {ColumnKind::numeric, ColumnKind::numeric,
                                ColumnKind::numeric, ColumnKind::categorical};
    const std::uint32_t categoryCounts[] = {0, 0, 0, 5};
    built(data.build(x_.data(), numRows, 4, 40, false, kinds, nullptr, 0,
                     categoryCounts));
  }

  Rule drawRule() const {
    Rule rule;
    const std::size_t j = static_cast<std::size_t>(4.0 * runif01());
    rule.variableIndex = static_cast<std::int32_t>(j);
    if (data.splitsBySubset(j))
      rule.setCategoryDirections(1u + static_cast<unsigned>(30.0 * runif01()));
    else
      rule.setSplitIndex(static_cast<std::int32_t>(
        runif01() * static_cast<double>(data.numCuts[j])));
    rule.setMissingGoesRight(runif01() < 0.5);
    return rule;
  }

  std::size_t numRows() const { return numRows_; }

private:
  static constexpr double NA = std::numeric_limits<double>::quiet_NaN();

  std::size_t numRows_;
  std::vector<double> x_;

public:
  std::vector<double> y, weights;
  std::vector<float> yInSingle;
  ColumnStore data;
};

/// The room MappedRows keeps rows in, able to name \p maxNodes nodes.
class Mapped {
public:
  Mapped(std::size_t numRows, std::size_t maxNodes) {
    map_.reset(numRows, 2);
    map_.provideFor(maxNodes);
  }
  MappedRows rows(RowScratch& scratch) { return MappedRows(map_, 1, scratch); }

private:
  LeafMap map_;
};

/// The rows of each leaf below \p node by a walk down the rules, ascending, one
/// leaf after the other.
std::vector<index_t> walked(const Tree& tree, const ColumnStore& data,
                            const std::vector<std::uint8_t>& isUnder,
                            std::int32_t node) {
  std::vector<std::int32_t> leaves;
  tree.fillBottom(node, leaves);
  std::vector<std::vector<index_t>> byNode(tree.nodes.size());
  for (std::size_t i = 0; i < isUnder.size(); ++i)
    if (isUnder[i] != 0)
      byNode[static_cast<std::size_t>(
               tree.findBottomNodeForObservation(data, i))]
        .push_back(static_cast<index_t>(i));
  std::vector<index_t> result;
  for (const std::int32_t leaf : leaves) {
    const std::vector<index_t>& its = byNode[static_cast<std::size_t>(leaf)];
    result.insert(result.end(), its.begin(), its.end());
  }
  return result;
}

/// Drives one tree over its rows and holds the two together.
class Drive {
public:
  Drive(const Table& table, std::size_t maxNodes)
    : table_(table), maxNodes_(maxNodes), room_(table.numRows(), maxNodes),
      scratch_(table.numRows()), rows_(room_.rows(scratch_)) {
    for (std::size_t i = 0; i < table.numRows(); ++i)
      numberOfRow_.push_back(
        static_cast<std::uint64_t>(runif01() * 0x1p53) * 2u + 1u);
    tree_.initialize(table.numRows());
    rows_.reset();
    hold();
  }

  void run(int numSteps) {
    for (int step = 0; step < numSteps; ++step) {
      const double which = runif01();
      const bool taken = runif01() < 0.7;
      if (which < 0.6 && tree_.nodes.size() + 2 <= maxNodes_)
        split(taken);
      else if (which < 0.8)
        merge(taken);
      else
        change(taken);
      hold();
    }
    rows_.place(table_.data, tree_);
    hold();
  }

  void report(const char* kind) const {
    const std::string name = std::string(kind) + ", " +
                             std::to_string(table_.numRows()) + " rows: ";
    const auto expect = [&](bool condition, const char* what) {
      check(condition, (name + what).c_str());
    };
    expect(held_, "each leaf has the rows a walk gives it, whatever was taken");
    expect(listed_, "the rows under a node are listed leaf after leaf");
    expect(parted_, "new rules part them as a walk does, and count them");
    expect(summed_, "leaves are summed where they lie as their lists are");
    expect(weighed_, "the weights of a merged leaf are those of its rows");
    expect(marked_, "a mark names one set of rows, and a node let go has none");
  }

  std::size_t numNodes() const { return tree_.nodes.size(); }
  /// How many branches were summed many rows at a time.
  std::size_t numRouted() const { return numRouted_; }

private:
  std::int32_t drawFrom(const std::vector<std::int32_t>& nodes) const {
    return nodes[static_cast<std::size_t>(runif01() *
                                          static_cast<double>(nodes.size()))];
  }

  const double* drawWeights() const {
    return runif01() < 0.5 ? nullptr : table_.weights.data();
  }

  /// Chooses the rows under \p node and holds their list to a walk.
  void choose(std::int32_t node) {
    isUnder_.assign(table_.numRows(), 0);
    std::vector<std::int32_t> leaves;
    tree_.fillBottom(node, leaves);
    for (std::size_t i = 0; i < isUnder_.size(); ++i) {
      const std::int32_t leaf =
        tree_.findBottomNodeForObservation(table_.data, i);
      isUnder_[i] =
        std::find(leaves.begin(), leaves.end(), leaf) != leaves.end();
    }
    rows_.choose(tree_, node);
    const std::vector<index_t> expected =
      walked(tree_, table_.data, isUnder_, node);
    listed_ &= std::equal(expected.begin(), expected.end(),
                          rows_.listLeaves(table_.data, tree_));
  }

  /// Parts the chosen rows by the rules now below \p node and holds the list
  /// and the counts to a walk.
  const index_t* part(std::int32_t node) {
    const index_t* const list = rows_.split(table_.data, tree_);
    const std::vector<index_t> expected =
      walked(tree_, table_.data, isUnder_, node);
    parted_ &= std::equal(expected.begin(), expected.end(), list) &&
               countsAreThoseOfTheirRows(node);
    return list;
  }

  bool countsAreThoseOfTheirRows(std::int32_t node) const {
    std::vector<std::size_t> counts(tree_.nodes.size(), 0);
    for (std::size_t i = 0; i < isUnder_.size(); ++i)
      if (isUnder_[i] != 0)
        for (std::int32_t at =
               tree_.findBottomNodeForObservation(table_.data, i);
             ; at = tree_.at(at).parent) {
          ++counts[static_cast<std::size_t>(at)];
          if (at == node) break;
        }
    std::vector<std::int32_t> below;
    tree_.fillSubtree(node, below);
    return std::all_of(below.begin(), below.end(), [&](std::int32_t i) {
      return tree_.at(i).numObservations == counts[static_cast<std::size_t>(i)];
    });
  }

  /// Parts the chosen rows among the leaves below \p node, or sums them where
  /// they lie and holds the sums to those of their lists: many rows at a time,
  /// where the processor can and the rules allow, or the two below a split.
  void sumOrPart(std::int32_t node) {
    const double how = runif01();
    const auto sumHeld = [&]<typename Held>(const std::vector<Held>& y) {
      PassWeights<Held> passWeights;
      passWeights.assign(drawWeights(), table_.numRows());
      const HeldWeights<Held> w = passWeights.get();
      if (how < 0.4 && rows_.sumBelow(table_.data, tree_, y.data(), w)) {
        ++numRouted_;
      } else if (how < 0.7 && tree_.childrenAreBottom(node)) {
        rows_.sumChildren(table_.data, tree_, y.data(), w);
      } else {
        part(node);
        return;
      }
      // the sums' own answer comes from a holder that has split nothing, so
      // that keep() is asked to do without
      MappedRows other = room_.rows(otherScratch_);
      other.choose(before_, node);
      Tree twin(tree_);
      twin.sumLeaves(node, other.split(table_.data, twin), y.data(), w);
      std::vector<std::int32_t> leaves;
      tree_.fillBottom(node, leaves);
      for (const std::int32_t leaf : leaves) {
        const Node& scored = tree_.at(leaf);
        const Node& listed = twin.at(leaf);
        summed_ &= scored.numObservations == listed.numObservations &&
                   scored.sumWeights == listed.sumWeights &&
                   scored.sumWeightedResponse == listed.sumWeightedResponse;
      }
      parted_ &= countsAreThoseOfTheirRows(node);
    };
    if (runif01() < 0.5) sumHeld(table_.y);
    else sumHeld(table_.yInSingle);
  }

  void split(bool taken) {
    std::vector<std::int32_t> leaves;
    tree_.fillBottom(0, leaves);
    const std::int32_t node = drawFrom(leaves);
    choose(node);
    before_ = tree_;
    tree_.splitLeaf(node, table_.drawRule());
    sumOrPart(node);
    if (taken)
      rows_.keep(table_.data, tree_);
    else
      tree_.unsplitLeaf(node);
  }

  void change(bool taken) {
    std::vector<std::int32_t> interior;
    tree_.fillNotBottom(0, interior);
    if (interior.empty()) return;
    const std::int32_t node = drawFrom(interior);
    choose(node);
    before_ = tree_;
    Tree::SubtreeSnapshot snapshot;
    tree_.snapshotSubtree(node, snapshot);
    tree_.at(node).rule = table_.drawRule();
    sumOrPart(node);
    if (taken)
      rows_.keep(table_.data, tree_);
    else
      tree_.restoreSubtree(snapshot);
  }

  void merge(bool taken) {
    std::vector<std::int32_t> interior;
    tree_.fillNotBottom(0, interior);
    std::erase_if(interior, [&](std::int32_t i) {
      return !tree_.childrenAreBottom(i);
    });
    if (interior.empty()) return;
    const std::int32_t node = drawFrom(interior);
    choose(node);
    const Node unmerged = tree_.at(node);
    tree_.orphanChildren(node);
    const index_t* const list = part(node);
    const std::size_t count = tree_.at(node).numObservations;
    const std::vector<index_t> its(list, list + count);
    const auto weigh = [&]<typename Held>(const std::vector<Held>& y) {
      PassWeights<Held> passWeights;
      passWeights.assign(table_.weights.data(), table_.numRows());
      const HeldWeights<Held> w = passWeights.get();
      weighed_ &=
        w.unit * rows_.sumOfWeights(w.values) ==
        sumRows(y.data(), OneList{its.data(), count},
                w.template as<LeafSum::weightAndResponse>())
          .weight;
    };
    weigh(table_.y);
    weigh(table_.yInSingle);
    if (taken) {
      rows_.keep(table_.data, tree_);
      tree_.releasePair(unmerged.leftChild);
    } else {
      tree_.at(node) = unmerged;
    }
  }

  /// Holds each node's mark to the rows it had wherever it was seen before.
  void holdMarks() {
    std::vector<std::uint64_t> rowsOfNode(tree_.nodes.size(), 0);
    for (std::size_t i = 0; i < table_.numRows(); ++i)
      for (std::int32_t at =
             tree_.findBottomNodeForObservation(table_.data, i);
           at != invalidNode; at = tree_.at(at).parent)
        rowsOfNode[static_cast<std::size_t>(at)] += numberOfRow_[i];
    std::vector<std::int32_t> live;
    tree_.fillSubtree(0, live);
    std::vector<std::uint8_t> isLive(tree_.nodes.size(), 0);
    for (const std::int32_t node : live) {
      const std::size_t index = static_cast<std::size_t>(node);
      isLive[index] = 1;
      const std::uint64_t mark = tree_.at(node).rowsMark;
      marked_ &= mark != 0 && rowsOfMark_.try_emplace(mark, rowsOfNode[index])
                                  .first->second == rowsOfNode[index];
    }
    for (std::size_t index = 0; index < isLive.size(); ++index)
      marked_ &= isLive[index] != 0 || tree_.nodes[index].rowsMark == 0;
  }

  /// Holds every leaf's rows to a walk.
  void hold() {
    isUnder_.assign(table_.numRows(), 1);
    std::vector<std::int32_t> leaves;
    tree_.fillBottom(0, leaves);
    const std::vector<index_t> expected =
      walked(tree_, table_.data, isUnder_, 0);
    const index_t* next = expected.data();
    for (const std::int32_t leaf : leaves) {
      const OneList its = rows_.rowsOfLeaf(tree_, leaf);
      held_ &= its.n == tree_.at(leaf).numObservations &&
               std::equal(its.rows, its.rows + its.n, next);
      next += tree_.at(leaf).numObservations;
    }
    held_ &= countsAreThoseOfTheirRows(0);
    holdMarks();
  }

  const Table& table_;
  std::size_t maxNodes_;
  Mapped room_;
  RowScratch scratch_, otherScratch_{table_.numRows()};
  MappedRows rows_;
  Tree tree_, before_;
  std::vector<std::uint8_t> isUnder_;
  // a set of rows is known by the sum of its rows' numbers here
  std::vector<std::uint64_t> numberOfRow_;
  std::unordered_map<std::uint64_t, std::uint64_t> rowsOfMark_;
  std::size_t numRouted_ = 0;
  bool held_ = true, listed_ = true, parted_ = true, summed_ = true,
       weighed_ = true, marked_ = true;
};

/// Rows chosen after others were listed are parted as if none had been: what
/// was known of the list before goes with the rows it was of.
void testChosenAfterAListing() {
  const Table table(300);
  Tree tree;
  tree.initialize(table.numRows());
  Mapped room(table.numRows(), 61);
  RowScratch scratch(table.numRows());
  MappedRows rows = room.rows(scratch);
  Rule rule;
  rule.variableIndex = 0;
  rule.setSplitIndex(20);
  tree.splitLeaf(0, rule);
  rows.place(table.data, tree);

  const std::int32_t left = tree.at(0).leftChild, right = left + 1;
  std::vector<std::uint8_t> isOnRight(table.numRows());
  for (std::size_t i = 0; i < isOnRight.size(); ++i)
    isOnRight[i] = tree.findBottomNodeForObservation(table.data, i) == right;
  rows.choose(tree, left);
  rows.listLeaves(table.data, tree);
  rows.choose(tree, right);
  rule.variableIndex = 2;
  rule.setSplitIndex(0);
  tree.splitLeaf(right, rule);
  const index_t* const list = rows.split(table.data, tree);
  const std::vector<index_t> expected =
    walked(tree, table.data, isOnRight, right);
  check(!expected.empty() && expected.size() < table.numRows() &&
          std::equal(expected.begin(), expected.end(), list),
        "a leaf chosen after another was listed is split by its own rows");
}

/// Tree::rowsReachEveryLeaf(), which reads no further than it has to: a leaf
/// that one row alone reaches is found wherever that row lies, and one that no
/// row reaches never is.
void testRowsReachEveryLeaf() {
  bool found = true, missed = true, kept = true;
  for (const std::size_t n : {std::size_t{2}, std::size_t{64}, std::size_t{65},
                              std::size_t{193}, std::size_t{9000}}) {
    for (const std::size_t alone :
         {std::size_t{0}, std::size_t{63}, std::size_t{64}, std::size_t{191},
          std::size_t{192}, n / 2, n - 1}) {
      if (alone >= n) continue;
      std::vector<double> x(2 * n, 0.0);
      x[alone] = 1.0;
      for (std::size_t i = 0; i < n; ++i)
        x[n + i] = static_cast<double>(i % 2);
      ColumnStore data;
      built(data.build(x.data(), n, 2, 10, false, nullptr, nullptr, 0, nullptr));
      Tree tree;
      tree.initialize(n);
      Rule rule;
      rule.variableIndex = 0;
      rule.setSplitIndex(0);
      tree.splitLeaf(0, rule);
      std::vector<std::size_t> counts;
      found &= tree.rowsReachEveryLeaf(data, counts);
      rule.variableIndex = 1;
      tree.splitLeaf(tree.at(0).leftChild + 1, rule);
      missed &= !tree.rowsReachEveryLeaf(data, counts);
      kept &= tree.at(0).numObservations == n;
    }
  }
  check(found, "a leaf that one row reaches is reached, wherever the row lies");
  check(missed, "a leaf that no row reaches is not");
  check(kept, "asking leaves the tree its counts");
}

}  // namespace

void runTreeRowsTests() {
  testRowsReachEveryLeaf();
  const std::uint64_t savedRngState = rngState;
  rngState = 20261227u;
  for (const std::size_t n : {std::size_t{12}, std::size_t{300},
                              std::size_t{2047}, std::size_t{2048},
                              std::size_t{2049}, std::size_t{4500}}) {
    const Table table(n);
    // nodes a byte names, and more than it can
    for (const std::size_t maxNodes : {std::size_t{61}, std::size_t{601}}) {
      Drive mapped(table, maxNodes);
      mapped.run(maxNodes == 61 ? 150 : 700);
      mapped.report(maxNodes == 61 ? "a map of bytes" : "a map of four bytes");
      check(maxNodes == 61 || mapped.numNodes() > 256,
            "the tree outgrows a map of bytes");
      check(maxNodes != 61 ||
              (mapped.numRouted() > 0) == (leafLoops() != nullptr),
            "branches are summed many rows at a time where they can be");
    }
  }
  testChosenAfterAListing();
  rngState = savedRngState;
  printf("ok: where a tree's rows are\n");
}
