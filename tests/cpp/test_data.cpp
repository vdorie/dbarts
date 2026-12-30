// Needs the data and tree layers (cut points route through Tree/Rule), but
// not model/moves/chain/sampler/facade, so a touch there does not force
// this TU to recompile.
#include "assert.hpp"
#include "rowed_tree.hpp"

#include <algorithm>
#include <cstdio>
#include <cstring>
#include <functional>
#include <limits>
#include <string>
#include <vector>

#include <bartcore/data.hpp>
#include <bartcore/tree.hpp>

using namespace bartcore;

static void testColumnStoreCodes() {
  const size_t n = 500, p = 3;
  std::vector<double> x(n * p);
  for (double& v : x) v = runif01();

  ColumnStore store;
  built(store.build(x.data(), n, p, 100));

  // reference: linear scan against uniformly spaced cuts
  for (size_t j = 0; j < p; ++j) {
    const double* column = x.data() + j * n;
    double xMin = column[0], xMax = column[0];
    for (size_t i = 1; i < n; ++i) {
      xMin = std::min(xMin, column[i]);
      xMax = std::max(xMax, column[i]);
    }
    double increment = (xMax - xMin) / 101.0;
    for (size_t i = 0; i < n; ++i) {
      uint32_t k = 0;
      while (k < 100 && column[i] > xMin + (double) (k + 1) * increment) ++k;
      if (store.train.codes[i + j * n] != (xint_t) k) {
        check(false, "column store code mismatch");
        return;
      }
    }
  }
  check(true, "");
  printf("ok: column store codes\n");
}

static void testColumnStoreView() {
  const size_t n = 120, p = 3;
  std::vector<double> x(n * p);
  for (size_t i = 0; i < n; ++i) {
    x[i] = runif01();
    x[i + n] = runif01();
    x[i + 2 * n] = (double) (i % 4);  // categorical codes 0..3
  }
  // rows 0 and 1 carry column 0's extremes; the subset below excludes them,
  // so a store built over only the subset would bin that column differently
  x[0] = 0.0;
  x[1] = 1.0;

  std::vector<ColumnKind> types = {ColumnKind::numeric, ColumnKind::numeric,
                                   ColumnKind::categorical};
  ColumnStore parent;
  built(parent.build(x.data(), n, p, 25, false, types.data()));

  std::vector<size_t> rows, testRows;
  for (size_t i = 2; i < n; i += 2) rows.push_back(i);
  testRows.push_back(0);  // the extremes land in the test rows
  testRows.push_back(1);
  for (size_t i = 3; i < n; i += 2) testRows.push_back(i);

  ColumnStore view;
  view.buildFromParent(parent, rows.data(), rows.size(), testRows.data(),
                       testRows.size());

  check(view.isView, "a row-subset view records its provenance");
  check(!view.hasRequantizeSource(),
        "a view retains no re-quantize source");
  check(parent.hasRequantizeSource(),
        "a dense-built parent retains one");
  check(view.numObservations == rows.size() &&
        view.numTestObservations == testRows.size() &&
        view.numPredictors == p, "view dimensions");
  check(view.types == parent.types && view.numCuts == parent.numCuts &&
        view.categoryCounts == parent.categoryCounts &&
        view.cutPoints == parent.cutPoints &&
        view.requestedNumCuts == parent.requestedNumCuts,
        "view copies the parent cut grid");

  bool codesMatch = true;
  for (size_t j = 0; j < p && codesMatch; ++j)
    for (size_t i = 0; i < rows.size() && codesMatch; ++i)
      codesMatch =
        view.train.codes[i + j * rows.size()] == parent.train.codes[rows[i] + j * n];
  check(codesMatch, "view gathers subset codes");

  bool testCodesMatch = true;
  for (size_t i = 0; i < testRows.size() && testCodesMatch; ++i)
    for (size_t j = 0; j < p && testCodesMatch; ++j)
      testCodesMatch =
        view.test.codeAt(j, i) == parent.train.codes[testRows[i] + j * n];
  check(testCodesMatch, "view gathers test codes from parent rows");

  // demonstrate the property matters: a store built over the subset's raw
  // values bins column 0 onto a different grid than the view keeps
  std::vector<double> subsetX(rows.size() * p);
  for (size_t j = 0; j < p; ++j)
    for (size_t i = 0; i < rows.size(); ++i)
      subsetX[i + j * rows.size()] = x[rows[i] + j * n];
  ColumnStore rebuilt;
  built(rebuilt.build(subsetX.data(), rows.size(), p, 25, false, types.data()));
  bool anyDiffer = false;
  for (size_t i = 0; i < rows.size() && !anyDiffer; ++i)
    anyDiffer = rebuilt.train.codes[i] != view.train.codes[i];
  check(anyDiffer, "subset-built store bins differently than the view");

  // the asked count rides a view with its column, each column asking for its
  // own here, and a grid set longer than the request since the build comes
  // along at its own length
  const std::uint32_t asked[] = {25, 40, 10};
  ColumnStore uneven;
  built(uneven.build(x.data(), n, p, asked, false, types.data()));
  std::vector<double> longer(60);
  for (size_t k = 0; k < longer.size(); ++k)
    longer[k] = (static_cast<double>(k) + 0.5) / 60.0;
  uneven.setCutPointsForColumn(1, longer.data(), 60, x.data());
  ColumnStore unevenView;
  unevenView.buildFromParent(uneven, rows.data(), rows.size(), testRows.data(),
                             testRows.size());
  check(unevenView.requestedNumCuts == std::vector<std::uint32_t>{25, 40, 10} &&
          unevenView.numCuts == std::vector<std::uint32_t>{25, 60, 0},
        "a view carries each column's asked count beside the count it holds");
  std::vector<size_t> subset = {2, 0, 1};
  ColumnStore unevenSubset;
  unevenSubset.buildFromParent(uneven, rows.data(), rows.size(),
                               testRows.data(), testRows.size(), nullptr, 0,
                               subset.data(), subset.size());
  check(unevenSubset.requestedNumCuts ==
            std::vector<std::uint32_t>{10, 25, 40} &&
          unevenSubset.numCuts == std::vector<std::uint32_t>{0, 25, 60},
        "a column-subset view carries both through the column map");

  // a weighted grid rides a view with its weights, through the map too
  std::vector<double> squares(2 * n);
  for (size_t i = 0; i < n; ++i) {
    squares[i] = x[i];
    squares[i + n] = static_cast<double>((i % 5) * (i % 5));
  }
  ColumnStore weighted, weightedView, weightedSubset;
  built(weighted.build(squares.data(), n, 2, 25));
  weightedView.buildFromParent(weighted, rows.data(), rows.size(),
                               testRows.data(), testRows.size());
  const size_t second[] = {1};
  weightedSubset.buildFromParent(weighted, rows.data(), rows.size(),
                                 testRows.data(), testRows.size(), nullptr, 0,
                                 second, 1);
  check(weighted.cutsWeighted(1) && weightedView.cutMass == weighted.cutMass &&
          weightedSubset.cutMass[0] == weighted.cutMass[1],
        "a view carries a grid's weights, through the column map too");

  printf("ok: column store view\n");
}

// A view may span a subset of the parent's columns; view-local column j binds
// to parent column columns[j]. The absent (all-columns) list must reproduce
// the default view byte-for-byte, and a subset must bin each of its columns
// identically to the mapped parent column, gathering leaf raw through the map.
static void testColumnStoreColumnSubset() {
  // leave the shared draw stream where downstream tests expect it
  uint64_t savedRngState = rngState;
  const size_t n = 120, p = 3;
  std::vector<double> x(n * p);
  for (size_t i = 0; i < n; ++i) {
    x[i] = runif01();
    x[i + n] = runif01();  // the gathered leaf covariate
    x[i + 2 * n] = (double) (i % 4);  // categorical codes 0..3
  }
  x[0] = 0.0;  // column 0 extremes land in the test rows below, so a store
  x[1] = 1.0;  // built over only the training subset would bin it differently

  std::vector<ColumnKind> types = {ColumnKind::numeric, ColumnKind::numeric,
                                   ColumnKind::categorical};
  size_t covariate[] = {1};
  ColumnStore parent;
  built(parent.build(x.data(), n, p, 25, false, types.data(), covariate, 1));

  std::vector<size_t> rows, testRows;
  for (size_t i = 2; i < n; i += 2) rows.push_back(i);
  testRows.push_back(0);
  testRows.push_back(1);
  for (size_t i = 3; i < n; i += 2) testRows.push_back(i);

  // the identity list reproduces the default view byte-for-byte, leaf raw too
  size_t viewCovariate[] = {1};
  std::vector<size_t> allColumns = {0, 1, 2};
  ColumnStore viewDefault, viewFull;
  viewDefault.buildFromParent(parent, rows.data(), rows.size(),
                              testRows.data(), testRows.size(), viewCovariate,
                              1);
  viewFull.buildFromParent(parent, rows.data(), rows.size(), testRows.data(),
                           testRows.size(), viewCovariate, 1,
                           allColumns.data(), allColumns.size());
  check(viewFull.numPredictors == p && viewFull.train.codes == viewDefault.train.codes &&
          viewFull.cutPoints == viewDefault.cutPoints &&
          viewFull.numCuts == viewDefault.numCuts &&
          viewFull.categoryCounts == viewDefault.categoryCounts &&
          viewFull.types == viewDefault.types &&
          viewFull.requestedNumCuts == viewDefault.requestedNumCuts &&
          viewFull.test.codes == viewDefault.test.codes &&
          viewFull.gatheredRawColumns == viewDefault.gatheredRawColumns &&
          viewFull.gatheredRawValues == viewDefault.gatheredRawValues,
        "an all-columns view matches the default view path byte-for-byte");

  // a column subset spans only its columns, each binned identically to the
  // mapped parent column
  std::vector<size_t> subset = {2, 0};
  ColumnStore view;
  view.buildFromParent(parent, rows.data(), rows.size(), testRows.data(),
                       testRows.size(), nullptr, 0, subset.data(),
                       subset.size());
  check(view.numPredictors == subset.size(), "subset view spans its columns");
  bool gridMatches = true;
  for (size_t j = 0; j < subset.size(); ++j)
    gridMatches = gridMatches && view.types[j] == parent.types[subset[j]] &&
      view.numCuts[j] == parent.numCuts[subset[j]] &&
      view.categoryCounts[j] == parent.categoryCounts[subset[j]] &&
      view.cutPoints[j] == parent.cutPoints[subset[j]] &&
      view.requestedNumCuts[j] == parent.requestedNumCuts[subset[j]];
  check(gridMatches, "subset view copies each mapped parent column's cut grid");

  bool codesMatch = true;
  for (size_t j = 0; j < subset.size() && codesMatch; ++j)
    for (size_t i = 0; i < rows.size() && codesMatch; ++i)
      codesMatch =
        view.train.codes[i + j * rows.size()] == parent.codeAt(subset[j], rows[i]);
  for (size_t i = 0; i < testRows.size() && codesMatch; ++i)
    for (size_t j = 0; j < subset.size() && codesMatch; ++j)
      codesMatch = view.test.codeAt(j, i) == parent.codeAt(subset[j], testRows[i]);
  check(codesMatch, "subset view bins its columns identically to the parent");

  // a leaf covariate over a subset gathers through the same map: view-local
  // column 0 here is parent column 1, the covariate the parent owns raw for
  std::vector<size_t> gatherSubset = {1, 0};
  size_t gatherLocal[] = {0};
  ColumnStore gatherView;
  gatherView.buildFromParent(parent, rows.data(), rows.size(), testRows.data(),
                             testRows.size(), gatherLocal, 1,
                             gatherSubset.data(), gatherSubset.size());
  std::vector<double> scratch;
  const double* raw = gatherView.rawColumn(0, scratch);
  bool gatherMatches = gatherView.gatheredRawColumns.size() == 1 &&
    gatherView.gatheredRawColumns[0] == 0;
  for (size_t i = 0; i < rows.size() && gatherMatches; ++i)
    gatherMatches = raw[i] == x[rows[i] + n];
  // the view carries the subset's values and no constants: a leaf over it
  // derives its own from them (testViewLeafDerivesOwnRows)
  check(gatherMatches,
        "subset view gathers a leaf covariate through the column map");

  rngState = savedRngState;
  printf("ok: column store column subset\n");
}

// The engine keeps no predictor matrix: build owns bitwise copies of the
// designated (leaf-covariate) columns so rawColumn serves them after the build
// borrow releases, and buildTest owns the test values for rawTestColumn.
static void testColumnStoreLeafGather() {
  const size_t n = 150, p = 4;
  std::vector<double> x(n * p);
  for (double& v : x) v = runif01();

  size_t gather[] = {1, 3};
  ColumnStore store;
  built(store.build(x.data(), n, p, 100, false, nullptr, gather, 2));

  bool gatheredMatch = store.servesRawColumn(1) && store.servesRawColumn(3);
  std::vector<double> unused;
  const double* c1 = store.rawColumn(1, unused);
  const double* c3 = store.rawColumn(3, unused);
  for (size_t i = 0; i < n; ++i) {
    gatheredMatch &= c1[i] == x[i + 1 * n];
    gatheredMatch &= c3[i] == x[i + 3 * n];
  }
  check(gatheredMatch, "leaf gather owns bitwise copies of designated columns");
  check(!store.servesRawColumn(0) && !store.servesRawColumn(2),
        "undesignated columns own no raw");
  check(c1 != x.data() + n && unused.empty(),
        "gathered raw is owned, not the source borrow");

  // the source going away must not disturb the owned copy
  std::fill(x.begin(), x.end(), -99.0);
  bool survives = true;
  for (size_t i = 0; i < n; ++i) survives &= c3[i] != -99.0;
  check(survives, "gathered raw survives the source borrow releasing");

  // a re-quantize refreshes the gathered copy from the new values
  std::vector<double> newCol1(n);
  for (double& v : newCol1) v = 2.0 + runif01();
  size_t col1 = 1;
  store.setColumns(newCol1.data(), &col1, 1, false);
  bool refreshed = true;
  const double* g = store.rawColumn(1, unused);
  for (size_t i = 0; i < n; ++i) refreshed &= g[i] == newCol1[i];
  check(refreshed, "the gathered copy refreshes on re-quantize");

  // buildTest owns the test values; rawTestColumn serves the owned copy
  const size_t numTest = 20;
  std::vector<double> xTest(numTest * p);
  for (double& v : xTest) v = runif01();
  built(store.buildTest(xTest.data(), numTest));
  const double* t1 = store.rawTestColumn(1, unused);
  bool testOwned = unused.empty();
  for (size_t i = 0; i < numTest && testOwned; ++i)
    testOwned &= t1[i] == xTest[i + 1 * numTest];
  check(testOwned, "buildTest owns test values for rawTestColumn");

  // the storage-aware test accessor reproduces the retired row-major code at
  // every (var, i): codeFor against the owned test value, dense-backed
  bool testCodesMatch = true;
  for (size_t j = 0; j < p && testCodesMatch; ++j)
    for (size_t i = 0; i < numTest && testCodesMatch; ++i)
      testCodesMatch =
        store.test.codeAt(j, i) == store.codeFor(j, xTest[i + j * numTest]);
  check(testCodesMatch, "test.codeAt equals the dense row-major test code");

  printf("ok: column store leaf gather\n");
}

static void testColumnStoreMutation() {
  const size_t n = 200, p = 2;
  std::vector<double> x(n * p);
  for (double& v : x) v = runif01();

  ColumnStore store;
  built(store.build(x.data(), n, p, 100));
  std::vector<xint_t> originalCodes(store.train.codes);
  std::vector<double> originalCuts0(store.cutPoints[0]);

  // column overwrite with cut refresh: column 0 codes untouched, column 1
  // re-quantized against cuts spanning the new range
  std::vector<double> newColumn(n);
  for (double& v : newColumn) v = 2.0 + 3.0 * runif01();
  size_t columnIndex = 1;
  store.setColumns(newColumn.data(), &columnIndex, 1, true);

  bool codesMatch = true;
  for (size_t i = 0; i < n; ++i) {
    // column 0's codes untouched; the store owns codes and never writes the
    // new values back into the caller's matrix (no write-through)
    codesMatch &= store.codeAt(0, i) == originalCodes[i];
    codesMatch &= store.codeAt(1, i) == store.codeFor(1, newColumn[i]);
  }
  check(codesMatch, "setColumns re-quantizes only the target column");
  check(store.cutPoints[1].front() > 2.0 && store.cutPoints[1].back() < 5.0,
        "setColumns recomputes cuts over the new range");
  check(store.cutPoints[0] == originalCuts0, "setColumns leaves other cuts");

  // single-cell overwrite against existing cuts
  xint_t before = store.codeAt(0, 7);
  store.setCell(7, 0, x[8]);
  check(store.codeAt(0, 7) == originalCodes[8], "setCell re-quantizes one cell");
  check(before == originalCodes[7], "");  // silence unused warning

  // whole-matrix replacement without cut refresh: quantized on old cuts, codes
  // owned (the raw source is a call argument, retained nowhere)
  std::vector<double> x2(n * p);
  for (double& v : x2) v = runif01();
  store.setPredictors(x2.data(), false);
  codesMatch = true;
  for (size_t i = 0; i < n; ++i)
    codesMatch &= store.codeAt(0, i) == store.codeFor(0, x2[i]);
  check(codesMatch, "setPredictors re-quantizes against existing cuts");

  printf("ok: column store mutation\n");
}

// codeFor's ordinal arm binary-searches the cuts; it must return the exact code
// the old linear scan did for every relation to the grid, ties and NA included.
// Deterministic inputs and a restored rngState keep the shared stream (and so
// the downstream snapshots) untouched.
static void testCodeForOrdinalBoundaries() {
  uint64_t savedRngState = rngState;
  const size_t n = 40;
  std::vector<double> x(n);
  for (size_t i = 0; i < n; ++i) x[i] = static_cast<double>(i);  // 0..39
  ColumnStore store;
  built(store.build(x.data(), n, 1, 8));  // ordinal, eight uniform cuts

  const std::vector<double>& cuts = store.cutPoints[0];
  const uint32_t numCuts = store.numCuts[0];

  // the pre-lower_bound codeFor transcribed: NA reserved, else the count of
  // cuts strictly below value
  auto oldCodeFor = [&](double value) -> xint_t {
    if (value != value) return naCode;
    uint32_t k = 0;
    while (k < numCuts && value > cuts[k]) ++k;
    return static_cast<xint_t>(k);
  };

  double probes[] = {
    cuts.front() - 1.0,          // below all cuts
    cuts[numCuts / 2],           // equal to an interior cut (tie)
    0.5 * (cuts[0] + cuts[1]),   // strictly between two cuts
    cuts.back() + 1.0,           // above all cuts
    std::nan(""),                // missing
  };
  bool match = true;
  for (double v : probes) match &= store.codeFor(0, v) == oldCodeFor(v);
  check(match, "codeFor ordinal binary search matches the linear scan");
  check(store.codeFor(0, std::nan("")) == naCode, "codeFor keeps the NA code");

  // on a grid of any size, each point, each side of it and both infinities
  bool counted = true;
  const double inf = std::numeric_limits<double>::infinity();
  for (size_t size = 0; size <= 70; ++size) {
    std::vector<double> grid(size);
    for (size_t k = 0; k < size; ++k) grid[k] = static_cast<double>(k);
    counted &= countCutsBelow(grid.data(), size, -inf) == 0 &&
               countCutsBelow(grid.data(), size, inf) == size;
    for (size_t k = 0; k < size; ++k)
      counted &= countCutsBelow(grid.data(), size, grid[k]) == k &&
                 countCutsBelow(grid.data(), size, grid[k] + 0.5) == k + 1;
  }
  check(counted, "countCutsBelow counts the points below a value");

  rngState = savedRngState;
  printf("ok: codeFor ordinal boundaries\n");
}

// setCutPoints shrinking an ordinal grid must not leave a split indexing past
// the new cuts: a rule sending its column's missing values right keeps both
// children occupied after the shrink, so an empty-child collapse alone would
// spare it and flatten would then read past cutPoints[j].
static void testSetCutPointsOrphan() {
  const size_t n = 12;
  std::vector<double> x(n), y(n, 0.0);
  for (size_t i = 0; i < 8; ++i) x[i] = static_cast<double>(i + 1);  // 1..8
  for (size_t i = 8; i < n; ++i) x[i] = std::nan("");

  ColumnStore store;
  built(store.build(x.data(), n, 1, 7, true));  // quantile cuts {1.5, ..., 7.5}
  check(store.hasMissing[0], "column carries missing values");

  RowedTree tree;
  tree.initialize(n);
  Rule rule;  rule.variableIndex = 0;  rule.setSplitIndex(6);
  rule.setMissingGoesRight(true);
  tree.birth(store, 0, rule, y.data(), nullptr);
  check(tree.at(tree.at(0).leftChild).numObservations > 0 &&
        tree.at(tree.at(0).leftChild + 1).numObservations > 0,
        "both children occupied before the shrink");

  // shrink below the split index; missing still routes right, so neither child
  // empties and the empty-child collapse alone would leave the split orphaned
  double newCuts[] = {2.0, 5.0};
  store.setCutPointsForColumn(0, newCuts, 2, x.data());
  check(store.hasMissing[0], "missing survives the re-quantize");

  std::vector<double> params(tree.nodes.size(), 0.0);
  tree.place(store);
  tree.collapse(store, nullptr, params);

  bool inRange = true;
  for (const Node& node : tree.nodes)
    if (!node.isBottom() &&
        store.types[static_cast<size_t>(node.rule.variableIndex)] !=
          ColumnKind::categorical)
      inRange &= node.rule.splitIndex() <
                 static_cast<int32_t>(store.numCuts[static_cast<size_t>(
                   node.rule.variableIndex)]);
  check(inRange, "no split indexes past the shrunken grid");

  printf("ok: setCutPoints orphan\n");
}

// The store keeps the count asked for at build beside the count each column
// holds, and nothing else: a set grid changes the held count alone, and a
// derivation counts from the asked count whatever grid was set before it
// (a refresh among them: testRefreshDerivesAsCreation).
static void testRequestedCutCount() {
  const size_t n = 200, p = 2;
  const std::uint32_t asked = 20;
  // distinct values spread over (0, 1) without drawing from the shared stream
  std::vector<double> x(n * p), replacement(n * p);
  for (size_t i = 0; i < n * p; ++i) {
    double step = 0.6180339887498949 * static_cast<double>(i + 1);
    x[i] = step - std::floor(step);
    step = 0.7548776662466927 * static_cast<double>(i + 1);
    replacement[i] = step - std::floor(step);
  }
  std::vector<double> longer(50);
  for (size_t k = 0; k < longer.size(); ++k)
    longer[k] = (static_cast<double>(k) + 0.5) / 50.0;
  const double shorter[] = {0.25, 0.5, 0.75};

  for (bool useQuantiles : { false, true }) {
    ColumnStore store, twin;
    built(store.build(x.data(), n, p, asked, useQuantiles));
    built(twin.build(x.data(), n, p, asked, useQuantiles));
    std::vector<double> original(store.cutPoints[0]);
    check(store.requestedNumCuts == std::vector<std::uint32_t>{asked, asked},
          "the store records the asked count");

    // set longer then shorter, then the original back
    store.setCutPointsForColumn(0, longer.data(), 50, x.data());
    store.setCutPointsForColumn(0, shorter, 3, x.data());
    check(store.numCuts[0] == 3 && store.requestedNumCuts[0] == asked,
          "a set grid changes the held count and leaves the asked one");
    store.setCutPointsForColumn(0, longer.data(), 50, x.data());
    store.setCutPointsForColumn(0, original.data(), asked, x.data());
    check(store.requestedNumCuts == twin.requestedNumCuts &&
            store.numCuts == twin.numCuts &&
            store.cutPoints == twin.cutPoints &&
            store.train.codes == twin.train.codes,
          "the original grid set back leaves the store as one never changed");

    // set longer, keep it, setData
    store.setCutPointsForColumn(0, longer.data(), 50, x.data());
    check(store.setData(replacement.data(), n) &&
            twin.setData(replacement.data(), n),
          "the stores take the replacement");
    check(store.numCuts[0] == twin.numCuts[0] && store.numCuts[0] == asked,
          "setData derives the asked count over a longer set grid");
    check(store.cutPoints == twin.cutPoints &&
            store.train.codes == twin.train.codes,
          "setData derives the grid of a store that never held the longer one");
    // and set shorter, keep it, setData
    store.setCutPointsForColumn(0, shorter, 3, replacement.data());
    check(store.setData(x.data(), n) && twin.setData(x.data(), n),
          "the stores take the first values back");
    check(store.numCuts[0] == asked && store.cutPoints == twin.cutPoints,
          "setData derives the asked count over a shorter set grid");
  }

  printf("ok: requested cut count\n");
}

static void testQuantileCutPoints() {
  const size_t n = 200;
  // column 0: continuous with more uniques than cuts; column 1: 10 discrete
  // levels, so quantile mode induces exactly 9 midpoint cuts
  std::vector<double> x(n * 2);
  for (size_t i = 0; i < n; ++i) {
    x[i] = runif01();
    x[i + n] = static_cast<double>(i % 10);
  }

  ColumnStore store;
  built(store.build(x.data(), n, 2, 20, true));

  check(store.numCuts[0] == 20, "quantile cuts capped at the asked count");
  check(store.numCuts[1] == 9, "few uniques induce numUnique - 1 cuts");
  bool discreteCutsMatch = true;
  for (std::uint32_t k = 0; k < 9; ++k)
    discreteCutsMatch &= store.cutPoints[1][k] == static_cast<double>(k) + 0.5;
  check(discreteCutsMatch, "discrete quantile cuts are unique-value midpoints");
  bool discreteCodesMatch = true;
  for (size_t i = 0; i < n; ++i)
    discreteCodesMatch &= store.train.codes[i + n] == static_cast<xint_t>(i % 10);
  check(discreteCodesMatch, "discrete quantile codes are value ranks");

  // continuous column: cut k is the midpoint at the center of the k-th of 20
  // equal shares of the n - 1 midpoints
  std::vector<double> sorted(x.begin(), x.begin() + n);
  std::sort(sorted.begin(), sorted.end());
  bool continuousCutsMatch = true;
  for (std::uint32_t k = 0; k < 20; ++k) {
    size_t index = (2 * static_cast<size_t>(k) + 1) * (n - 1) / 40;
    continuousCutsMatch &=
      store.cutPoints[0][k] == 0.5 * (sorted[index] + sorted[index + 1]);
  }
  check(continuousCutsMatch,
        "continuous quantile cuts spread over the sorted uniques");

  // a numeric column passes the precheck whatever its values: its grid is
  // derived from them, shorter where they supply fewer points
  std::vector<double> coarse(n);
  for (size_t i = 0; i < n; ++i) coarse[i] = static_cast<double>(i % 4);
  check(store.cutsWouldRemainValid(1, coarse.data()),
        "coarser column passes the precheck");
  std::vector<double> finer(n);
  for (size_t i = 0; i < n; ++i) finer[i] = static_cast<double>(i % 25);
  check(store.cutsWouldRemainValid(1, finer.data()),
        "finer column passes the precheck");

  printf("ok: quantile cut points\n");
}

// A quantile grid's cuts are spread over all of a column's midpoints, at
// creation and at a refresh, whatever the column's storage.
static void testQuantileGridSpread() {
  uint64_t savedRngState = rngState;
  auto spreadIndex = [](size_t k, size_t numUnique, size_t count) {
    return (2 * k + 1) * (numUnique - 1) / (2 * count);
  };
  // BayesTree's rule, a fixed stride from the bottom: the same grid only where
  // no midpoint is dropped
  auto steppedIndex = [](size_t k, size_t numUnique, size_t count) {
    size_t step = numUnique <= count + 1 ? 1 : numUnique / count;
    return std::min(k * step + step / 2, numUnique - 2);
  };

  bool matches = true, ascends = true, reaches = true, shortGridKept = true;
  bool steppedFallsShort = false;
  for (size_t m : { 1, 7, 20, 100 }) {
    const size_t sizes[] = { 2, m / 2 + 2, m + 1, m + 2, 2 * m - 1, 2 * m,
                             3 * m - 1, 10 * m };
    for (size_t numUnique : sizes) {
      if (numUnique < 2) continue;
      // irregularly spaced distinct values, in shuffled row order
      std::vector<double> sorted(numUnique), x(numUnique);
      double value = -3.0;
      for (double& v : sorted) v = (value += 0.01 + runif01());
      for (size_t i = 0; i < numUnique; ++i)
        x[i] = sorted[(i * 7919) % numUnique];

      ColumnStore store;
      built(store.build(x.data(), numUnique, 1, static_cast<std::uint32_t>(m),
                        true));
      size_t count = std::min(m, numUnique - 1);
      matches &= store.numCuts[0] == count;
      const std::vector<double>& cuts = store.cutPoints[0];
      for (size_t k = 0; k < count; ++k) {
        size_t index = spreadIndex(k, numUnique, count);
        // a midpoint, never an observed value
        matches &= cuts[k] == 0.5 * (sorted[index] + sorted[index + 1]);
        ascends &= k == 0 || cuts[k - 1] < cuts[k];
        if (numUnique <= m + 1)
          shortGridKept &= index == steppedIndex(k, numUnique, count) &&
                           index == k;
      }
      // distinct values beyond either end cut, counted off the grid itself
      size_t bound = (numUnique - 1) / (2 * count) + 1;
      size_t below = static_cast<size_t>(
        std::lower_bound(sorted.begin(), sorted.end(), cuts.front()) -
        sorted.begin());
      size_t above = static_cast<size_t>(
        sorted.end() -
        std::upper_bound(sorted.begin(), sorted.end(), cuts.back()));
      reaches &= below >= 1 && below <= bound && above >= 1 && above <= bound;
      if (numUnique == 2 * m - 1 && m > 1)
        steppedFallsShort |=
          numUnique - 1 - steppedIndex(count - 1, numUnique, count) > bound;
    }
  }
  check(matches, "quantile cuts are the midpoints at evenly spread ranks");
  check(ascends, "quantile cuts strictly ascend");
  check(reaches, "quantile cuts reach both ends of the column");
  check(shortGridKept, "few uniques still take every midpoint");
  check(steppedFallsShort, "the stepped rule leaves the top of a column bare");

  // creation through a view, over a CSC-backed column and as a row subset:
  // one grid. Zero is among the values, so the CSC column carries it
  // implicitly.
  const size_t n = 240;
  auto cycle = [](size_t numLevels, std::vector<double>& column) {
    column.resize(n);
    for (size_t i = 0; i < n; ++i)
      column[i] = static_cast<double>((i * 7) % numLevels);
  };
  auto toCsc = [](const std::vector<double>& column, std::vector<int>& rows,
                  std::vector<double>& values) {
    rows.clear();
    values.clear();
    for (size_t i = 0; i < n; ++i)
      if (column[i] != 0.0) {
        rows.push_back(static_cast<int>(i));
        values.push_back(column[i]);
      }
  };
  auto cscSource = [](const int* pointers, const std::vector<int>& rows,
                      const std::vector<double>& values,
                      const std::int32_t* sources) {
    PredictorSource source;
    source.numRows = n;
    source.numColumns = 1;
    source.cscColumnPointers = pointers;
    source.cscRowIndices = rows.data();
    source.cscValues = values.data();
    source.columnSources = sources;
    return source;
  };
  const std::int32_t cscColumn = ~0;
  std::vector<double> wide;
  std::vector<int> rows;
  std::vector<double> values;
  cycle(60, wide);
  toCsc(wide, rows, values);
  int pointers[2] = { 0, static_cast<int>(rows.size()) };
  ColumnStore dense, viaView, fromCsc, subset;
  built(dense.build(wide.data(), n, 1, 25, true));
  PredictorSource denseView;
  denseView.numRows = n;
  denseView.numColumns = 1;
  denseView.denseValues = wide.data();
  built(viaView.build(denseView, nullptr, 25, true));
  built(fromCsc.build(cscSource(pointers, rows, values, &cscColumn), nullptr,
                      25, true));
  std::vector<size_t> subsetRows;
  for (size_t i = 0; i < n; i += 3) subsetRows.push_back(i);
  subset.buildFromParent(dense, subsetRows.data(), subsetRows.size(), nullptr,
                         0);
  bool storagesAgree = dense.numCuts[0] == 25 && fromCsc.columnIsCscBacked(0);
  for (size_t k = 0; k < 25; ++k)
    storagesAgree &= dense.cutPoints[0][k] ==
                     static_cast<double>(spreadIndex(k, 60, 25)) + 0.5;
  storagesAgree &= viaView.cutPoints == dense.cutPoints &&
                   fromCsc.cutPoints == dense.cutPoints &&
                   subset.cutPoints == dense.cutPoints;
  check(storagesAgree, "one quantile grid whatever the column's storage");

  // a refresh spreads the asked count: 4 cuts onto 50 distinct values, 10
  // onto 60
  bool refreshSpreads = true;
  const size_t fromLevels[2] = { 5, 11 }, ontoLevels[2] = { 50, 60 };
  for (size_t r = 0; r < 2; ++r) {
    std::vector<double> narrow, replacement;
    cycle(fromLevels[r], narrow);
    cycle(ontoLevels[r], replacement);
    toCsc(narrow, rows, values);
    pointers[1] = static_cast<int>(rows.size());
    const size_t held = fromLevels[r] - 1, column = 0;

    // the dense path, the journaled path of a column-subset transaction, and
    // a CSC-backed column refreshed from a dense and from a CSC replacement
    ColumnStore plain, journaled, cscFromDense, cscFromCsc;
    const std::uint32_t asked = static_cast<std::uint32_t>(held);
    for (ColumnStore* s : { &plain, &journaled })
      built(s->build(narrow.data(), n, 1, asked, true));
    for (ColumnStore* s : { &cscFromDense, &cscFromCsc })
      built(s->build(cscSource(pointers, rows, values, &cscColumn), nullptr,
                     asked, true));
    refreshSpreads &= plain.numCuts[0] == held &&
                      cscFromCsc.numCuts[0] == held &&
                      cscFromCsc.columnIsCscBacked(0) &&
                      plain.cutsWouldRemainValid(0, replacement.data());
    plain.setColumns(replacement.data(), &column, 1, true);
    ColumnStore::ColumnCodeRollback rollback;
    journaled.setColumnJournaled(0, replacement.data(), true, n / 4, rollback);
    cscFromDense.mutateCscColumnFromDense(0, replacement.data(), true);
    toCsc(replacement, rows, values);
    cscFromCsc.mutateCscColumnFromCsc(0, rows.data(), values.data(),
                                      rows.size(), 0.0, true);
    for (const ColumnStore* s :
         { &plain, &journaled, &cscFromDense, &cscFromCsc }) {
      refreshSpreads &= s->numCuts[0] == held && s->cutPoints[0].size() == held;
      for (size_t k = 0; k < held && refreshSpreads; ++k)
        refreshSpreads &=
          s->cutPoints[0][k] ==
          static_cast<double>(spreadIndex(k, ontoLevels[r], held)) + 0.5;
      // every row sits where the refreshed grid puts it
      for (size_t i = 0; i < n && refreshSpreads; ++i)
        refreshSpreads &= s->codeAt(0, i) == s->codeFor(0, replacement[i]);
    }
    // 10 held cuts over 59 midpoints: the last leaves 3 values above it
    if (r == 1) refreshSpreads &= plain.cutPoints[0][held - 1] == 56.5;
  }
  check(refreshSpreads, "a quantile refresh spreads the asked count");

  rngState = savedRngState;
  printf("ok: quantile grid spread\n");
}

namespace {

// a single CSC column over the nonzero cells of a dense one, NaN stored
struct OneCscColumn {
  std::vector<int> rows;
  std::vector<double> values;
  int pointers[2] = { 0, 0 };
  std::int32_t marker = ~0;
  PredictorSource source;
  OneCscColumn(const double* column, size_t n) {
    for (size_t i = 0; i < n; ++i)
      if (column[i] != 0.0) {
        rows.push_back(static_cast<int>(i));
        values.push_back(column[i]);
      }
    pointers[1] = static_cast<int>(rows.size());
    source.numRows = n;
    source.numColumns = 1;
    source.cscColumnPointers = pointers;
    source.cscRowIndices = rows.data();
    source.cscValues = values.data();
    source.columnSources = &marker;
  }
};

bool strictlyIncreases(const std::vector<double>& cuts) {
  if (cuts.empty()) return false;
  for (size_t k = 1; k < cuts.size(); ++k)
    if (!(cuts[k] > cuts[k - 1])) return false;
  return true;
}

// the six columns the cut-grid tests share, n rows each: five adjacent
// doubles, a constant, a constant beside missing values, all missing, 0/1
// and distinct values over (0, 1)
enum { narrowColumn, constantColumn, constantMissingColumn, allMissingColumn,
       binaryColumn, ordinaryColumn, numGridColumns };
std::vector<double> gridColumns(size_t n) {
  std::vector<double> x(n * numGridColumns);
  double ulp = std::numeric_limits<double>::epsilon();
  for (size_t i = 0; i < n; ++i) {
    x[i + narrowColumn * n] = 1.0 + ulp * static_cast<double>(i % 5);
    x[i + constantColumn * n] = 3.0;
    x[i + constantMissingColumn * n] = i % 5 == 0 ? std::nan("") : 3.0;
    x[i + allMissingColumn * n] = std::nan("");
    x[i + binaryColumn * n] = static_cast<double>(i % 2);
    double step = 0.6180339887498949 * static_cast<double>(i + 1);
    x[i + ordinaryColumn * n] = step - std::floor(step);
  }
  return x;
}

}  // namespace

// No derivation leaves a grid with equal neighbors, whatever the rule, the
// storage or the path - creation, a whole-data replacement, a refresh - and
// a column whose values supply fewer points than asked holds fewer. The
// 0/1 and the ordinary column's grids are the ones the fill computes with
// nothing dropped; the five adjacent doubles hold a point in each gap, on
// its lower value.
static void testDistinctCutGrids() {
  const size_t n = 200;
  const std::uint32_t asked = 100;
  std::vector<double> x = gridColumns(n);
  std::vector<double> other(n * numGridColumns);
  for (size_t i = 0; i < other.size(); ++i) {
    double step = 0.7548776662466927 * static_cast<double>(i + 1);
    other[i] = step - std::floor(step);
  }
  const std::uint32_t counts[numGridColumns] = { 4, 1, 1, 1, 1, asked };

  for (bool useQuantiles : { false, true }) {
    const char* rule = useQuantiles ? "quantile" : "uniform";
    char line[160];
    ColumnStore created;
    built(created.build(x.data(), n, numGridColumns, asked, useQuantiles));
    bool distinct = true, counted = true;
    for (size_t j = 0; j < numGridColumns; ++j) {
      distinct &= strictlyIncreases(created.cutPoints[j]) &&
                  created.cutPoints[j].size() == created.numCuts[j];
      counted &= created.numCuts[j] == counts[j] &&
                 created.requestedNumCuts[j] == asked;
    }
    snprintf(line, sizeof line, "%s creation: every grid strictly increases",
             rule);
    check(distinct, line);
    snprintf(line, sizeof line,
             "%s creation: 4 points over five adjacent doubles, one over a "
             "single value, none or 0/1, the asked count otherwise", rule);
    check(counted, line);
    bool onLower = created.cutPoints[narrowColumn].size() == 4;
    for (size_t k = 0; k < 4 && onLower; ++k)
      onLower = created.cutPoints[narrowColumn][k] == x[k];
    snprintf(line, sizeof line,
             "%s creation: an adjacent pair's point is its lower value", rule);
    check(onLower && !created.cutsWeighted(narrowColumn), line);
    check(created.cutPoints[constantColumn][0] == 3.0 &&
            created.cutPoints[constantMissingColumn][0] == 3.0 &&
            created.cutPoints[allMissingColumn][0] == 0.0,
          "a constant column's point is its value, an all-missing one's 0");

    // the grids nothing is dropped from, computed here
    const std::vector<double>& ordinary = created.cutPoints[ordinaryColumn];
    const double* values = x.data() + ordinaryColumn * n;
    bool asFilled = true;
    if (useQuantiles) {
      std::vector<double> sorted(values, values + n);
      std::sort(sorted.begin(), sorted.end());
      for (std::uint32_t k = 0; k < asked; ++k) {
        size_t index = (2 * static_cast<size_t>(k) + 1) * (n - 1) / (2 * asked);
        asFilled &= ordinary[k] == 0.5 * (sorted[index] + sorted[index + 1]);
      }
    } else {
      double lo = *std::min_element(values, values + n);
      double hi = *std::max_element(values, values + n);
      double increment = (hi - lo) / static_cast<double>(asked + 1);
      for (std::uint32_t k = 0; k < asked; ++k)
        asFilled &= ordinary[k] == lo + static_cast<double>(k + 1) * increment;
    }
    asFilled &= created.cutPoints[binaryColumn][0] == 0.5 &&
                !created.cutsWeighted(binaryColumn);
    snprintf(line, sizeof line,
             "%s creation: the ordinary and the 0/1 grid are the fill's own",
             rule);
    check(asFilled, line);

    // setData and a refresh onto the same values from a store built on others
    ColumnStore replaced, refreshed;
    built(replaced.build(other.data(), n, numGridColumns, asked, useQuantiles));
    built(refreshed.build(other.data(), n, numGridColumns, asked,
                          useQuantiles));
    check(replaced.setData(x.data(), n), "the store takes the replacement");
    refreshed.setPredictors(
      densePredictorSource(x.data(), n, numGridColumns), true);
    snprintf(line, sizeof line,
             "%s: setData and a refresh derive creation's grids and codes",
             rule);
    check(replaced.cutPoints == created.cutPoints &&
            replaced.numCuts == created.numCuts &&
            replaced.train.codes == created.train.codes &&
            refreshed.cutPoints == created.cutPoints &&
            refreshed.numCuts == created.numCuts &&
            refreshed.train.codes == created.train.codes,
          line);

    // CSC-backed: created, and refreshed from a dense and a CSC replacement
    bool cscAgrees = true;
    for (size_t j = 0; j < numGridColumns; ++j) {
      OneCscColumn column(x.data() + j * n, n);
      OneCscColumn start(other.data() + j * n, n);
      ColumnStore csc, fromDense, fromCsc;
      built(csc.build(column.source, nullptr, asked, useQuantiles));
      built(fromDense.build(start.source, nullptr, asked, useQuantiles));
      built(fromCsc.build(start.source, nullptr, asked, useQuantiles));
      fromDense.mutateCscColumnFromDense(0, x.data() + j * n, true);
      fromCsc.mutateCscColumnFromCsc(0, column.rows.data(),
                                     column.values.data(), column.rows.size(),
                                     0.0, true);
      for (const ColumnStore* store : { &csc, &fromDense, &fromCsc })
        cscAgrees &= store->columnIsCscBacked(0) &&
                     store->cutPoints[0] == created.cutPoints[j] &&
                     store->numCuts[0] == created.numCuts[j];
    }
    snprintf(line, sizeof line,
             "%s: a CSC column's grid is the dense one, created and refreshed",
             rule);
    check(cscAgrees, line);
  }
  printf("ok: no derived cut grid repeats a point\n");
}

// The default rule's one cut per gap, weighted by width: the boundary at
// fewer distinct values than asked, U running from n - 2 to n + 1 at n = 10;
// weights the widths and none where the widths are equal; dense and CSC
// alike; NaN and infinities not counted, -0 and 0 one value; the count asked
// per column; overflowing widths; and four adjacent doubles, whose three
// points sit on the lower values and leave four codes.
static void testDefaultRuleWeightedGaps() {
  const size_t n = 60;
  const std::uint32_t asked = 10;
  char line[160];
  // U distinct values, squares so the widths differ
  for (std::uint32_t numValues = asked - 2; numValues <= asked + 1;
       ++numValues) {
    std::vector<double> x(n);
    for (size_t i = 0; i < n; ++i) {
      double k = static_cast<double>(i % numValues);
      x[i] = k * k;
    }
    ColumnStore store;
    built(store.build(x.data(), n, 1, asked));
    bool perGap = numValues < asked;
    bool shaped = store.numCuts[0] == (perGap ? numValues - 1 : asked) &&
                  store.cutsWeighted(0) == perGap;
    for (std::uint32_t k = 0; perGap && k + 1 < numValues; ++k) {
      double lo = static_cast<double>(k) * k, hi = (k + 1.0) * (k + 1.0);
      shaped &= store.cutPoints[0][k] == 0.5 * (lo + hi) &&
                store.cutWeight(0, static_cast<int32_t>(k)) == hi - lo;
    }
    OneCscColumn column(x.data(), n);
    ColumnStore csc;
    built(csc.build(column.source, nullptr, asked, false));
    snprintf(line, sizeof line,
             "%u values at %u asked: %s, CSC the same", numValues, asked,
             perGap ? "a weighted cut per gap" : "the evenly spaced grid");
    check(shaped && csc.cutPoints[0] == store.cutPoints[0] &&
            csc.cutMass[0] == store.cutMass[0],
          line);
  }

  // equal widths: integers, 0/1, and tenths whose widths differ by rounding
  std::vector<double> even(3 * n);
  for (size_t i = 0; i < n; ++i) {
    even[i] = static_cast<double>(i % 6);
    even[i + n] = static_cast<double>(i % 2);
    even[i + 2 * n] = 0.1 * static_cast<double>(i % 7);
  }
  ColumnStore evenStore;
  built(evenStore.build(even.data(), n, 3, asked));
  check(evenStore.numCuts == std::vector<std::uint32_t>{5, 1, 6} &&
          !evenStore.cutsWeighted(0) && !evenStore.cutsWeighted(1) &&
          !evenStore.cutsWeighted(2),
        "equal widths leave the cuts equally likely");

  // one unequal width, the last: by far ({0, 1, 2, 5}) and by a quarter of
  // the others ({0, 4, 8, 13}); either weighs every gap
  std::vector<double> lastGap(2 * n);
  for (size_t i = 0; i < n; ++i) {
    const double byFar[] = {0.0, 1.0, 2.0, 5.0};
    const double byQuarter[] = {0.0, 4.0, 8.0, 13.0};
    lastGap[i] = byFar[i % 4];
    lastGap[i + n] = byQuarter[i % 4];
  }
  ColumnStore lastGapStore;
  built(lastGapStore.build(lastGap.data(), n, 2, asked));
  check(lastGapStore.numCuts == std::vector<std::uint32_t>{3, 3} &&
          lastGapStore.cutsWeighted(0) && lastGapStore.cutWeight(0, 0) == 1.0 &&
          lastGapStore.cutWeight(0, 1) == 1.0 &&
          lastGapStore.cutWeight(0, 2) == 3.0 && lastGapStore.cutsWeighted(1) &&
          lastGapStore.cutWeight(1, 0) == 4.0 &&
          lastGapStore.cutWeight(1, 1) == 4.0 &&
          lastGapStore.cutWeight(1, 2) == 5.0,
        "a last gap unlike the others, by any margin, weighs every gap");

  // what counts as a value, and the count asked per column
  std::vector<double> odd(2 * n);
  for (size_t i = 0; i < n; ++i) {
    const double cycle[] = {0.0, -0.0, 1.0, 4.0, std::nan(""), HUGE_VAL,
                            -HUGE_VAL};
    odd[i] = cycle[i % 7];
    odd[i + n] = static_cast<double>(i % 5) * (i % 5);
  }
  const std::uint32_t perColumn[] = {4, 5};
  ColumnStore oddStore;
  built(oddStore.build(odd.data(), n, 2, perColumn, false));
  check(oddStore.cutPoints[0] == std::vector<double>{0.5, 2.5} &&
          oddStore.cutWeight(0, 0) == 1.0 && oddStore.cutWeight(0, 1) == 3.0 &&
          oddStore.numCuts[1] == 5 && !oddStore.cutsWeighted(1),
        "NaN and infinities do not count, -0 and 0 are one value, and each "
        "column counts to its own asked count");

  // overflowing widths: the halves weigh the gaps
  const double big = std::numeric_limits<double>::max();
  std::vector<double> wide(n);
  for (size_t i = 0; i < n; ++i)
    wide[i] = i % 3 == 0 ? -big : (i % 3 == 1 ? 0.0 : big / 2.0);
  ColumnStore wideStore;
  built(wideStore.build(wide.data(), n, 1, asked));
  check(wideStore.numCuts[0] == 2 && wideStore.cutsWeighted(0) &&
          wideStore.cutWeight(0, 0) == big / 2.0 &&
          wideStore.cutWeight(0, 1) == big / 4.0 &&
          std::isfinite(wideStore.cutIntervalMass(0, 0, 1)) &&
          wideStore.cutPoints[0][0] == -big / 2.0,
        "overflowing widths weigh the gaps by their halves");

  // four adjacent doubles: three points, on the lower values, four codes
  double ulp = std::numeric_limits<double>::epsilon();
  std::vector<double> narrow(n);
  for (size_t i = 0; i < n; ++i)
    narrow[i] = 1.0 + ulp * static_cast<double>(i % 4);
  for (bool useQuantiles : { false, true }) {
    ColumnStore narrowStore;
    built(narrowStore.build(narrow.data(), n, 1, asked, useQuantiles));
    bool fourCodes = true;
    for (size_t i = 0; i < n; ++i)
      fourCodes &= narrowStore.codeAt(0, i) == static_cast<xint_t>(i % 4);
    check(narrowStore.cutPoints[0] ==
              std::vector<double>{narrow[0], narrow[1], narrow[2]} &&
            !narrowStore.cutsWeighted(0) && fourCodes,
          useQuantiles ? "quantile rule: four adjacent doubles take three "
                         "points on the lower values and four codes"
                       : "uniform rule: four adjacent doubles take three "
                         "points on the lower values and four codes");
  }
  printf("ok: default rule weighs one cut per gap\n");
}

// A refresh derives the grid a creation would for the values: the count the
// column held - shorter, longer, or set by hand - does not enter, the
// precheck passes any numeric column, and a column refreshed onto a single
// value holds one point.
static void testRefreshDerivesAsCreation() {
  const size_t n = 200, p = 2;
  const std::uint32_t asked = 20;
  std::vector<double> x(n * p), replacement(n * p), few(n * p), one(n * p, 2.5);
  for (size_t i = 0; i < n * p; ++i) {
    double step = 0.6180339887498949 * static_cast<double>(i + 1);
    x[i] = step - std::floor(step);
    step = 0.7548776662466927 * static_cast<double>(i + 1);
    replacement[i] = step - std::floor(step);
    few[i] = static_cast<double>((i % 6) * (i % 6));  // widths 1, 3, ..., 9
  }
  std::vector<double> longer(50);
  for (size_t k = 0; k < longer.size(); ++k)
    longer[k] = (static_cast<double>(k) + 0.5) / 50.0;
  const double shorter[] = {0.25, 0.5, 0.75};
  const size_t column = 1;

  for (bool useQuantiles : { false, true }) {
    ColumnStore onMany, onFew, onOne;
    built(onMany.build(replacement.data(), n, p, asked, useQuantiles));
    built(onFew.build(few.data(), n, p, asked, useQuantiles));
    built(onOne.build(one.data(), n, p, asked, useQuantiles));
    check(onMany.numCuts[1] == asked && onOne.numCuts[1] == 1 &&
            onFew.numCuts[1] == 5u && !onMany.cutsWeighted(1) &&
            onFew.cutsWeighted(1) == !useQuantiles,
          "creation: the asked count, one point over one value, and five "
          "over six values, weighted under the uniform rule");

    // from a grid set longer and shorter than the asked count
    for (std::uint32_t held : { 50u, 3u }) {
      const double* set = held == 50u ? longer.data() : shorter;
      ColumnStore refreshed;
      built(refreshed.build(x.data(), n, p, asked, useQuantiles));
      refreshed.setCutPointsForColumn(1, set, held, x.data());
      check(refreshed.numCuts[1] == held &&
              refreshed.cutsWouldRemainValid(1, replacement.data() + n),
            "a set grid is held and any numeric column passes the precheck");
      refreshed.setColumns(replacement.data() + n, &column, 1, true);
      check(refreshed.numCuts[1] == asked &&
              refreshed.requestedNumCuts[1] == asked &&
              refreshed.cutPoints[1] == onMany.cutPoints[1],
            "a refresh over a set grid derives creation's grid");
    }
    // from one point to many, from many to few and to one, and back
    ColumnStore store;
    built(store.build(one.data(), n, p, asked, useQuantiles));
    store.setColumns(replacement.data() + n, &column, 1, true);
    check(store.cutPoints[1] == onMany.cutPoints[1] &&
            store.numCuts[1] == asked,
          "a refresh from one point derives creation's grid");
    store.setColumns(few.data() + n, &column, 1, true);
    check(store.cutPoints[1] == onFew.cutPoints[1] &&
            store.numCuts[1] == onFew.numCuts[1] &&
            store.cutMass[1] == onFew.cutMass[1],
          "a refresh onto six values derives creation's grid and weights");
    // without the refresh the grid and its weights are kept
    store.setColumns(replacement.data() + n, &column, 1, false);
    check(store.cutPoints[1] == onFew.cutPoints[1] &&
            store.cutMass[1] == onFew.cutMass[1],
          "an update that does not refresh keeps the grid and its weights");
    ColumnStore replaced;
    built(replaced.build(replacement.data(), n, p, asked, useQuantiles));
    check(replaced.setData(few.data(), n) &&
            replaced.cutPoints[1] == onFew.cutPoints[1] &&
            replaced.cutMass[1] == onFew.cutMass[1],
          "setData derives creation's grid and weights");
    store.setColumns(one.data() + n, &column, 1, true);
    check(store.cutPoints[1] == std::vector<double>{2.5} &&
            store.numCuts[1] == 1 && !store.cutsWeighted(1),
          "a refresh onto a single value leaves one point, unweighted");
    store.setColumns(replacement.data() + n, &column, 1, true);
    bool sameCodes = true;
    for (size_t i = 0; i < n; ++i)
      sameCodes &= store.codeAt(1, i) == onMany.codeAt(1, i);
    check(store.cutPoints[1] == onMany.cutPoints[1] && sameCodes &&
            !store.cutsWeighted(1),
          "and back onto many values, grid and codes are creation's");
    // without the refresh the grid is kept
    store.setColumns(few.data() + n, &column, 1, false);
    check(store.cutPoints[1] == onMany.cutPoints[1],
          "an update that does not refresh keeps the grid");

    // a CSC-backed column, set long, refreshed from CSC entries
    OneCscColumn start(x.data(), n), next(replacement.data(), n);
    ColumnStore sparse, sparseTwin;
    built(sparse.build(start.source, nullptr, asked, useQuantiles));
    built(sparseTwin.build(next.source, nullptr, asked, useQuantiles));
    sparse.setCutPointsForColumn(0, longer.data(), 50, nullptr);
    check(sparse.columnIsCscBacked(0) && sparse.numCuts[0] == 50 &&
            sparse.cutsWouldRemainValidCsc(0, next.values.data(),
                                           next.values.size(), 0.0),
          "a CSC column holds a set grid and passes the precheck");
    sparse.mutateCscColumnFromCsc(0, next.rows.data(), next.values.data(),
                                  next.rows.size(), 0.0, true);
    check(sparse.numCuts[0] == asked &&
            sparse.cutPoints[0] == sparseTwin.cutPoints[0],
          "a CSC refresh over a set grid derives creation's grid");
  }
  printf("ok: a refresh derives the grid a creation would\n");
}

// The two rules that move a tree's splits onto a replaced grid, and the form
// of each that merges nothing and can be put back.
static void testSplitPlacement() {
  check(Tree::rescaledSplitIndex(0, 7, 7) == 0 &&
          Tree::rescaledSplitIndex(3, 7, 7) == 3 &&
          Tree::rescaledSplitIndex(6, 7, 7) == 6 &&
          Tree::rescaledSplitIndex(65532, 65533, 65533) == 65532,
        "an unchanged count leaves every position");
  check(Tree::rescaledSplitIndex(0, 1, 20) == 10 &&
          Tree::rescaledSplitIndex(19, 20, 5) == 4 &&
          Tree::rescaledSplitIndex(0, 20, 5) == 0 &&
          Tree::rescaledSplitIndex(5, 7, 3) == 2 &&
          Tree::rescaledSplitIndex(3, 7, 3) == 1 &&
          Tree::rescaledSplitIndex(1, 7, 3) == 0,
        "a changed count rescales to the center of the position's share");
  bool ordered = true;
  for (int32_t i = 1; i < 100; ++i)
    for (size_t m : { size_t(1), size_t(7), size_t(100), size_t(250) })
      ordered &= Tree::rescaledSplitIndex(i - 1, 100, m) <=
                   Tree::rescaledSplitIndex(i, 100, m) &&
                 Tree::rescaledSplitIndex(i, 100, m) < static_cast<int32_t>(m);
  check(ordered, "rescaling keeps order and stays on the grid");

  // quantile grids over 1..8 give cuts {1.5, ..., 7.5}: a root at index 5,
  // its left child at 3, that child's left child at 1
  const size_t n = 8;
  std::vector<double> x(n), y(n, 0.0);
  for (size_t i = 0; i < n; ++i) x[i] = static_cast<double>(i + 1);
  auto grow = [&](ColumnStore& store, RowedTree& tree) {
    built(store.build(x.data(), n, 1, 7, true));
    tree.initialize(n);
    Rule rule;
    rule.variableIndex = 0;
    rule.setSplitIndex(5);
    tree.birth(store, 0, rule, y.data(), nullptr);
    rule.setSplitIndex(3);
    tree.birth(store, tree.at(0).leftChild, rule, y.data(), nullptr);
    rule.setSplitIndex(1);
    tree.birth(store, tree.at(tree.at(0).leftChild).leftChild, rule, y.data(),
               nullptr);
  };
  auto positions = [](const Tree& tree) {
    std::vector<int32_t> out;
    for (int32_t i = 0; !tree.at(i).isBottom(); i = tree.at(i).leftChild)
      out.push_back(tree.at(i).rule.splitIndex());
    return out;
  };
  auto noneOutside = [](const Tree& tree, const ColumnStore& store) {
    for (int32_t i = 0; !tree.at(i).isBottom(); i = tree.at(i).leftChild)
      if (tree.splitIsOutsideInterval(store, i)) return false;
    return true;
  };
  // four values give 3 cuts {1.5, 2.5, 3.5}, three give 2 cuts {1.5, 2.5}
  std::vector<double> four(n), three(n);
  for (size_t i = 0; i < n; ++i) {
    four[i] = static_cast<double>(i % 4 + 1);
    three[i] = static_cast<double>(i % 3 + 1);
  }

  for (SplitPlacement placement :
       { SplitPlacement::byPosition, SplitPlacement::byValue }) {
    bool byPosition = placement == SplitPlacement::byPosition;
    const char* label = byPosition ? "by position" : "by value";
    char line[160];
    ColumnStore store;
    RowedTree tree;
    grow(store, tree);
    std::vector<std::vector<double>> oldCuts(store.cutPoints);
    std::vector<Tree::SplitUndo> undo;

    // a column with no old grid is left alone
    std::vector<std::vector<double>> none(1);
    check(tree.tryMapOldCutPointsOntoNew(store, none, placement, undo) &&
            undo.empty() && positions(tree) == std::vector<int32_t>{5, 3, 1},
          "a column handed no old grid keeps its splits");

    // onto 3 cuts: positions 5, 3, 1 of 7 rescale to 2, 1, 0; by value the
    // cuts 6.5, 4.5, 2.5 go to 3.5 (2), then inside [0, 2) to 2.5 (1), then
    // inside [0, 1) to 1.5 (0)
    check(store.setData(four.data(), n), "the store takes four values");
    bool held = tree.tryMapOldCutPointsOntoNew(store, oldCuts, placement, undo);
    snprintf(line, sizeof line,
             "%s: three splits move onto a grid of three points, recorded",
             label);
    check(held && positions(tree) == std::vector<int32_t>{2, 1, 0} &&
            undo.size() == 3 && noneOutside(tree, store),
          line);
    for (size_t k = undo.size(); k-- > 0;)
      undo[k].tree->at(undo[k].nodeIndex).rule.setSplitIndex(
        undo[k].splitIndex);
    undo.clear();
    snprintf(line, sizeof line, "%s: the record puts every position back",
             label);
    check(positions(tree) == std::vector<int32_t>{5, 3, 1}, line);

    // onto 2 cuts the third split has no position left: the form that
    // merges nothing fails, the other merges it
    check(store.setData(three.data(), n), "the store takes three values");
    held = tree.tryMapOldCutPointsOntoNew(store, oldCuts, placement, undo);
    snprintf(line, sizeof line,
             "%s: an emptied interval fails the move that merges nothing",
             label);
    check(!held && undo.size() == 2, line);
    for (size_t k = undo.size(); k-- > 0;)
      undo[k].tree->at(undo[k].nodeIndex).rule.setSplitIndex(
        undo[k].splitIndex);
    check(positions(tree) == std::vector<int32_t>{5, 3, 1},
          "and its record puts the two moved positions back");
    std::vector<double> params(tree.nodes.size(), 0.0);
    tree.mapOldCutPointsOntoNew(store, oldCuts, tree.rowWeights(nullptr),
                                params, 1, placement);
    snprintf(line, sizeof line,
             "%s: the merging move leaves two splits, none outside its "
             "interval or past the grid", label);
    check(positions(tree) == std::vector<int32_t>{1, 0} &&
            noneOutside(tree, store),
          line);
  }

  // where the two rules part: seven cuts onto seven others. By position
  // nothing moves; by value each split follows its threshold
  ColumnStore store;
  RowedTree tree;
  grow(store, tree);
  std::vector<std::vector<double>> oldCuts(store.cutPoints);
  std::vector<double> shifted(n);
  for (size_t i = 0; i < n; ++i) shifted[i] = x[i] + 2.0;
  check(store.setData(shifted.data(), n), "the store takes shifted values");
  std::vector<Tree::SplitUndo> undo;
  check(tree.tryMapOldCutPointsOntoNew(store, oldCuts,
                                       SplitPlacement::byPosition, undo) &&
          undo.empty() && positions(tree) == std::vector<int32_t>{5, 3, 1},
        "by position, an unchanged count moves nothing");
  // new cuts 3.5..9.5: 6.5 is index 3, 4.5 index 1, 2.5 clamps to index 0
  check(tree.tryMapOldCutPointsOntoNew(store, oldCuts, SplitPlacement::byValue,
                                       undo) &&
          positions(tree) == std::vector<int32_t>{3, 1, 0} && undo.size() == 3,
        "by value, each split takes the point nearest its threshold");
  printf("ok: split placement by position and by value\n");
}

static void testMapOldCutPointsOntoNew() {
  // quantile grids over 1..8 give cuts {1.5, ..., 7.5}; hand-check the remap
  const size_t n = 8;
  std::vector<double> x(n), y(n, 0.0);
  for (size_t i = 0; i < n; ++i) x[i] = static_cast<double>(i + 1);

  ColumnStore store;
  built(store.build(x.data(), n, 1, 7, true));
  std::vector<std::vector<double>> oldCuts(store.cutPoints);

  // root splits at index 3 (cut 4.5), its left child at index 1 (cut 2.5)
  RowedTree tree;
  tree.initialize(n);
  Rule rootRule;  rootRule.variableIndex = 0;  rootRule.setSplitIndex(3);
  tree.birth(store, 0, rootRule, y.data(), nullptr);
  Rule leftRule;  leftRule.variableIndex = 0;  leftRule.setSplitIndex(1);
  tree.birth(store, tree.at(0).leftChild, leftRule, y.data(), nullptr);
  int32_t leftChild = tree.at(0).leftChild;

  // new values 2..16 by twos: cuts {3, 5, ..., 15}; 4.5 is nearest 5 (index
  // 1), and 2.5 clamps into the left child's shrunken interval [0, 1)
  std::vector<double> x2(n);
  for (size_t i = 0; i < n; ++i) x2[i] = 2.0 * static_cast<double>(i + 1);
  check(store.setData(x2.data(), n), "the store takes the replacement");

  std::vector<double> params(tree.nodes.size(), 0.0);
  tree.mapOldCutPointsOntoNew(store, oldCuts, WeightHeld{tree}, params);
  check(tree.at(0).rule.splitIndex() == 1, "root split remaps to nearest cut");
  check(tree.at(leftChild).rule.splitIndex() == 0,
        "child split clamps into the ancestor-constrained interval");

  // shift the grid entirely above the old cuts: the root clamps to index 0,
  // leaving the left child no interval, so it collapses with plain-mean param
  std::vector<double> x3(n);
  for (size_t i = 0; i < n; ++i) x3[i] = 20.0 + 2.0 * static_cast<double>(i);
  oldCuts = store.cutPoints;
  int32_t oldRootIndex = tree.at(0).rule.splitIndex();
  check(oldRootIndex == 1, "");  // silence unused in release
  check(store.setData(x3.data(), n), "the store takes the replacement");

  params.assign(tree.nodes.size(), 0.0);
  std::vector<int32_t> bottoms;
  tree.fillBottom(leftChild, bottoms);
  for (size_t k = 0; k < bottoms.size(); ++k)
    params[static_cast<size_t>(bottoms[k])] = static_cast<double>(k + 1);
  tree.mapOldCutPointsOntoNew(store, oldCuts, WeightHeld{tree}, params);
  check(tree.at(0).rule.splitIndex() == 0, "root split clamps to the low end");
  check(tree.at(leftChild).isBottom(), "interval-starved subtree collapses");
  checkNear(params[static_cast<size_t>(leftChild)], 1.5, 1e-15,
            "collapsed subtree takes the plain mean of its leaf parameters");

  printf("ok: mapOldCutPointsOntoNew\n");
}

static void testMapOldCutPointsStarvedWeightedMerge() {
  // an interval-starved collapse merges its occupied leaves by effective
  // observation count, not the plain mean: split unevenly so the two leaves
  // carry unequal weight, then starve the subtree and check the merged param
  const size_t n = 8;
  std::vector<double> x(n), y(n, 0.0);
  for (size_t i = 0; i < n; ++i) x[i] = static_cast<double>(i + 1);

  ColumnStore store;
  built(store.build(x.data(), n, 1, 7, true));
  std::vector<std::vector<double>> oldCuts(store.cutPoints);

  RowedTree tree;
  tree.initialize(n);
  Rule rootRule;  rootRule.variableIndex = 0;  rootRule.setSplitIndex(5);
  tree.birth(store, 0, rootRule, y.data(), nullptr);
  Rule leftRule;  leftRule.variableIndex = 0;  leftRule.setSplitIndex(0);
  tree.birth(store, tree.at(0).leftChild, leftRule, y.data(), nullptr);
  int32_t leftChild = tree.at(0).leftChild;

  std::vector<int32_t> bottoms;
  tree.fillBottom(leftChild, bottoms);
  check(bottoms.size() == 2, "starved subtree has two occupied leaves");
  std::vector<double> params(tree.nodes.size(), 0.0);
  double num = 0.0, den = 0.0;
  for (size_t k = 0; k < bottoms.size(); ++k) {
    double p = static_cast<double>(2 * k);
    params[static_cast<size_t>(bottoms[k])] = p;
    double w = tree.at(bottoms[k]).sumWeights;
    num += w * p;
    den += w;
  }
  double weightedMean = num / den;
  double plainMean = (params[static_cast<size_t>(bottoms[0])] +
                      params[static_cast<size_t>(bottoms[1])]) / 2.0;
  check(tree.at(bottoms[0]).sumWeights != tree.at(bottoms[1]).sumWeights,
        "leaves carry unequal weight");
  check(weightedMean != plainMean, "weighted and plain merges differ");

  // shift the grid entirely above the old cuts: the root clamps to index 0,
  // leaving the left child no interval, so its subtree collapses
  std::vector<double> x2(n);
  for (size_t i = 0; i < n; ++i) x2[i] = 20.0 + 2.0 * static_cast<double>(i);
  check(store.setData(x2.data(), n), "the store takes the replacement");

  tree.mapOldCutPointsOntoNew(store, oldCuts, WeightHeld{tree}, params);
  check(tree.at(leftChild).isBottom(), "interval-starved subtree collapses");
  checkNear(params[static_cast<size_t>(leftChild)], weightedMean, 1e-15,
            "collapsed subtree takes the effective-count-weighted mean");

  printf("ok: mapOldCutPointsStarvedWeightedMerge\n");
}

// Where the tree's rows are still where its fits were drawn on, a starved
// subtree merges its leaves by the rows each holds: by their number under unit
// weights, by the sum of their weights otherwise, whatever the node statistics
// say. Two leaves of one and five rows with values 0 and 2.
static void testMapOldCutPointsRowsHeldMerge() {
  const size_t n = 8;
  std::vector<double> x(n), y(n, 0.0), shifted(n);
  for (size_t i = 0; i < n; ++i) {
    x[i] = static_cast<double>(i + 1);
    shifted[i] = 20.0 + 2.0 * static_cast<double>(i);
  }
  // row 1 at weight 4, the rest at a half: 4 against 2.5 where the counts
  // are 1 against 5
  std::vector<double> weights(n, 0.5);
  weights[0] = 4.0;

  auto mergedUnder = [&](const double* rowWeights) {
    ColumnStore store;
    built(store.build(x.data(), n, 1, 7, true));
    std::vector<std::vector<double>> oldCuts(store.cutPoints);
    RowedTree tree;
    tree.initialize(n);
    Rule rootRule;  rootRule.variableIndex = 0;  rootRule.setSplitIndex(5);
    tree.birth(store, 0, rootRule, y.data(), nullptr);
    Rule leftRule;  leftRule.variableIndex = 0;  leftRule.setSplitIndex(0);
    tree.birth(store, tree.at(0).leftChild, leftRule, y.data(), nullptr);
    int32_t leftChild = tree.at(0).leftChild;
    std::vector<int32_t> bottoms;
    tree.fillBottom(leftChild, bottoms);
    check(bottoms.size() == 2 && tree.at(bottoms[0]).numObservations == 1 &&
            tree.at(bottoms[1]).numObservations == 5,
          "the starved subtree's leaves hold one row and five");
    std::vector<double> params(tree.nodes.size(), 0.0);
    params[static_cast<size_t>(bottoms[1])] = 2.0;
    // statistics as a sweep on another partition would have left them
    tree.at(bottoms[0]).sumWeights = 5.0;
    tree.at(bottoms[1]).sumWeights = 1.0;
    check(store.setData(shifted.data(), n), "the store takes the replacement");
    tree.mapOldCutPointsOntoNew(store, oldCuts, tree.rowWeights(rowWeights),
                                params, 1, SplitPlacement::byValue);
    check(tree.at(leftChild).isBottom(), "the starved subtree collapses");
    return params[static_cast<size_t>(leftChild)];
  };

  checkNear(mergedUnder(nullptr), 10.0 / 6.0, 1e-15,
            "a merge by rows held weighs unit-weight leaves by their rows, "
            "not by node statistics");
  checkNear(mergedUnder(weights.data()), 5.0 / 6.5, 1e-15,
            "a merge by rows held weighs leaves by the weights of their "
            "rows, not by their number");

  printf("ok: mapOldCutPointsRowsHeldMerge\n");
}

static void testMissingIngestion() {
  const size_t n = 100;
  double na = std::nan("");
  // column 0: ordinal with NAs; column 1: categorical with NAs; column 2:
  // complete ordinal
  std::vector<double> x(n * 3);
  for (size_t i = 0; i < n; ++i) {
    x[i] = i % 10 == 0 ? na : runif01();
    x[i + n] = i % 7 == 0 ? na : static_cast<double>(i % 4);
    x[i + 2 * n] = runif01();
  }

  ColumnKind types[] = {ColumnKind::numeric, ColumnKind::categorical,
                        ColumnKind::numeric};
  ColumnStore store;
  built(store.build(x.data(), n, 3, 10, false, types));

  check(store.hasMissing[0] == 1 && store.hasMissing[1] == 1 &&
          store.hasMissing[2] == 0,
        "hasMissing marks exactly the columns with NAs");
  check(store.categoryCounts[1] == 4 && store.numCuts[1] == 0,
        "categorical categories are counted over observed values");

  bool codesRight = true;
  for (size_t i = 0; i < n; ++i) {
    codesRight &= (store.train.codes[i] == naCode) == (i % 10 == 0);
    codesRight &=
      (store.train.codes[i + n] == static_cast<xint_t>(naCategory)) == (i % 7 == 0);
  }
  check(codesRight, "missing values take the reserved codes");

  double loObserved = 2.0, hiObserved = -1.0;
  for (size_t i = 0; i < n; ++i) {
    if (i % 10 == 0) continue;
    if (x[i] < loObserved) loObserved = x[i];
    if (x[i] > hiObserved) hiObserved = x[i];
  }
  check(store.cutPoints[0].front() > loObserved &&
          store.cutPoints[0].back() < hiObserved,
        "uniform cuts span the observed range only");

  ColumnStore quantileStore;
  built(quantileStore.build(x.data(), n, 3, 10, true, types));
  check(quantileStore.numCuts[0] == 10 && quantileStore.hasMissing[0] == 1,
        "quantile grids skip NaN and keep the requested count");

  check(store.categoricalValueIsValid(1, na),
        "a missing categorical value is representable");
  printf("ok: missing ingestion\n");
}

// The bridge's dense-container ingestion assembles a transient contiguous
// block from per-column sources - numeric columns copied through, 1-based
// factor codes coerced to zero-based doubles, missing codes to NaN -
// instead of quantizing a retained cbound matrix. A store built from the
// assembled block must match a store built from the cbind reference
// bitwise, codes and cut grid both.
// A column's missing-value flag goes up with the first missing value the
// store is given in it and no write lowers it: a column or whole-matrix
// replacement through the double and the code channels, onto a dense-backed
// and a CSC-backed column, a journaled replacement and its rollback's
// counterpart, a cut-point install, a cell write, and a whole-data
// replacement, each handing the column complete values. A build reads its
// flags from its own data. Deterministic data: draws nothing.
static void testMissingFlagSticky() {
  const size_t n = 60;
  const double na = std::nan("");
  const ColumnKind kinds[2] = {ColumnKind::numeric, ColumnKind::categorical};
  std::vector<double> complete(2 * n), holed;
  std::vector<std::int32_t> levelCodes(n);
  for (size_t i = 0; i < n; ++i) {
    complete[i] = 0.25 * static_cast<double>(i % 13);
    complete[n + i] = static_cast<double>(i % 4);
    levelCodes[i] = static_cast<std::int32_t>(i % 4);
  }
  holed = complete;
  holed[7] = na;
  holed[n + 9] = na;
  auto noneMissing = [&](const ColumnStore& store) {
    for (size_t i = 0; i < store.numObservations; ++i)
      if (store.codeAt(0, i) == naCode ||
          store.codeAt(1, i) == missingCategoryCode(4))
        return false;
    return true;
  };
  auto flagsAre = [](const ColumnStore& store, int first, int second) {
    return store.hasMissing[0] == first && store.hasMissing[1] == second;
  };

  ColumnStore store;
  built(store.build(complete.data(), n, 2, 10, false, kinds));
  check(flagsAre(store, 0, 0), "sticky flag: a complete build raises none");
  const size_t numericColumn = 0, factorColumn = 1;
  store.setColumns(holed.data(), &numericColumn, 1, false);
  check(flagsAre(store, 1, 0), "sticky flag: a first missing value raises its "
                               "column's alone");
  store.setColumns(complete.data(), &numericColumn, 1, false);
  check(flagsAre(store, 1, 0) && noneMissing(store),
        "sticky flag: a complete column replacement keeps it");
  store.setPredictors(holed.data(), false);
  store.setPredictors(complete.data(), true);
  check(flagsAre(store, 1, 1) && noneMissing(store),
        "sticky flag: a complete whole-matrix replacement with a cut refresh "
        "keeps both");

  // the code channel onto the factor, and the journaled write a transaction
  // makes
  ColumnStore coded;
  built(coded.build(holed.data(), n, 2, 10, false, kinds));
  std::int32_t channel = ~0;
  PredictorSource codes;
  codes.numRows = n;
  codes.numColumns = 1;
  codes.denseCodes = levelCodes.data();
  codes.denseChannels = &channel;
  coded.setColumns(codes, &factorColumn, 1, false);
  ColumnStore::ColumnCodeRollback journal;
  coded.setColumnJournaled(0, complete.data(), false, n / 4, journal);
  check(flagsAre(coded, 1, 1) && noneMissing(coded),
        "sticky flag: the code channel and a journaled write keep it");

  // an installed grid re-quantizes the column, and a cell write
  std::vector<double> grid = {0.5, 1.5, 2.5};
  coded.setCutPointsForColumn(0, grid.data(), 3, complete.data());
  coded.setCell(3, 1, 2.0);
  check(flagsAre(coded, 1, 1) && noneMissing(coded),
        "sticky flag: a cut-point install and a cell write keep it");
  ColumnStore cell;
  built(cell.build(complete.data(), n, 2, 10, false, kinds));
  cell.setCell(3, 1, na);
  check(flagsAre(cell, 0, 1), "sticky flag: a missing cell raises it");

  // a whole-data replacement, at another row count: old flags carried, new
  // ones raised
  std::vector<double> shorter(2 * (n - 10));
  for (size_t i = 0; i < n - 10; ++i) {
    shorter[i] = complete[i];
    shorter[n - 10 + i] = complete[n + i];
  }
  ColumnStore replaced;
  built(replaced.build(holed.data(), n, 2, 10, false, kinds));
  replaced.setColumns(complete.data(), &numericColumn, 1, false);
  bool took = replaced.setData(shorter.data(), n - 10);
  check(took && replaced.numObservations == n - 10 &&
          flagsAre(replaced, 1, 1) && noneMissing(replaced),
        "sticky flag: a complete whole-data replacement keeps both");
  ColumnStore raised;
  built(raised.build(complete.data(), n, 2, 10, false, kinds));
  shorter[4] = na;
  check(raised.setData(shorter.data(), n - 10) && flagsAre(raised, 1, 0),
        "sticky flag: a whole-data replacement raises the flag of a column "
        "it first gives a missing value");

  // a CSC-backed column, from stored entries and from a dense column
  std::vector<int> rows;
  std::vector<double> values;
  for (size_t i = 0; i < n; i += 3) {
    rows.push_back(static_cast<int>(i));
    values.push_back(i == 6 ? na : 1.0 + static_cast<double>(i % 5));
  }
  int pointers[2] = {0, static_cast<int>(rows.size())};
  std::int32_t cscSource = ~0;
  PredictorSource stored;
  stored.numRows = n;
  stored.numColumns = 1;
  stored.cscColumnPointers = pointers;
  stored.cscRowIndices = rows.data();
  stored.cscValues = values.data();
  stored.columnSources = &cscSource;
  ColumnStore sparse;
  built(sparse.build(stored, nullptr, 10, false));
  bool sparseRaised = sparse.hasMissing[0] == 1;
  values[2] = 3.0;
  sparse.setPredictors(stored, false);
  bool keptFromCsc = sparse.hasMissing[0] == 1;
  std::vector<double> denseColumn(n, 0.0);
  for (size_t k = 0; k < rows.size(); ++k)
    denseColumn[static_cast<size_t>(rows[k])] = values[k];
  sparse.setPredictors(denseColumn.data(), true);
  bool sparseComplete = true;
  for (size_t i = 0; i < n; ++i)
    sparseComplete = sparseComplete && sparse.codeAt(0, i) != naCode;
  check(sparseRaised && keptFromCsc && sparse.hasMissing[0] == 1 &&
          sparseComplete,
        "sticky flag: a CSC-backed column keeps it from stored entries and "
        "from a dense column");
  printf("ok: a missing-value flag stays raised\n");
}

// A column's hasVaried is up once its training codes have differed: judged on
// the codes, a missing value's among them, by each way of writing them, over
// either storage, and lowered by new data alone. Deterministic data: draws
// nothing.
static void testColumnVariation() {
  using Flags = std::vector<std::uint8_t>;
  const size_t n = 80, first = 0;
  const double na = std::nan("");
  auto filled = [&](double value) { return std::vector<double>(n, value); };
  auto withOne = [&](double value, double other) {
    std::vector<double> column = filled(value);
    column[n - 1] = other;
    return column;
  };

  // one value, one beside a missing one, nothing but missing ones, two values
  const std::vector<double> columns[] = {filled(1.0), withOne(1.0, na),
                                         filled(na), withOne(1.0, 2.0)};
  const Flags varies = {0, 1, 0, 1};
  std::vector<double> x;
  for (const std::vector<double>& column : columns)
    x.insert(x.end(), column.begin(), column.end());
  for (ColumnKind kind : {ColumnKind::numeric, ColumnKind::categorical,
                          ColumnKind::orderedFactor})
    for (std::uint32_t numLevels : {4u, 70u}) {
      const std::vector<ColumnKind> kinds(4, kind);
      const std::vector<std::uint32_t> counts(4, numLevels);
      ColumnStore store;
      built(store.build(x.data(), n, 4, 10, false, kinds.data(), nullptr, 0,
                        counts.data()));
      check(store.hasVaried == varies,
            "variation: a build judges the codes, levels in no row aside");

      // the row that differs left out, and in
      std::vector<size_t> rows(n);
      for (size_t i = 0; i < n; ++i) rows[i] = i;
      ColumnStore without, with;
      without.buildFromParent(store, rows.data(), n - 1, rows.data(), n);
      with.buildFromParent(store, rows.data() + 1, n - 1, rows.data(), n);
      check(without.hasVaried == Flags(4, 0) && with.hasVaried == varies,
            "variation: a view is judged on its own training rows");
    }

  // up at the first write that differs and never down again
  std::vector<double> one = filled(1.0), other = filled(2.0),
                      two = withOne(1.0, 2.0);
  using Write = std::function<void(ColumnStore&, const std::vector<double>&)>;
  const Write writes[] = {
    [&](ColumnStore& s, const std::vector<double>& to) {
      s.setPredictors(to.data(), true);
    },
    [&](ColumnStore& s, const std::vector<double>& to) {
      s.setColumns(to.data(), &first, 1, true);
    },
    [&](ColumnStore& s, const std::vector<double>& to) {
      ColumnStore::ColumnCodeRollback journal;
      s.setColumnJournaled(0, to.data(), true, n / 4, journal);
    }};
  for (const Write& write : writes) {
    ColumnStore store;
    built(store.build(one.data(), n, 1, 10));
    write(store, other);
    const bool down = store.hasVaried[0] == 0;
    write(store, two);
    const bool up = store.hasVaried[0] == 1;
    write(store, one);
    check(down && up && store.hasVaried[0] == 1,
          "variation: a write raises the flag and none lowers it");
    check(store.setData(one.data(), n) && store.hasVaried[0] == 0 &&
            store.setData(two.data(), n) && store.hasVaried[0] == 1,
          "variation: new data are judged afresh");
  }

  // two values under one code vary once a cut parts them
  const double apart = 1.5, above = 5.0;
  ColumnStore store;
  built(store.build(one.data(), n, 1, 10));
  store.setCutPointsForColumn(0, &above, 1, one.data());
  store.setPredictors(two.data(), false);
  store.setCell(3, 0, 2.0);
  check(store.hasVaried[0] == 0, "variation: codes are judged, not values");
  store.setCutPointsForColumn(0, &apart, 1, two.data());
  check(store.hasVaried[0] == 1, "variation: a new cut parts two values");

  ColumnStore cells;
  built(cells.build(one.data(), n, 1, 10));
  cells.setCell(3, 0, 1.0);
  const bool sameCode = cells.hasVaried[0] == 0;
  cells.setCell(3, 0, na);
  check(sameCode && cells.hasVaried[0] == 1,
        "variation: a cell that differs from the rest raises the flag");
  ColumnStore row;
  built(row.build(one.data(), 1, 1, 10));
  row.setCell(0, 0, 2.0);
  check(row.hasVaried[0] == 0, "variation: one row has one code");

  ColumnStore rowless;
  built(rowless.build(one.data(), 0, 1, 10));
  check(rowless.hasVaried[0] == 0 && rowless.setData(two.data(), n) &&
          rowless.hasVaried[0] == 1,
        "variation: no rows have no two codes, and rows that come are judged");

  // CSC columns, by rank and densified: nothing stored, every row stored at
  // one value, a missing value beside implicit rows, and a factor's stored
  // rows beside the reference level its implicit ones read
  for (double cutoff : {0.0, 1.0}) {
    std::vector<int> rows, pointers = {0, 0};
    std::vector<double> values;
    for (size_t i = 0; i < n; ++i) {
      rows.push_back(static_cast<int>(i));
      values.push_back(3.0);
    }
    pointers.push_back(static_cast<int>(rows.size()));
    for (double value : {na, 1.0, 2.0}) {
      rows.push_back(5);
      values.push_back(value);
      pointers.push_back(static_cast<int>(rows.size()));
    }
    const std::int32_t sources[] = {~0, ~1, ~2, ~3, ~4};
    const ColumnKind kinds[] = {ColumnKind::numeric, ColumnKind::numeric,
                                ColumnKind::numeric, ColumnKind::categorical,
                                ColumnKind::categorical};
    const std::uint32_t counts[] = {0, 0, 0, 4, 4};
    const xint_t references[] = {0, 0, 0, 1, 1};
    PredictorSource view;
    view.numRows = n;
    view.numColumns = 5;
    view.cscColumnPointers = pointers.data();
    view.cscRowIndices = rows.data();
    view.cscValues = values.data();
    view.columnSources = sources;
    view.columnTypes = kinds;
    view.categoryCounts = counts;
    view.referenceCodes = references;
    ColumnStore sparse;
    sparse.sparseDensityCutoff = cutoff;
    built(sparse.build(view, nullptr, 10, false));
    check(sparse.columnIsSparse(2) == (cutoff > 0.0) &&
            sparse.hasVaried == Flags{0, 0, 1, 0, 1},
          "variation: a CSC column's stored and implicit codes are judged");

    // written from a dense column and from a CSC one
    const size_t second = 1, last = 4;
    const std::int32_t fromLast = ~4;
    PredictorSource stored(view);
    stored.numColumns = 1;
    stored.columnSources = &fromLast;
    sparse.setColumns(one.data(), &first, 1, true);
    const bool down = sparse.hasVaried[0] == 0;
    sparse.setColumns(two.data(), &first, 1, true);
    sparse.setColumns(stored, &second, 1, true);
    sparse.setColumns(one.data(), &last, 1, false);
    check(down && sparse.hasVaried == Flags{1, 1, 1, 0, 1},
          "variation: a write to a CSC column raises the flag and none lowers "
          "it");
  }
  printf("ok: whether a column has varied\n");
}

// The levels a factor column has held: judged by a build, a view and new data
// on their own rows, over either storage, and only added to by a write, a cell
// or a record. An ordered factor of one level and missing values counts one
// neighbor of it.
// Deterministic data: draws nothing.
static void testLevelsSeen() {
  const size_t n = 60, first = 0;
  const double na = std::nan("");
  // the levels set for a column of ten or of seventy, by either kind
  auto seen = [](const ColumnStore& store, size_t j) {
    std::vector<std::uint32_t> levels;
    for (std::uint32_t c = 0; c < store.categoryCounts[j]; ++c)
      if (maskTestBit(store.levelsSeen[j].data(), c)) levels.push_back(c);
    return levels;
  };
  using Levels = std::vector<std::uint32_t>;
  auto among = [&](const std::vector<double>& values) {
    std::vector<double> column(n);
    for (size_t i = 0; i < n; ++i) column[i] = values[i % values.size()];
    return column;
  };
  const std::vector<double> x = among({2, 5, na}), wider = among({2, 7}),
                            alone = among({5});
  for (ColumnKind kind : {ColumnKind::categorical, ColumnKind::orderedFactor})
    for (std::uint32_t numLevels : {10u, 70u}) {
      ColumnStore store;
      built(store.build(x.data(), n, 1, 10, false, &kind, nullptr, 0,
                        &numLevels));
      check(seen(store, 0) == Levels{2, 5} && store.hasMissing[0] == 1,
            "levels seen: a build takes its rows', a missing value none");

      const size_t rows[] = {1, 4, 7};
      ColumnStore view;
      view.buildFromParent(store, rows, 3, rows, 3);
      check(seen(view, 0) == Levels{5},
            "levels seen: a view is judged on its own training rows");

      store.setPredictors(wider.data(), false);
      check(seen(store, 0) == Levels{2, 5, 7},
            "levels seen: a whole-matrix write adds its rows'");
      const std::vector<double> nine = among({9});
      store.setColumns(nine.data(), &first, 1, false);
      check(seen(store, 0) == Levels{2, 5, 7, 9},
            "levels seen: a column write adds its rows'");
      ColumnStore::ColumnCodeRollback journal;
      const std::vector<double> mostly = among({9, 9, 9, 9, 9, 9, 9, 9, 9, 1});
      store.setColumnJournaled(0, mostly.data(), false, n / 4, journal);
      store.setCell(3, 0, 0.0);
      store.setCell(3, 0, na);
      check(seen(store, 0) == Levels{0, 1, 2, 5, 7, 9},
            "levels seen: a journaled write and a cell add theirs");

      check(store.setData(wider.data(), n) && seen(store, 0) == Levels{2, 7},
            "levels seen: new data are judged afresh");
      const std::vector<std::vector<std::uint32_t>> record = {{0, 2}};
      DataReplacement replacement;
      replacement.levelsSeen = &record;
      check(store.setData(densePredictorSource(wider.data(), n, 1), replacement) &&
              seen(store, 0) == Levels{0, 2, 7},
            "levels seen: new data keep what is recorded of them");

      // one level, then a missing value beside it, by a whole write and by a
      // cell
      const bool ordered = kind == ColumnKind::orderedFactor;
      ColumnStore lone;
      built(lone.build(alone.data(), n, 1, 10, false, &kind, nullptr, 0,
                       &numLevels));
      const bool one = seen(lone, 0) == Levels{5};
      const std::vector<double> beside = among({5, na});
      lone.setPredictors(beside.data(), false);
      check(one && seen(lone, 0) == (ordered ? Levels{5, 6} : Levels{5}),
            "levels seen: an ordered factor of one level and missing values "
            "has the level above");
      const std::uint32_t top = numLevels - 1;
      const std::vector<double> last = among({static_cast<double>(top)});
      built(lone.build(last.data(), n, 1, 10, false, &kind, nullptr, 0,
                       &numLevels));
      lone.setCell(3, 0, na);
      check(seen(lone, 0) == (ordered ? Levels{top - 1, top} : Levels{top}),
            "levels seen: or the level below, where it is the last");
    }

  const ColumnKind numeric = ColumnKind::numeric;
  ColumnStore plain;
  built(plain.build(x.data(), n, 1, 10, false, &numeric));
  check(plain.levelsSeen[0].empty(), "levels seen: none of a numeric column");

  // a CSC factor column: a stored level beside the reference its implicit rows
  // read, and every row stored
  for (double cutoff : {0.0, 1.0}) {
    std::vector<int> cscRows = {5}, pointers = {0, 1};
    std::vector<double> values = {2.0};
    for (size_t i = 0; i < n; ++i) {
      cscRows.push_back(static_cast<int>(i));
      values.push_back(3.0);
    }
    pointers.push_back(static_cast<int>(cscRows.size()));
    const std::int32_t sources[] = {~0, ~1};
    const ColumnKind kinds[] = {ColumnKind::categorical,
                                ColumnKind::categorical};
    const std::uint32_t counts[] = {4, 4};
    const xint_t references[] = {1, 1};
    PredictorSource source;
    source.numRows = n;
    source.numColumns = 2;
    source.cscColumnPointers = pointers.data();
    source.cscRowIndices = cscRows.data();
    source.cscValues = values.data();
    source.columnSources = sources;
    source.columnTypes = kinds;
    source.categoryCounts = counts;
    source.referenceCodes = references;
    ColumnStore sparse;
    sparse.sparseDensityCutoff = cutoff;
    built(sparse.build(source, nullptr, 10, false));
    check(sparse.columnIsSparse(0) == (cutoff > 0.0) &&
            seen(sparse, 0) == Levels{1, 2} && seen(sparse, 1) == Levels{3},
          "levels seen: a CSC column's stored and implicit codes are judged");
  }
  printf("ok: the levels a factor has held\n");
}

static void testTransientBlockAssembly() {
  const size_t n = 300, p = 3;
  std::vector<double> numeric1(n), numeric2(n);
  std::vector<int> factorCodes(n);  // 1-based, as an R factor holds them
  const int naCode = -2147483647 - 1;  // INT_MIN, R's NA_INTEGER
  for (size_t i = 0; i < n; ++i) {
    numeric1[i] = runif01();
    numeric2[i] = 10.0 * runif01() - 5.0;
    factorCodes[i] = 1 + (int) (i % 4);
  }
  factorCodes[17] = naCode;

  // the cbind reference: what makeCategoricalModelMatrix's retained matrix
  // held - as.double(numeric), as.double(as.integer(factor) - 1)
  std::vector<double> reference(n * p);
  for (size_t i = 0; i < n; ++i) {
    reference[i] = numeric1[i];
    reference[i + n] = factorCodes[i] == naCode
      ? std::numeric_limits<double>::quiet_NaN()
      : (double) (factorCodes[i] - 1);
    reference[i + 2 * n] = numeric2[i];
  }

  // the bridge assembly: per-column copies with the factor coercion
  std::vector<double> assembled(n * p);
  std::memcpy(assembled.data(), numeric1.data(), n * sizeof(double));
  for (size_t i = 0; i < n; ++i)
    assembled[i + n] = factorCodes[i] == naCode
      ? std::numeric_limits<double>::quiet_NaN()
      : (double) (factorCodes[i] - 1);
  std::memcpy(assembled.data() + 2 * n, numeric2.data(),
              n * sizeof(double));

  std::vector<ColumnKind> types = {ColumnKind::numeric,
                                   ColumnKind::categorical,
                                   ColumnKind::numeric};
  ColumnStore fromReference, fromAssembled;
  built(fromReference.build(reference.data(), n, p, 100, false, types.data()));
  built(fromAssembled.build(assembled.data(), n, p, 100, false, types.data()));

  bool assembledMatches = true;
  for (size_t j = 0; j < p; ++j)
    for (size_t i = 0; i < n; ++i)
      assembledMatches &= fromAssembled.codeAt(j, i) == fromReference.codeAt(j, i);
  check(assembledMatches,
        "container-assembled block quantizes to the cbind reference codes");
  check(fromAssembled.cutPoints == fromReference.cutPoints,
        "container-assembled block builds the cbind reference cut grid");
  printf("ok: transient block assembly\n");
}

// The bitwise device on the test side: a mixed dense + CSC test set, built
// against a training cut grid through a mapped test view, bins IDENTICALLY to
// a dense test matrix of the same values. Both storage tiers appear - a rank
// column (nonzero fraction at or below the threshold) and a densified one - so
// the check covers test.codeAt on each, the storage-aware test descent through a
// grown tree, and one recorded test fit (the leaf parameter each row lands on).
static void testSparseTestColumnStore() {
  uint64_t savedRngState = rngState;  // leave the shared draw stream in place
  const size_t nTrain = 400, numTest = 200, p = 4;

  // training is a plain dense ordinal matrix; its cut grid is what the test
  // codes quantize against, shared by identity
  std::vector<double> xTrain(nTrain * p);
  for (double& v : xTrain) v = runif01();
  ColumnStore store;
  built(store.build(xTrain.data(), nTrain, p, 25));

  // test columns: 0 and 3 dense-backed, 1 a rank-tier CSC column (~8% stored),
  // 2 a densified-tier CSC column (~60% stored)
  std::vector<double> dense0(numTest), dense3(numTest);
  for (size_t i = 0; i < numTest; ++i) {
    dense0[i] = runif01();
    dense3[i] = runif01();
  }
  std::vector<int> pointers(3, 0), rows;
  std::vector<double> values;
  const double fractions[] = {0.08, 0.6};
  for (int csc = 0; csc < 2; ++csc) {
    for (size_t i = 0; i < numTest; ++i)
      if (runif01() < fractions[csc]) {
        rows.push_back(static_cast<int>(i));
        values.push_back(0.3 + runif01());
      }
    pointers[static_cast<size_t>(csc) + 1] = static_cast<int>(rows.size());
  }

  // the dense-matrix reference: CSC columns densified with 0.0 in implicit rows
  std::vector<double> denseTest(numTest * p, 0.0);
  for (size_t i = 0; i < numTest; ++i) {
    denseTest[i + 0 * numTest] = dense0[i];
    denseTest[i + 3 * numTest] = dense3[i];
  }
  for (int csc = 0; csc < 2; ++csc)
    for (int k = pointers[static_cast<size_t>(csc)];
         k < pointers[static_cast<size_t>(csc) + 1]; ++k)
      denseTest[static_cast<size_t>(rows[static_cast<size_t>(k)]) +
                static_cast<size_t>(csc + 1) * numTest] =
        values[static_cast<size_t>(k)];

  // grow a tree over the training grid, splitting on a dense-backed column and
  // both CSC-backed columns so the descent visits every test storage kind
  std::vector<index_t> indices(nTrain);
  std::vector<double> yTrain(nTrain, 0.0);
  RowedTree tree;
  tree.initialize(nTrain);
  Rule root;  root.variableIndex = 0;  root.setSplitIndex(12);
  tree.birth(store, 0, root, yTrain.data(), nullptr);
  Rule left;  left.variableIndex = 1;  left.setSplitIndex(5);
  tree.birth(store, tree.at(0).leftChild, left, yTrain.data(), nullptr);
  Rule right;  right.variableIndex = 2;  right.setSplitIndex(5);
  tree.birth(store, tree.at(0).leftChild + 1, right, yTrain.data(), nullptr);

  std::vector<double> params(tree.nodes.size());
  for (size_t node = 0; node < params.size(); ++node)
    params[node] = static_cast<double>(node) + 0.5;

  // dense test first: snapshot its codes, leaf indices, and recorded fits
  built(store.buildTest(denseTest.data(), numTest));
  std::vector<xint_t> denseCodes(p * numTest);
  for (size_t j = 0; j < p; ++j)
    for (size_t i = 0; i < numTest; ++i)
      denseCodes[j * numTest + i] = store.test.codeAt(j, i);
  const auto route = [&](std::vector<int32_t>& leafOf,
                         std::vector<double>& fits) {
    forEachRowBlock(0, numTest, [&](index_t* rows, size_t count,
                                    index_t* spare) {
      tree.routeRows(store, store.test, rows, count, spare,
                     [&](int32_t leaf, const index_t* inLeaf, size_t m) {
        for (size_t k = 0; k < m; ++k) leafOf[inLeaf[k]] = leaf;
        Add{fits.data()}(ConstantFit{params[static_cast<size_t>(leaf)]},
                         inLeaf, m);
      });
    });
  };
  std::vector<int32_t> denseLeaf(numTest, invalidNode), leaf(denseLeaf);
  std::vector<double> denseFit(numTest, 0.0), fit(denseFit);
  route(denseLeaf, denseFit);
  bool descended = true;
  for (size_t i = 0; i < numTest; ++i) {
    int32_t current = 0;
    while (!tree.at(current).isBottom()) {
      const Rule& rule(tree.at(current).rule);
      const bool right = tree.ruleSendsRight(
        store, rule,
        store.test.codeAt(static_cast<size_t>(rule.variableIndex), i));
      current = tree.at(current).leftChild + (right ? 1 : 0);
    }
    descended &= denseLeaf[i] == current &&
                 denseFit[i] == params[static_cast<size_t>(current)];
  }
  check(descended, "a test row is routed to the leaf its codes lead to");

  // the same values through the mixed build: dense sources 0 and 1 carry test
  // columns 0 and 3, CSC sources 0 and 1 carry columns 1 and 2
  std::vector<double> denseBlock(numTest * 2);
  std::memcpy(denseBlock.data(), dense0.data(), numTest * sizeof(double));
  std::memcpy(denseBlock.data() + numTest, dense3.data(),
              numTest * sizeof(double));
  std::vector<std::int32_t> columnSources = {0, ~0, ~1, 1};
  bartcore::PredictorSource testSource;
  testSource.numRows = numTest;
  testSource.numColumns = p;
  testSource.denseValues = denseBlock.data();
  testSource.cscColumnPointers = pointers.data();
  testSource.cscRowIndices = rows.data();
  testSource.cscValues = values.data();
  testSource.columnSources = columnSources.data();
  built(store.buildTest(testSource));

  check(store.test.columnIsSparse(1) &&
          !store.test.columnIsSparse(0) &&
          !store.test.columnIsSparse(2) &&
          !store.test.columnIsSparse(3),
        "the density threshold splits the test storage tiers");

  bool codesMatch = true;
  for (size_t j = 0; j < p && codesMatch; ++j)
    for (size_t i = 0; i < numTest && codesMatch; ++i)
      codesMatch = store.test.codeAt(j, i) == denseCodes[j * numTest + i];
  check(codesMatch, "mixed test codes match the dense test matrix at every cell");

  bool rawMatches = true;
  std::vector<double> scratch;
  for (size_t j = 0; j < p; ++j) {
    const double* raw = store.rawTestColumn(j, scratch);
    // a dense-backed column is the store's own slice, a CSC-backed one is laid
    // out for the caller
    rawMatches &= (raw == scratch.data()) == store.test.columnIsCscBacked(j);
    for (size_t i = 0; i < numTest; ++i)
      rawMatches &= raw[i] == denseTest[j * numTest + i];
  }
  check(rawMatches, "every test column serves its raw, however it is stored");

  route(leaf, fit);
  check(leaf == denseLeaf,
        "test descent lands on the dense path's leaf every row");
  check(fit == denseFit, "recorded test fits match the dense path every row");

  rngState = savedRngState;
  printf("ok: sparse test column store\n");
}

// The CSC-categorical code contract on the test side: a sparse categorical test
// column's implicit rows carry the reference level's ACTUAL level-order code
// (never a numeric zero), so its zeroCode equals that code and test.codeAt
// reproduces the densified factor at every row. The reference is a middle level
// so its code is not zero.
static void testSparseCategoricalTestColumnStore() {
  uint64_t savedRngState = rngState;
  const size_t nTrain = 300, numTest = 200;
  const std::uint32_t K = 6;
  const xint_t reference = static_cast<xint_t>(K / 2);

  // training plants every level so the categorical count is K
  std::vector<double> xTrain(nTrain);
  for (size_t i = 0; i < nTrain; ++i)
    xTrain[i] = static_cast<double>(i % K);
  ColumnKind type = ColumnKind::categorical;
  ColumnStore store;
  built(store.build(xTrain.data(), nTrain, 1, 100, false, &type));
  check(store.categoryCounts[0] == K && store.numCuts[0] == 0,
        "training counts the categorical levels");

  // test: the reference level is implicit, other levels stored (~10%), so the
  // column lands rank-tier
  std::vector<double> denseTest(numTest);
  std::vector<int> pointers(2, 0), rows;
  std::vector<double> values;
  for (size_t i = 0; i < numTest; ++i) {
    xint_t code = reference;
    if (runif01() < 0.1) {
      code = static_cast<xint_t>(runif01() * static_cast<double>(K - 1));
      if (code >= reference) ++code;  // uniform over the non-reference levels
      rows.push_back(static_cast<int>(i));
      values.push_back(static_cast<double>(code));
    }
    denseTest[i] = static_cast<double>(code);
  }
  pointers[1] = static_cast<int>(rows.size());

  built(store.buildTest(denseTest.data(), numTest));
  std::vector<xint_t> denseCodes(numTest);
  for (size_t i = 0; i < numTest; ++i) denseCodes[i] = store.test.codeAt(0, i);

  std::int32_t source = ~0;
  bartcore::PredictorSource testSource;
  testSource.numRows = numTest;
  testSource.numColumns = 1;
  testSource.cscColumnPointers = pointers.data();
  testSource.cscRowIndices = rows.data();
  testSource.cscValues = values.data();
  testSource.columnSources = &source;
  testSource.referenceCodes = &reference;
  built(store.buildTest(testSource));

  check(store.test.columnIsSparse(0),
        "the sparse categorical test column is rank-tier");
  check(reference != 0, "the reference level's code is not a numeric zero");
  check(store.test.sparseColumn(0).zeroCode == reference,
        "the test zero code carries the reference level's own code");

  bool codesMatch = true;
  for (size_t i = 0; i < numTest && codesMatch; ++i)
    codesMatch = store.test.codeAt(0, i) == denseCodes[i];
  check(codesMatch, "sparse categorical test codes match the densified factor");
  std::vector<double> scratch;
  store.rawTestColumn(0, scratch);
  check(scratch == denseTest, "and read back as the factor's level codes");

  rngState = savedRngState;
  printf("ok: sparse categorical test column store\n");
}

// One predictor view drives every builder, so the collapsed
// ColumnStore::build/buildTest must produce the SAME store from any equivalent
// spelling of a source. Four equivalences over identical values: a dense build
// through an explicit null-map view; a dense build through an identity-MAPPED
// view (which additionally copies and owns its block); a dense TEST build
// through an identity-mapped view (the buildTest/buildTestMixed collapse); and
// an all-negative-map (bare CSC) build against the DENSE-EQUIVALENT build on
// both storage tiers. A categorical column carries a declared level count
// wider than its observed codes throughout, so the declared-K channel rides
// each spelling too.
static void testPredictorViewEquivalence() {
  uint64_t savedRngState = rngState;
  const size_t n = 260, numTest = 90, p = 4;
  const std::uint32_t declaredK = 5;  // the observed codes reach 2

  std::vector<double> x(n * p), xTest(numTest * p);
  for (size_t i = 0; i < n; ++i) {
    x[i] = runif01();
    x[i + n] = 3.0 * runif01() - 1.0;
    x[i + 2 * n] = static_cast<double>(i % 3);
    x[i + 3 * n] = runif01() < 0.3 ? 0.0 : runif01();
  }
  for (size_t i = 0; i < numTest; ++i) {
    xTest[i] = runif01();
    xTest[i + numTest] = 3.0 * runif01() - 1.0;
    xTest[i + 2 * numTest] = static_cast<double>(i % 3);
    xTest[i + 3 * numTest] = runif01();
  }
  const ColumnKind types[p] = { ColumnKind::numeric, ColumnKind::numeric,
                                ColumnKind::categorical, ColumnKind::numeric };
  const std::uint32_t counts[p] = { 0, 0, declaredK, 0 };
  std::vector<std::uint32_t> maxCuts(p, 20);
  std::vector<std::int32_t> identity(p);
  for (size_t j = 0; j < p; ++j) identity[j] = static_cast<std::int32_t>(j);

  auto gridsAgree = [](const ColumnStore& a, const ColumnStore& b) {
    return a.types == b.types && a.numCuts == b.numCuts &&
           a.categoryCounts == b.categoryCounts &&
           a.cutPoints == b.cutPoints &&
           a.requestedNumCuts == b.requestedNumCuts &&
           a.hasMissing == b.hasMissing;
  };
  auto trainCodesAgree = [](const ColumnStore& a, const ColumnStore& b) {
    for (size_t j = 0; j < a.numPredictors; ++j)
      for (size_t i = 0; i < a.numObservations; ++i)
        if (a.codeAt(j, i) != b.codeAt(j, i)) return false;
    return true;
  };
  auto testCodesAgree = [](const ColumnStore& a, const ColumnStore& b) {
    for (size_t j = 0; j < a.numPredictors; ++j)
      for (size_t i = 0; i < a.numTestObservations; ++i)
        if (a.test.codeAt(j, i) != b.test.codeAt(j, i)) return false;
    return true;
  };

  for (bool useQuantiles : { false, true }) {
    ColumnStore dense;
    built(dense.build(x.data(), n, p, maxCuts.data(), useQuantiles, types, nullptr, 0,
                counts));
    check(dense.categoryCounts[2] == declaredK,
          "the declared level count reaches the dense build");

    PredictorSource nullMap;
    nullMap.numRows = n;
    nullMap.numColumns = p;
    nullMap.denseValues = x.data();
    nullMap.columnTypes = types;
    nullMap.categoryCounts = counts;
    ColumnStore viaView;
    built(viaView.build(nullMap, maxCuts.data(), 0, useQuantiles));
    check(gridsAgree(dense, viaView) && trainCodesAgree(dense, viaView) &&
          !viaView.builtFromCsc && viaView.ownedDenseValues.empty(),
          "a null-map view builds the dense store, retaining no raw");

    PredictorSource mapped = nullMap;
    mapped.columnSources = identity.data();
    ColumnStore viaMap;
    built(viaMap.build(mapped, maxCuts.data(), 0, useQuantiles));
    check(gridsAgree(dense, viaMap) && trainCodesAgree(dense, viaMap),
          "an identity-mapped view bins exactly as the dense build");
    // the block holds the three real-valued columns, packed over them, so
    // column 1 sits at its own slot and the categorical column 2 at none
    std::vector<double> unused;
    check(viaMap.ownedDenseValues.size() == n * 3 &&
          viaMap.rawColumn(1, unused) == viaMap.ownedDenseValues.data() + n &&
          viaMap.rawColumn(3, unused) ==
            viaMap.ownedDenseValues.data() + 2 * n &&
          unused.empty(),
          "an identity-mapped build owns its real-valued dense columns");

    built(dense.buildTest(xTest.data(), numTest));
    PredictorSource testMap;
    testMap.numRows = numTest;
    testMap.numColumns = p;
    testMap.denseValues = xTest.data();
    testMap.columnSources = identity.data();
    ColumnStore denseTestViaMap;
    built(denseTestViaMap.build(nullMap, maxCuts.data(), 0, useQuantiles));
    built(denseTestViaMap.buildTest(testMap));
    check(testCodesAgree(dense, denseTestViaMap),
          "an identity-mapped test view bins exactly as the dense test build");
    // every column serves the same raw either way, the categorical one read
    // back from the test codes
    bool rawAgrees = true;
    for (size_t j = 0; j < p; ++j) {
      std::vector<double> viaDense, viaMapped;
      const double* a = dense.rawTestColumn(j, viaDense);
      const double* b = denseTestViaMap.rawTestColumn(j, viaMapped);
      rawAgrees &= viaDense.empty() == (j != 2) &&
        viaMapped.empty() == (j != 2);
      for (size_t i = 0; i < numTest; ++i)
        rawAgrees &= a[i] == xTest[j * numTest + i] && b[i] == a[i];
    }
    check(rawAgrees, "both test spellings serve the same raw");
  }

  // the all-negative map: two CSC columns, one per storage tier, the densified
  // one categorical with a reference level past zero and a declared count
  // wider than its observed codes
  const size_t q = 2;
  const std::uint32_t cscDeclaredK = 7;  // the observed codes reach 4
  const xint_t reference = 2;
  std::vector<double> cscDense(n * q, 0.0);
  std::vector<int> pointers(q + 1, 0), rows;
  std::vector<double> values;
  for (size_t i = 0; i < n; ++i)
    if (runif01() < 0.08) {
      cscDense[i] = 0.5 + runif01();
      rows.push_back(static_cast<int>(i));
      values.push_back(cscDense[i]);
    }
  pointers[1] = static_cast<int>(rows.size());
  for (size_t i = 0; i < n; ++i) {
    xint_t code = reference;
    if (runif01() < 0.6) {
      code = static_cast<xint_t>(runif01() * 4.0);
      if (code >= reference) ++code;  // uniform over the non-reference levels
      rows.push_back(static_cast<int>(i));
      values.push_back(static_cast<double>(code));
    }
    cscDense[i + n] = static_cast<double>(code);
  }
  pointers[2] = static_cast<int>(rows.size());

  const ColumnKind cscTypes[q] = { ColumnKind::numeric,
                                   ColumnKind::categorical };
  const std::uint32_t cscCounts[q] = { 0, cscDeclaredK };
  const xint_t cscReferences[q] = { 0, reference };
  std::vector<std::int32_t> allCsc(q);
  for (size_t j = 0; j < q; ++j) allCsc[j] = ~static_cast<std::int32_t>(j);

  for (bool useQuantiles : { false, true }) {
    PredictorSource cscView;
    cscView.numRows = n;
    cscView.numColumns = q;
    cscView.cscColumnPointers = pointers.data();
    cscView.cscRowIndices = rows.data();
    cscView.cscValues = values.data();
    cscView.columnSources = allCsc.data();
    cscView.columnTypes = cscTypes;
    cscView.categoryCounts = cscCounts;
    cscView.referenceCodes = cscReferences;
    ColumnStore fromCsc;
    built(fromCsc.build(cscView, nullptr, 20, useQuantiles));
    ColumnStore fromDense;
    built(fromDense.build(cscDense.data(), n, q, 20, useQuantiles, cscTypes, nullptr,
                    0, cscCounts));
    check(fromCsc.columnIsSparse(0) && !fromCsc.columnIsSparse(1),
          "the all-negative map splits the two storage tiers");
    check(fromCsc.categoryCounts[1] == cscDeclaredK,
          "the declared level count reaches the CSC-backed categorical column");
    check(gridsAgree(fromDense, fromCsc) && trainCodesAgree(fromDense, fromCsc),
          "an all-negative-map view bins as the dense-equivalent build");
  }

  rngState = savedRngState;
  printf("ok: predictor view builder equivalence\n");
}

// The two readers of a view's raw values, one filling a column for a dense
// consumer and one answering a row at a time, agree cell for cell. A CSC
// column's unstored rows read the reference code where the STORE types the
// column categorical and zero otherwise - so the same source read against an
// all-ordinal store gives zeros where a categorical one gives the reference -
// and a mapped dense column is read from the index the map names, not from its
// own position.
static void testPredictorSourceReaders() {
  const size_t n = 64, p = 4;
  const xint_t reference = 2;

  // three CSC columns: an ordinal one carrying a stored NaN, a categorical one
  // whose reference is past zero, and one with no stored entries at all
  const int pointers[4] = { 0, 3, 5, 5 };
  const int rows[5] = { 3, 7, 10, 0, 5 };
  const double values[5] = { 1.5, std::numeric_limits<double>::quiet_NaN(),
                             2.5, 4.0, 0.0 };
  // two dense columns; predictor 3 names the SECOND, so a materializer keying
  // on j rather than on the map would read the first
  std::vector<double> dense(2 * n);
  for (size_t i = 0; i < n; ++i) {
    dense[i] = -1.0 - static_cast<double>(i);
    dense[i + n] = 0.25 * static_cast<double>(i);
  }
  const std::int32_t sources[p] = { ~0, ~1, ~2, 1 };
  const ColumnKind types[p] = { ColumnKind::numeric, ColumnKind::categorical,
                                ColumnKind::numeric, ColumnKind::numeric };
  const xint_t references[p] = { 0, reference, 0, 0 };

  PredictorSource source;
  source.numRows = n;
  source.numColumns = p;
  source.denseValues = dense.data();
  source.cscColumnPointers = pointers;
  source.cscRowIndices = rows;
  source.cscValues = values;
  source.columnSources = sources;
  source.referenceCodes = references;

  // the stores hold fewer rows than the views, as at a whole-data
  // replacement: a column is sized by the view it is read from
  const size_t numHeld = 16;
  std::vector<double> held(numHeld * p);
  for (size_t i = 0; i < held.size(); ++i) held[i] = static_cast<double>(i % 5);
  ColumnStore store, ordinalStore;
  built(store.build(held.data(), numHeld, p, 20, false, types));
  built(ordinalStore.build(held.data(), numHeld, p, 20, false));
  auto columnsRead = [&](const ColumnStore& into, const PredictorSource& from) {
    std::vector<double> read(n * p), scratch;
    bool sized = true;
    for (size_t j = 0; j < p; ++j) {
      const double* column = into.denseSourceColumn(j, from, j, scratch);
      if (column == scratch.data() && scratch.size() != n) sized = false;
      else std::copy_n(column, n, read.begin() + j * n);
    }
    check(sized, "a column filled for a dense consumer has the view's rows");
    return read;
  };
  std::vector<double> block = columnsRead(store, source);

  bool ordinalHolds = true;
  for (size_t i = 0; i < n; ++i) {
    double expected = i == 3 ? 1.5 : (i == 10 ? 2.5 : 0.0);
    if (i == 7) continue;
    ordinalHolds &= block[i] == expected;
  }
  check(ordinalHolds, "an ordinal CSC column scatters over an implicit zero");
  check(std::isnan(block[7]) && !std::isnan(block[6]),
        "a stored NaN survives materialization and implicit rows stay finite");

  bool categoricalHolds = block[n + 0] == 4.0 && block[n + 5] == 0.0;
  for (size_t i = 1; i < n; ++i)
    if (i != 5) categoricalHolds &= block[n + i] == static_cast<double>(reference);
  check(categoricalHolds,
        "a categorical CSC column's implicit rows read its reference code");

  bool allImplicitHolds = true;
  for (size_t i = 0; i < n; ++i) allImplicitHolds &= block[2 * n + i] == 0.0;
  check(allImplicitHolds, "a CSC column with no stored entries is constant");

  bool denseHolds = true;
  for (size_t i = 0; i < n; ++i)
    denseHolds &= block[3 * n + i] == dense[i + n];
  check(denseHolds,
        "a mapped dense column is read from the index the map names");

  std::vector<double> ordinalBlock = columnsRead(ordinalStore, source);
  bool typeKeyed = true;
  for (size_t i = 0; i < n; ++i)
    if (i != 0 && i != 5) typeKeyed &= ordinalBlock[n + i] == 0.0;
  check(typeKeyed,
        "the implicit rule keys on the store's type, not the declared "
        "reference");

  // the resident reader gives the same answers without the block: every
  // cell agrees, for the mapped dense column and the CSC ones alike, and
  // duplicate stored values are no different (the rank indexes the pattern)
  std::vector<double> duplicated(values, values + 5);
  duplicated[0] = duplicated[2] = 2.5;
  PredictorSource duplicateSource = source;
  duplicateSource.cscValues = duplicated.data();
  std::vector<double> duplicateBlock = columnsRead(store, duplicateSource);
  PredictorSourceColumns columns(source, types);
  PredictorSourceColumns duplicateColumns(duplicateSource, types);
  bool readerHolds = true;
  for (size_t j = 0; j < p; ++j) {
    for (size_t i = 0; i < n; ++i) {
      double expected = block[j * n + i], read = cellOf(columns.column(j), i);
      readerHolds &= std::isnan(expected) ? std::isnan(read) : read == expected;
      double duplicateExpected = duplicateBlock[j * n + i];
      double duplicateRead = cellOf(duplicateColumns.column(j), i);
      readerHolds &= std::isnan(duplicateExpected)
        ? std::isnan(duplicateRead)
        : duplicateRead == duplicateExpected;
    }
  }
  check(readerHolds, "the resident reader answers as the materialized block");

  // an all-ordinal store reads the categorical column's implicit rows as zero
  // here too: one implicit rule, both consumers
  PredictorSourceColumns ordinalColumns(source, nullptr);
  bool readerTypeKeyed = true;
  for (size_t i = 0; i < n; ++i)
    if (i != 0 && i != 5)
      readerTypeKeyed &= cellOf(ordinalColumns.column(1), i) == 0.0;
  check(readerTypeKeyed, "the reader's implicit rule keys on the store's type");

  // the same view with predictor 3 arriving as int32 codes: a CSC column's
  // implicit rows must read the same reference beside a coded dense column as
  // beside a double one - the rule lives in one place, and a typed variant
  // that applied it anywhere else would diverge from the store
  std::vector<std::int32_t> codes(n);
  for (size_t i = 0; i < n; ++i)
    codes[i] = i == 4 ? naDenseCode : static_cast<std::int32_t>(i % 5);
  const std::int32_t codedChannels[p] = { 0, 0, 0, ~0 };
  PredictorSource codedSource = source;
  codedSource.denseCodes = codes.data();
  codedSource.denseChannels = codedChannels;
  std::vector<double> codedBlock = columnsRead(store, codedSource);

  bool implicitHolds = true;
  for (size_t j = 0; j < 3; ++j)
    for (size_t i = 0; i < n; ++i) {
      double expected = block[j * n + i], got = codedBlock[j * n + i];
      implicitHolds &= std::isnan(expected) ? std::isnan(got) : got == expected;
    }
  check(implicitHolds,
        "the CSC columns materialize identically beside a coded one");
  // stated as the VALUE rather than as agreement with the uncoded run, which
  // shares the arm being pinned: the reference itself must reach the implicit
  // rows of a CSC categorical column when a coded column sits beside it
  bool codedReferenceHolds =
    codedBlock[n + 0] == 4.0 && codedBlock[n + 5] == 0.0;
  for (size_t i = 1; i < n; ++i)
    if (i != 5)
      codedReferenceHolds &=
        codedBlock[n + i] == static_cast<double>(reference);
  check(codedReferenceHolds,
        "a CSC categorical column's implicit rows read its reference code "
        "beside a coded column");
  bool codedHolds = std::isnan(codedBlock[3 * n + 4]);
  for (size_t i = 0; i < n; ++i)
    if (i != 4)
      codedHolds &= codedBlock[3 * n + i] == static_cast<double>(i % 5);
  check(codedHolds,
        "a coded dense column widens, its missing marker becoming a NaN");

  // and the replay reader over the same view: the code arm answers cell for
  // cell as the widened block does, so a coded test source routes rows
  // exactly as its double spelling would - the CSC columns beside it included
  PredictorSourceColumns codedColumns(codedSource, types);
  bool codedReaderHolds = true;
  for (size_t j = 0; j < p; ++j)
    for (size_t i = 0; i < n; ++i) {
      double expected = codedBlock[j * n + i];
      double read = cellOf(codedColumns.column(j), i);
      codedReaderHolds &=
        std::isnan(expected) ? std::isnan(read) : read == expected;
    }
  check(codedReaderHolds,
        "the replay reader answers a coded column as the widened block does");

  // Two coded columns of DIFFERENT content, read as the values they are
  // rather than against a block the same arm filled: a reader resolving
  // every coded column to one code slice, or one dropping the missing
  // marker's mapping, agrees with such a block and disagrees here. The
  // descent takes the slice pointer rather than at(), so that is pinned too.
  const size_t q = 2;
  std::vector<std::int32_t> pairCodes(q * n);
  for (size_t i = 0; i < n; ++i) {
    pairCodes[i] = i == 6 ? naDenseCode : static_cast<std::int32_t>(i % 3);
    pairCodes[i + n] =
      i == 9 ? naDenseCode : static_cast<std::int32_t>(7 + i % 5);
  }
  const std::int32_t pairChannels[q] = { ~0, ~1 };
  const ColumnKind pairTypes[q] = { ColumnKind::categorical,
                                    ColumnKind::orderedFactor };
  PredictorSource pairSource;
  pairSource.numRows = n;
  pairSource.numColumns = q;
  pairSource.denseCodes = pairCodes.data();
  pairSource.denseChannels = pairChannels;
  PredictorSourceColumns pairColumns(pairSource, pairTypes);
  bool pairHolds = true;
  for (size_t i = 0; i < n; ++i) {
    double first = cellOf(pairColumns.column(0), i);
    double second = cellOf(pairColumns.column(1), i);
    pairHolds &= i == 6 ? std::isnan(first)
                        : first == static_cast<double>(i % 3);
    pairHolds &= i == 9 ? std::isnan(second)
                        : second == static_cast<double>(7 + i % 5);
  }
  check(pairHolds,
        "each coded column reads its own codes, the missing marker included");
  check(pairColumns.column(0).dense.codes == pairCodes.data() &&
          pairColumns.column(1).dense.codes == pairCodes.data() + n,
        "the descent takes each coded column's own slice");
  check(columns.column(3).dense.codes == nullptr &&
          columns.column(0).dense.codes == nullptr,
        "a double-channel column and a CSC one offer the descent no codes");

  printf("ok: predictor source readers\n");
}

// The kind axis: three kinds, one derived splitting predicate. An ordered
// factor is its own kind, carries a level count like a categorical one, and
// splits by threshold like a numeric one - which is what makes it bin
// identically to the same codes declared numeric.
void testColumnKindAxis() {
  const size_t n = 60, p = 3;
  // the categorical column declares past the pooling boundary so the subset
  // view's tier check compares a true against a true
  const std::uint32_t numLevels = 3, declaredCategories = 70;
  std::vector<double> x(n * p);
  for (size_t i = 0; i < n; ++i) {
    x[i] = 0.25 * static_cast<double>(i % 7);            // numeric
    x[n + i] = static_cast<double>(i % 4);               // categorical, K = 4
    x[2 * n + i] = static_cast<double>(i % numLevels);   // ordered factor
  }
  const ColumnKind kinds[p] = { ColumnKind::numeric, ColumnKind::categorical,
                                ColumnKind::orderedFactor };
  // a declared table wider than the observed codes on the categorical column,
  // none on the ordered one, so both the declared and the inferred arm run
  const std::uint32_t declared[p] = { 0, declaredCategories, 0 };
  ColumnStore store;
  built(store.build(x.data(), n, p, 10u, false, kinds, nullptr, 0, declared));

  check(store.types[0] == ColumnKind::numeric &&
          store.types[1] == ColumnKind::categorical &&
          store.types[2] == ColumnKind::orderedFactor,
        "the store keeps each column's kind");
  check(!store.splitsBySubset(0) && store.splitsBySubset(1) &&
          !store.splitsBySubset(2),
        "only the categorical column splits by subset mask");
  check(store.numCuts[0] == 6 && store.numCuts[1] == 0 &&
          store.numCuts[2] == numLevels - 1,
        "a categorical column carries no cut count, an ordered factor one per "
        "level boundary, the seven-value numeric one per gap");
  check(store.categoryCounts[0] == 0 &&
          store.categoryCounts[1] == declaredCategories &&
          store.categoryCounts[2] == numLevels,
        "both factor kinds carry a level count, the numeric column none");
  check(store.cutPoints[1].empty() &&
          store.cutPoints[2].size() == store.numCuts[2],
        "an ordered factor keeps a cut grid, a categorical column none");

  // the grid follows the level table rather than the cut cap: one cut at each
  // level midpoint, so a level's code is its own index
  bool gridIsMidpoints = true;
  for (std::uint32_t c = 0; c < store.numCuts[2]; ++c)
    gridIsMidpoints &= store.cutPoints[2][c] == static_cast<double>(c) + 0.5;
  check(gridIsMidpoints, "an ordered factor cuts at the level midpoints");
  bool codesAreLevels = true;
  for (size_t i = 0; i < n; ++i)
    codesAreLevels &=
      store.codeAt(2, i) == static_cast<xint_t>(x[2 * n + i]);
  check(codesAreLevels, "an ordered factor's code is its own level index");

  // a view copies the kind and the level count with the rest of the grid,
  // over both the whole-store and the column-subset arms
  std::vector<size_t> rows(n / 2), testRows(4), columns = {2, 1};
  for (size_t i = 0; i < rows.size(); ++i) rows[i] = 2 * i;
  for (size_t i = 0; i < testRows.size(); ++i) testRows[i] = i;
  ColumnStore whole, subset;
  whole.buildFromParent(store, rows.data(), rows.size(), testRows.data(),
                        testRows.size());
  subset.buildFromParent(store, rows.data(), rows.size(), testRows.data(),
                         testRows.size(), nullptr, 0, columns.data(),
                         columns.size());
  check(whole.types == store.types &&
          whole.categoryCounts == store.categoryCounts,
        "a whole-store view copies the kinds and level counts");
  check(subset.types[0] == ColumnKind::orderedFactor &&
          subset.types[1] == ColumnKind::categorical &&
          subset.categoryCounts[0] == numLevels &&
          subset.categoryCounts[1] == declaredCategories &&
          store.columnIsPooled(1) && subset.columnIsPooled(1) &&
          !subset.columnIsPooled(0),
        "a column-subset view copies each mapped column's kind and count");

  // a whole-data replacement is a new sample of the SAME factors, so neither
  // factor kind re-derives its level count from it: a store whose ordered
  // factor observes only code 0 after the swap keeps its declared 3
  std::vector<double> narrowed(n * p, 0.0);
  for (size_t i = 0; i < n; ++i) {
    narrowed[i] = 0.25 * static_cast<double>(i % 7);
    narrowed[n + i] = static_cast<double>(i % 2);
    narrowed[2 * n + i] = 0.0;
  }
  ColumnStore replaced;
  built(replaced.build(x.data(), n, p, 10u, false, kinds, nullptr, 0, declared));
  check(replaced.setData(narrowed.data(), n),
        "the store takes the replacement");
  check(replaced.categoryCounts[1] == declaredCategories &&
          replaced.categoryCounts[2] == numLevels,
        "setData keeps each factor kind's level count fixed");

  printf("ok: column kind axis\n");
}

// The ordered-factor midpoint grid: K - 1 cuts at the boundaries between
// consecutive DECLARED level codes, whatever the cut cap or the store's
// quantile flag says. The cap is raised to fit, so the quantile path's
// thinning arm - which would merge levels past the cap - never fires for the
// kind, and an interior level absent from the training values still gets its
// own boundary.
void testOrderedFactorGrid() {
  const size_t n = 120;
  const std::uint32_t numLevels = 150, cutCap = 100;
  // levels 0..numLevels-1 cycled, with 3 interior levels held out of training
  std::vector<double> x(n);
  for (size_t i = 0; i < n; ++i) {
    std::uint32_t level = static_cast<std::uint32_t>(i) % numLevels;
    if (level == 7 || level == 40 || level == 101) level = 0;
    x[i] = static_cast<double>(level);
  }
  const ColumnKind kinds[1] = { ColumnKind::orderedFactor };
  const std::uint32_t declared[1] = { numLevels };

  ColumnStore store;
  built(store.build(x.data(), n, 1, cutCap, false, kinds, nullptr, 0, declared));
  check(store.categoryCounts[0] == numLevels &&
          store.numCuts[0] == numLevels - 1,
        "a declared K-level ordered factor takes K - 1 cuts past the cut cap");
  check(store.requestedNumCuts[0] == cutCap,
        "the level table sets the count and the asked count stays as given");
  bool midpoints = true;
  for (std::uint32_t c = 0; c < store.numCuts[0]; ++c)
    midpoints &= store.cutPoints[0][c] == static_cast<double>(c) + 0.5;
  check(midpoints, "every cut sits between consecutive level codes");
  bool codesAreLevels = true;
  for (size_t i = 0; i < n; ++i)
    codesAreLevels &= store.codeAt(0, i) == static_cast<xint_t>(x[i]);
  check(codesAreLevels,
        "a level's code is its own index, so adjacent levels separate");
  // the held-out interior levels have their own boundaries, which an
  // observed-value grid could not give them
  check(store.codeFor(0, 6.0) == 6 && store.codeFor(0, 7.0) == 7 &&
          store.codeFor(0, 8.0) == 8 && store.codeFor(0, 101.0) == 101,
        "an unobserved interior level codes to its declared position");

  // the kind decides the grid before the store's quantile flag does
  ColumnStore quantileStore;
  built(quantileStore.build(x.data(), n, 1, cutCap, true, kinds, nullptr, 0,
                      declared));
  check(quantileStore.numCuts[0] == store.numCuts[0] &&
          quantileStore.cutPoints[0] == store.cutPoints[0],
        "the grid is the same in quantile mode");

  // an asked count above K - 1 adds nothing to the grid
  ColumnStore wideCap;
  built(wideCap.build(x.data(), n, 1, 1000u, false, kinds, nullptr, 0, declared));
  check(wideCap.numCuts[0] == numLevels - 1 &&
          wideCap.requestedNumCuts[0] == 1000,
        "an asked count wider than the grid leaves the level midpoints");

  // a single-level column admits no interior split and still carries a cut,
  // which the store's own validator and its consumers require
  std::vector<double> constant(n, 0.0);
  const std::uint32_t oneLevel[1] = { 1 };
  ColumnStore degenerate;
  built(degenerate.build(constant.data(), n, 1, cutCap, false, kinds, nullptr, 0,
                   oneLevel));
  check(degenerate.categoryCounts[0] == 1 && degenerate.numCuts[0] == 1,
        "a one-level ordered factor carries one degenerate cut");

  printf("ok: ordered factor midpoint grid\n");
}

// The grid survives mutation. An ordered factor's cuts follow its level
// table, not its values, so a refresh keeps them whatever the store's
// quantile flag says, and the feasibility check is level membership rather
// than an induced-cut count - which is what stops an updateCuts mutation
// from replacing the midpoints with a grid over the replacement's own range.
void testOrderedFactorGridSurvivesMutation() {
  const size_t n = 90;
  const std::uint32_t numLevels = 12;
  std::vector<double> x(n);
  for (size_t i = 0; i < n; ++i)
    x[i] = static_cast<double>(static_cast<std::uint32_t>(i) % numLevels);
  const ColumnKind kinds[1] = { ColumnKind::orderedFactor };
  const std::uint32_t declared[1] = { numLevels };

  for (bool useQuantiles : { false, true }) {
    ColumnStore store;
    built(store.build(x.data(), n, 1, 100u, useQuantiles, kinds, nullptr, 0,
                declared));
    std::vector<double> originalCuts(store.cutPoints[0]);

    // a replacement spanning only the bottom half of the level table: a
    // uniform or quantile refresh would re-cut over that range and merge
    // every level above it
    std::vector<double> narrowed(n);
    for (size_t i = 0; i < n; ++i)
      narrowed[i] = static_cast<double>(static_cast<std::uint32_t>(i) % 4u);
    size_t column = 0;
    check(store.cutsWouldRemainValid(0, narrowed.data()),
          "level codes inside the table stay feasible");
    store.setColumns(narrowed.data(), &column, 1, true);
    check(store.cutPoints[0] == originalCuts &&
            store.numCuts[0] == numLevels - 1,
          "an updateCuts mutation keeps the level midpoints");
    bool codesAreLevels = true;
    for (size_t i = 0; i < n; ++i)
      codesAreLevels &= store.codeAt(0, i) == static_cast<xint_t>(narrowed[i]);
    check(codesAreLevels, "the mutated codes are still level indices");

    // and a value off the level table is refused rather than quantized onto
    // the nearest boundary
    std::vector<double> offTable(narrowed);
    offTable[3] = 7.5;
    check(!store.cutsWouldRemainValid(0, offTable.data()),
          "a between-levels value is not a level code");
    offTable[3] = static_cast<double>(numLevels);
    check(!store.cutsWouldRemainValid(0, offTable.data()),
          "a code past the last level is not a level code");
  }

  // a whole-data replacement rebuilds the same grid from the pinned count
  ColumnStore replaced;
  built(replaced.build(x.data(), n, 1, 100u, false, kinds, nullptr, 0, declared));
  std::vector<double> originalCuts(replaced.cutPoints[0]);
  std::vector<double> shorter(n / 2, 0.0);
  check(replaced.setData(shorter.data(), n / 2),
        "the store takes the replacement");
  check(replaced.categoryCounts[0] == numLevels &&
          replaced.cutPoints[0] == originalCuts,
        "setData keeps the level count and rebuilds the same midpoints");
  check(replaced.numCuts[0] == numLevels - 1 &&
          replaced.requestedNumCuts[0] == 100u,
        "setData leaves an ordered factor's count to its level table");

  printf("ok: ordered factor grid survives mutation\n");
}

// What the store refuses at its OWN build entrances. Every shipping host
// sweeps predictor codes before the store is touched, so these refusals are
// reachable only from the header-only engine - which is the entrance they
// exist for: the quantize narrows a factor cell to xint_t with a bare cast,
// undefined outside the code range, and a code past its column's count shifts
// past an inline category mask or over-reads a pooled one.
void testIngestionRefusals() {
  const size_t n = 40, p = 2;
  const ColumnKind kinds[p] = { ColumnKind::categorical,
                                ColumnKind::orderedFactor };
  const std::uint32_t declared[p] = { 5, 4 };
  std::vector<double> x(n * p);
  for (size_t i = 0; i < n; ++i) {
    x[i] = static_cast<double>(i % 5);
    x[n + i] = static_cast<double>(i % 4);
  }

  {
    ColumnStore accepted;
    check(accepted.build(x.data(), n, p, 10u, false, kinds, nullptr, 0,
                         declared),
          "a build of level codes is accepted");
  }

  // each refusal, on each factor kind, through the dense (unmapped) entrance
  const double offTable[] = { 2.5, -1.0, static_cast<double>(maxCategories),
                              static_cast<double>(maxCategories) + 1.0 };
  const char* const offTableNames[] = {
    "a fractional cell is refused",
    "a negative cell is refused",
    "a cell at the top of the code range is refused",
    "a cell past the code range is refused"
  };
  for (size_t j = 0; j < p; ++j)
    for (size_t k = 0; k < sizeof offTable / sizeof *offTable; ++k) {
      std::vector<double> bad(x);
      bad[j * n + n / 2] = offTable[k];
      ColumnStore store;
      check(!store.build(bad.data(), n, p, 10u, false, kinds, nullptr, 0,
                         declared),
            offTableNames[k]);
    }

  // a cell inside the code range but past a DECLARED count is refused too:
  // the count is the level table, not the observed maximum
  {
    std::vector<double> bad(x);
    bad[n / 2] = static_cast<double>(declared[0]);
    ColumnStore store;
    check(store.build(bad.data(), n, p, 10u, false, kinds, nullptr, 0,
                      declared),
          "a code past the declared count widens an inferred count instead");
    check(store.categoryCounts[0] == declared[0] + 1,
          "the widened count still covers every code");
  }

  // the level COUNT has its own ceiling, one apart between the kinds: a
  // categorical column spends codes 0..K-1 plus a missing position, an ordered
  // factor spends one more on the upper bin of its K - 1 midpoint grid
  {
    std::vector<double> narrow(n, 0.0);
    for (size_t i = 0; i < n; ++i) narrow[i] = static_cast<double>(i % 3);
    for (size_t j = 0; j < p; ++j) {
      const std::uint32_t ceiling = maxLevelsForKind(kinds[j]);
      const std::uint32_t atCeiling[1] = { ceiling };
      const std::uint32_t pastCeiling[1] = { ceiling + 1 };
      ColumnStore fits, refused;
      check(fits.build(narrow.data(), n, 1, 10u, false, &kinds[j], nullptr, 0,
                       atCeiling),
            "a level count at the kind's ceiling is accepted");
      check(!refused.build(narrow.data(), n, 1, 10u, false, &kinds[j], nullptr,
                           0, pastCeiling),
            "a level count past the kind's ceiling is refused");
      if (kinds[j] == ColumnKind::orderedFactor)
        check(fits.numCuts[0] == ceiling - 1 &&
                ceiling - 1 == maxNumCutsRepresentable,
              "the widest midpoint grid is exactly what the cut index holds");
    }
    check(maxLevelsForKind(ColumnKind::categorical) ==
            maxLevelsForKind(ColumnKind::orderedFactor) + 1,
          "the two ceilings are one apart");
  }

  // the CUT count has a ceiling of its own, and the build refuses past it
  // rather than quantizing onto a grid the caller did not ask for. Only a host
  // driving the store directly reaches this: the R bridge names the cap first
  {
    std::vector<double> ordinal(n, 0.0);
    for (size_t i = 0; i < n; ++i) ordinal[i] = static_cast<double>(i);
    const std::uint32_t pastCap[1] = { maxNumCutsRepresentable + 1u };
    ColumnStore atCap, scalarPastCap, perVariablePastCap;
    check(atCap.build(ordinal.data(), n, 1, maxNumCutsRepresentable),
          "a cut request at the cap is accepted");
    check(atCap.requestedNumCuts[0] == maxNumCutsRepresentable,
          "and is carried, not lowered");
    check(!scalarPastCap.build(ordinal.data(), n, 1,
                               maxNumCutsRepresentable + 1u),
          "a cut request past the cap is refused, not clamped");
    check(!perVariablePastCap.build(ordinal.data(), n, 1, pastCap, false),
          "the per-variable spelling refuses the same way");

    // and below one, which the quantile grid would divide by and the uniform
    // grid would leave as a column no stored state can hold
    const std::uint32_t none[1] = { 0u };
    for (bool useQuantiles : { false, true }) {
      ColumnStore scalarNone, perVariableNone;
      check(!scalarNone.build(ordinal.data(), n, 1, 0u, useQuantiles),
            "a cut request of zero is refused");
      check(!perVariableNone.build(ordinal.data(), n, 1, none, useQuantiles),
            "the per-variable spelling refuses zero the same way");
    }
  }

  // the mapped entrance: a CSC-backed factor column's stored nonzeros carry
  // the same check, and its reference code rides the count it implies
  {
    const xint_t reference = 1;
    std::vector<int> pointers(2, 0), rows;
    std::vector<double> values;
    for (size_t i = 0; i < n; i += 2) {
      rows.push_back(static_cast<int>(i));
      values.push_back(static_cast<double>(i % 4));
    }
    pointers[1] = static_cast<int>(rows.size());
    const std::int32_t sources[1] = { ~static_cast<std::int32_t>(0) };
    const std::uint32_t cscDeclared[1] = { 4 };
    const xint_t references[1] = { reference };
    for (size_t j = 0; j < p; ++j) {
      PredictorSource view;
      view.numRows = n;
      view.numColumns = 1;
      view.cscColumnPointers = pointers.data();
      view.cscRowIndices = rows.data();
      view.cscValues = values.data();
      view.columnSources = sources;
      view.columnTypes = &kinds[j];
      view.categoryCounts = cscDeclared;
      view.referenceCodes = references;
      ColumnStore accepted;
      check(accepted.build(view, nullptr, 10u, false),
            "a CSC-backed factor column of level codes is accepted");
      std::vector<double> badValues(values);
      badValues[1] = 2.5;
      view.cscValues = badValues.data();
      ColumnStore store;
      check(!store.build(view, nullptr, 10u, false),
            "a CSC-backed factor column's stored cell is checked too");
    }
  }

  // with no declared K the count is inferred, and only a categorical column's
  // implicit rows read the reference: an ordered factor's read a structural
  // zero, so a reference above every stored code leaves its count at the
  // stored maximum plus one
  {
    std::vector<int> pointers = {0, 0}, rows;
    std::vector<double> values;
    for (size_t i = 0; i < n; i += 3) {
      rows.push_back(static_cast<int>(i));
      values.push_back(static_cast<double>((i / 3) % 3));
    }
    pointers[1] = static_cast<int>(rows.size());
    const std::int32_t sources[1] = { ~static_cast<std::int32_t>(0) };
    const xint_t references[1] = { 5 };
    for (size_t j = 0; j < p; ++j) {
      PredictorSource view;
      view.numRows = n;
      view.numColumns = 1;
      view.cscColumnPointers = pointers.data();
      view.cscRowIndices = rows.data();
      view.cscValues = values.data();
      view.columnSources = sources;
      view.columnTypes = &kinds[j];
      view.referenceCodes = references;
      ColumnStore store;
      built(store.build(view, nullptr, 10u, false));
      bool ordered = kinds[j] == ColumnKind::orderedFactor;
      check(store.categoryCounts[0] == (ordered ? 3u : 6u),
            ordered ? "an undeclared CSC ordered factor counts its stored "
                      "codes, not its reference"
                    : "an undeclared CSC categorical column counts its "
                      "reference");
      if (ordered)
        check(store.numCuts[0] == 2,
              "and takes the midpoint grid of that count");
    }
  }

  // the TEST entrance checks against the training level table, which is fixed
  // rather than inferred, so it sweeps the view first and a refusal leaves the
  // test store exactly as it was
  {
    ColumnStore store;
    built(store.build(x.data(), n, p, 10u, false, kinds, nullptr, 0, declared));
    const size_t numTest = 4;
    std::vector<double> xTest(numTest * p);
    for (size_t i = 0; i < numTest; ++i) {
      xTest[i] = static_cast<double>(i % 5);
      xTest[numTest + i] = static_cast<double>(i % 4);
    }
    check(store.buildTest(xTest.data(), numTest), "level codes test-build");
    std::vector<xint_t> codes(numTest * p);
    for (size_t j = 0; j < p; ++j)
      for (size_t i = 0; i < numTest; ++i)
        codes[j * numTest + i] = store.test.codeAt(j, i);

    for (size_t j = 0; j < p; ++j) {
      std::vector<double> badTest(xTest);
      badTest[j * numTest + 1] = static_cast<double>(declared[j]);
      check(!store.buildTest(badTest.data(), numTest),
            "a test code past the training table is refused");
      badTest[j * numTest + 1] = 1.5;
      check(!store.buildTest(badTest.data(), numTest),
            "a between-levels test value is refused rather than quantized");
    }
    // a refused view of a DIFFERENT length, so a partial write would move the
    // row count as well as the codes, and every column is compared - the last
    // refusal above touches column p - 1, so comparing column 0 alone would
    // hold whether or not the sweep ran
    const size_t otherTest = numTest + 3;
    std::vector<double> wrongLength(otherTest * p, 0.0);
    wrongLength[1] = 1.5;
    check(!store.buildTest(wrongLength.data(), otherTest),
          "a refused view of another length does not resize the test store");
    bool untouched = store.numTestObservations == numTest;
    for (size_t j = 0; j < p; ++j)
      for (size_t i = 0; i < numTest; ++i)
        untouched &= store.test.codeAt(j, i) == codes[j * numTest + i];
    check(untouched, "a refused test view leaves the test store untouched");

    // a CSC-backed test column's implicit rows read its reference code, so
    // that code is a cell like any other
    std::vector<int> pointers(2, 0);
    const std::int32_t source = ~static_cast<std::int32_t>(0);
    const xint_t badReference = static_cast<xint_t>(declared[0]);
    PredictorSource testView;
    testView.numRows = numTest;
    testView.numColumns = 1;
    testView.cscColumnPointers = pointers.data();
    testView.columnSources = &source;
    testView.referenceCodes = &badReference;
    ColumnStore single;
    built(single.build(x.data(), n, 1, 10u, false, kinds, nullptr, 0, declared));
    check(!single.buildTest(testView),
          "a CSC test reference code past the training table is refused");
  }

  printf("ok: ingestion refusals\n");
}

// The code channel must build the SAME store the double channel does: the same
// codes, the same level counts, and - the one that moves draws rather than
// values - the same missing flags. A column that goes from flagged to
// unflagged consumes no missing-direction draw, so a divergence there shifts
// every draw after it rather than showing up as a wrong number.
static void testCodeChannelIngestion() {
  const size_t n = 200, p = 5;
  const std::uint32_t numCategories = 6, numLevels = 5, numWide = 70;
  const ColumnKind kinds[p] = { ColumnKind::categorical,
                                ColumnKind::orderedFactor,
                                ColumnKind::numeric,
                                ColumnKind::categorical,
                                ColumnKind::numeric };
  // column 2 is the only one the double channel serves; the other four cross
  // as codes, including column 4, whose KIND is numeric - a host may code a
  // column the store reads as real-valued, and the build widens it back
  const std::int32_t channels[p] = { ~0, ~1, 0, ~2, ~3 };

  std::vector<double> values(n * p);
  std::vector<double> valueBlock(n);
  std::vector<std::int32_t> codeBlock(4 * n);
  double nan = std::numeric_limits<double>::quiet_NaN();
  for (size_t i = 0; i < n; ++i) {
    bool missingCategory = i % 17 == 0, missingLevel = i % 23 == 0;
    bool missingNumeric = i % 29 == 0;
    values[i] = missingCategory
      ? nan : static_cast<double>(i % numCategories);
    values[n + i] = missingLevel ? nan : static_cast<double>(i % numLevels);
    // deterministic, so this test draws nothing: the suites after it read the
    // same rng stream
    values[2 * n + i] = 0.125 * static_cast<double>(i % 37);
    values[3 * n + i] = static_cast<double>(i % numWide);
    values[4 * n + i] = missingNumeric ? nan : static_cast<double>(i % 11);

    codeBlock[i] = missingCategory
      ? naDenseCode : static_cast<std::int32_t>(i % numCategories);
    codeBlock[n + i] = missingLevel
      ? naDenseCode : static_cast<std::int32_t>(i % numLevels);
    valueBlock[i] = values[2 * n + i];
    codeBlock[2 * n + i] = static_cast<std::int32_t>(i % numWide);
    codeBlock[3 * n + i] = missingNumeric
      ? naDenseCode : static_cast<std::int32_t>(i % 11);
  }

  ColumnStore reference;
  built(reference.build(values.data(), n, p, 100u, false, kinds));

  PredictorSource coded;
  coded.numRows = n;
  coded.numColumns = p;
  coded.denseValues = valueBlock.data();
  coded.denseCodes = codeBlock.data();
  coded.denseChannels = channels;
  coded.columnTypes = kinds;
  ColumnStore fromCodes;
  built(fromCodes.build(coded, nullptr, 100u, false));

  check(fromCodes.types == reference.types &&
          fromCodes.numCuts == reference.numCuts &&
          fromCodes.categoryCounts == reference.categoryCounts &&
          fromCodes.cutPoints == reference.cutPoints,
        "the code channel builds the same grid the double channel does");
  check(fromCodes.train.codes == reference.train.codes,
        "the code channel quantizes to the same codes");
  check(fromCodes.hasMissing == reference.hasMissing,
        "the code channel records the same missingness");

  // the counts are not inflated by the missing marker: read as unsigned it
  // would be the largest value in the column and would move the mask tier
  check(fromCodes.categoryCounts[0] == numCategories &&
          fromCodes.categoryCounts[1] == numLevels &&
          fromCodes.categoryCounts[3] == numWide,
        "the missing marker does not enter the inferred level count");
  check(fromCodes.hasMissing[0] == 1 && fromCodes.hasMissing[1] == 1 &&
          fromCodes.hasMissing[2] == 0 && fromCodes.hasMissing[3] == 0 &&
          fromCodes.hasMissing[4] == 1,
        "a coded column's missing cells flag the column");
  // and the marker takes the reserved code its kind spends, not a level
  check(fromCodes.codeAt(0, 0) == missingCategoryCode(numCategories) &&
          fromCodes.codeAt(1, 0) == naCode,
        "a coded missing cell takes the reserved code, not a category");
  check(fromCodes.codeAt(3, 0) == static_cast<xint_t>(0) &&
          maskWordsForCount(numWide) > 1,
        "a pooled coded column keeps its own codes");

  // a leaf covariate reads raw doubles, so a coded column gathers a widened
  // copy rather than none at all
  const size_t gather[1] = { 1 };
  ColumnStore gathered;
  built(gathered.build(coded, nullptr, 100u, false, gather, 1));
  std::vector<double> unused;
  const double* raw = gathered.rawColumn(1, unused);
  check(unused.empty(), "a coded leaf-covariate column is gathered");
  bool widened = std::isnan(raw[0]);
  for (size_t i = 1; i < n; ++i)
    if (i % 23 != 0) widened &= raw[i] == values[n + i];
  check(widened, "the gathered copy widens the codes, missing included");

  printf("ok: code channel ingestion\n");
}

// The training store keeps only what a column's values ARE, on the mapped arm
// too. A mixed build copies the host's dense block, and that copy now holds
// the REAL-VALUED columns alone, packed over them: a factor column's cells are
// level codes the codes already carry, and its grid follows the level table,
// fixed at build, so it never re-quantizes. A leaf model reads raw doubles,
// which rawColumn makes of the codes, and of a CSC-backed column's entries.
//
// The same store must come out of either spelling - a dense block of doubles,
// or a split-channel source whose factor columns cross as int32 level codes -
// codes, level counts and MISSING FLAGS alike, the last being the one whose
// divergence moves draws rather than values. And a mutation must reach the
// codes of a column that keeps no raw.
//
// Deterministic: the suites after it read the same rng stream.
static void testMixedStoreRetention() {
  const size_t n = 128, p = 4;
  const std::uint32_t numLevels = 5, numCategories = 3;
  // 0 numeric dense, 1 ordered factor dense (the leaf covariate),
  // 2 categorical dense, 3 CSC-backed numeric
  const ColumnKind kinds[p] = { ColumnKind::numeric, ColumnKind::orderedFactor,
                                ColumnKind::categorical,
                                ColumnKind::numeric };
  const std::int32_t sources[p] = { 0, 1, 2, ~0 };
  double nan = std::numeric_limits<double>::quiet_NaN();

  std::vector<double> denseBlock(3 * n);
  std::vector<double> levelValues(n), categoryValues(n);
  for (size_t i = 0; i < n; ++i) {
    denseBlock[i] = 0.125 * static_cast<double>(i % 23);
    // a missing level in each factor column, so the reserved code and the
    // missing flag both ride either channel
    levelValues[i] = i % 13 == 0 ? nan : static_cast<double>(i % numLevels);
    categoryValues[i] = i % 17 == 0
      ? nan : static_cast<double>(i % numCategories);
    denseBlock[n + i] = levelValues[i];
    denseBlock[2 * n + i] = categoryValues[i];
  }
  std::vector<int> pointers = { 0, 0 };
  std::vector<int> cscRows;
  std::vector<double> cscValues;
  for (size_t i = 0; i < n; i += 4) {
    cscRows.push_back(static_cast<int>(i));
    cscValues.push_back(0.5 + 0.25 * static_cast<double>(i % 5));
  }
  pointers[1] = static_cast<int>(cscRows.size());

  PredictorSource mixed;
  mixed.numRows = n;
  mixed.numColumns = p;
  mixed.denseValues = denseBlock.data();
  mixed.cscColumnPointers = pointers.data();
  mixed.cscRowIndices = cscRows.data();
  mixed.cscValues = cscValues.data();
  mixed.columnSources = sources;
  mixed.columnTypes = kinds;
  ColumnStore store;
  built(store.build(mixed, nullptr, 20u, false));

  check(store.ownedDenseValues.size() == n && store.gatheredRawValues.empty(),
        "the mixed block holds the real-valued dense column alone");
  std::vector<double> sparseValues(n, 0.0);
  for (size_t k = 0; k < cscRows.size(); ++k)
    sparseValues[static_cast<size_t>(cscRows[k])] = cscValues[k];
  const double* expected[p] = { denseBlock.data(), levelValues.data(),
                                categoryValues.data(), sparseValues.data() };
  auto servesEveryColumn = [&](const ColumnStore& of) {
    std::vector<double> scratch;
    bool served = of.rawColumn(0, scratch) == of.ownedDenseValues.data();
    for (size_t j = 0; j < p; ++j) {
      const double* raw = of.rawColumn(j, scratch);
      served &= of.servesRawColumn(j);
      for (size_t i = 0; i < n; ++i)
        served &= isNA(expected[j][i]) ? isNA(raw[i])
                                       : raw[i] == expected[j][i];
    }
    return served;
  };
  check(servesEveryColumn(store), "every column of a mixed store serves its raw");
  // it never re-quantizes, so nothing serves it a re-quantize source either
  check(store.rawColumnForRequantize(1, nullptr) == nullptr &&
          store.rawColumnForRequantize(2, nullptr) == nullptr &&
          store.rawColumnForRequantize(0, nullptr) != nullptr,
        "a factor column offers no re-quantize source");

  std::vector<xint_t> denseCodes(p * n);
  for (size_t j = 0; j < p; ++j)
    for (size_t i = 0; i < n; ++i) denseCodes[j * n + i] = store.codeAt(j, i);

  // the same mixed source with its factor columns in the code channel
  std::vector<double> valueBlock(n);
  std::vector<std::int32_t> codeBlock(2 * n);
  const std::int32_t channels[p] = { 0, ~0, ~1, ~0 };
  for (size_t i = 0; i < n; ++i) {
    valueBlock[i] = denseBlock[i];
    codeBlock[i] = isNA(levelValues[i])
      ? naDenseCode : static_cast<std::int32_t>(levelValues[i]);
    codeBlock[n + i] = isNA(categoryValues[i])
      ? naDenseCode : static_cast<std::int32_t>(categoryValues[i]);
  }
  PredictorSource coded = mixed;
  coded.denseValues = valueBlock.data();
  coded.denseCodes = codeBlock.data();
  // a CSC-backed column answers off its own negative source before the channel
  // map is read, so its entry is never used
  coded.denseChannels = channels;
  ColumnStore codedStore;
  built(codedStore.build(coded, nullptr, 20u, false));

  bool agrees = codedStore.categoryCounts == store.categoryCounts &&
    codedStore.numCuts == store.numCuts &&
    codedStore.cutPoints == store.cutPoints &&
    codedStore.train.codes == store.train.codes &&
    codedStore.ownedDenseValues == store.ownedDenseValues;
  check(agrees, "a coded mixed source builds the same store the doubles do");
  check(codedStore.hasMissing == store.hasMissing &&
          codedStore.hasMissing[1] == 1 && codedStore.hasMissing[2] == 1,
        "the coded mapped arm records the same missingness");
  check(codedStore.codeAt(1, 0) == naCode &&
          codedStore.codeAt(2, 0) ==
            missingCategoryCode(codedStore.categoryCounts[2]),
        "a coded missing cell takes the reserved code its kind spends");
  check(servesEveryColumn(codedStore), "a coded mixed store serves the same raw");

  // a mutation of a column that keeps no raw still reaches its codes, and what
  // is read back from them follows
  std::vector<double> newLevels(n);
  for (size_t i = 0; i < n; ++i)
    newLevels[i] = static_cast<double>((i + 2) % numLevels);
  size_t column1[] = { 1 };
  store.setColumns(newLevels.data(), column1, 1, false);
  std::vector<double> scratch;
  const double* levels = store.rawColumn(1, scratch);
  bool mutated = true;
  for (size_t i = 0; i < n && mutated; ++i)
    mutated = store.codeAt(1, i) == store.codeFor(1, newLevels[i]) &&
      levels[i] == newLevels[i];
  check(mutated, "a mutation reaches the codes of a raw-less factor column");
  store.setCell(3, 1, 0.0);
  check(store.codeAt(1, 3) == store.codeFor(1, 0.0) &&
          store.rawColumn(1, scratch)[3] == 0.0,
        "a single-cell mutation does too");

  // an externally chosen grid does not reach a factor column: its own follows
  // the level table, fixed at build, and it retains no raw to re-quantize
  // against another. Every reachable caller refuses one first, so this pins
  // the backstop the state restore leans on
  std::vector<xint_t> before(n);
  for (size_t i = 0; i < n; ++i) before[i] = store.codeAt(1, i);
  std::vector<double> gridBefore(store.cutPoints[1]);
  std::uint32_t numCutsBefore = store.numCuts[1];
  const double intruder[2] = { 1.5, 3.5 };
  store.setCutPointsForColumn(1, intruder, 2, nullptr);
  bool gridHeld = store.cutPoints[1] == gridBefore &&
    store.numCuts[1] == numCutsBefore;
  for (size_t i = 0; i < n && gridHeld; ++i)
    gridHeld = store.codeAt(1, i) == before[i];
  check(gridHeld, "an externally chosen grid does not reach a factor column");

  printf("ok: mixed store retention\n");
}

// The test store keeps only what a test column's values ARE. A factor test
// column's cells are level codes, its grid is the training level table, fixed
// at build, so it never re-quantizes and retains no double: the block holds
// the real-valued columns alone, packed over the columns it serves, and a leaf
// model reads a factor column back from its codes. The same store must come out of either spelling of the same
// values - a plain double matrix, or a split-channel view whose factor
// columns cross as int32 level codes - which is what makes the code channel a
// consuming path rather than a refused one.
//
// Deterministic: the suites after it read the same rng stream.
static void testTestStoreRetention() {
  const size_t n = 64, numTest = 40, p = 4;
  const std::uint32_t numLevels = 5, numCategories = 3;
  // 0 numeric, 1 ordered factor (the leaf covariate), 2 categorical,
  // 3 numeric
  const ColumnKind kinds[p] = { ColumnKind::numeric, ColumnKind::orderedFactor,
                                ColumnKind::categorical,
                                ColumnKind::numeric };
  std::vector<double> x(n * p), xTest(numTest * p);
  for (size_t i = 0; i < n; ++i) {
    x[i] = 0.125 * static_cast<double>(i % 29);
    x[n + i] = static_cast<double>(i % numLevels);
    x[2 * n + i] = static_cast<double>(i % numCategories);
    x[3 * n + i] = 0.0625 * static_cast<double>((5 * i) % 37);
  }
  double nan = std::numeric_limits<double>::quiet_NaN();
  for (size_t i = 0; i < numTest; ++i) {
    xTest[i] = 0.25 * static_cast<double>(i % 13);
    // a missing level, so the reserved code rides either channel
    xTest[numTest + i] = i % 11 == 0
      ? nan : static_cast<double>(i % numLevels);
    xTest[2 * numTest + i] = static_cast<double>((i + 1) % numCategories);
    xTest[3 * numTest + i] = 0.5 * static_cast<double>(i % 7);
  }

  const size_t gather[1] = { 1 };
  ColumnStore store;
  built(store.build(x.data(), n, p, 20u, false, kinds, gather, 1));
  built(store.buildTest(xTest.data(), numTest));

  // the block holds columns 0 and 3 and nothing else
  check(store.ownedTestValues.size() == 2 * numTest,
        "the test block holds the real-valued columns alone");
  auto servesEveryColumn = [&]() {
    std::vector<double> scratch;
    bool served =
      store.rawTestColumn(0, scratch) == store.ownedTestValues.data() &&
      store.rawTestColumn(3, scratch) ==
        store.ownedTestValues.data() + numTest;
    for (size_t j = 0; j < p; ++j) {
      const double* raw = store.rawTestColumn(j, scratch);
      for (size_t i = 0; i < numTest; ++i) {
        double value = xTest[j * numTest + i];
        served &= isNA(value) ? isNA(raw[i]) : raw[i] == value;
      }
    }
    return served;
  };
  check(servesEveryColumn(), "every test column serves its raw");

  std::vector<xint_t> denseTestCodes(p * numTest);
  for (size_t j = 0; j < p; ++j)
    for (size_t i = 0; i < numTest; ++i)
      denseTestCodes[j * numTest + i] = store.test.codeAt(j, i);

  // the same values as a split-channel view: the two factor columns cross as
  // int32 level codes with the channel's own missing marker, the two numeric
  // ones as doubles, each channel packed over the columns it serves
  std::vector<double> testValueBlock(2 * numTest);
  std::vector<std::int32_t> testCodeBlock(2 * numTest);
  const std::int32_t channels[p] = { 0, ~0, ~1, 1 };
  for (size_t i = 0; i < numTest; ++i) {
    testValueBlock[i] = xTest[i];
    testValueBlock[numTest + i] = xTest[3 * numTest + i];
    testCodeBlock[i] = isNA(xTest[numTest + i])
      ? naDenseCode : static_cast<std::int32_t>(xTest[numTest + i]);
    testCodeBlock[numTest + i] =
      static_cast<std::int32_t>(xTest[2 * numTest + i]);
  }
  PredictorSource coded;
  coded.numRows = numTest;
  coded.numColumns = p;
  coded.denseValues = testValueBlock.data();
  coded.denseCodes = testCodeBlock.data();
  coded.denseChannels = channels;
  built(store.buildTest(coded));

  bool codesAgree = store.ownedTestValues.size() == 2 * numTest;
  for (size_t j = 0; j < p && codesAgree; ++j)
    for (size_t i = 0; i < numTest && codesAgree; ++i)
      codesAgree = store.test.codeAt(j, i) == denseTestCodes[j * numTest + i];
  check(codesAgree,
        "a coded test view bins exactly as the double one, cell for cell");
  check(servesEveryColumn(), "a coded test view serves the same raw");

  // the refusal still precedes every write: a level code outside the training
  // table leaves the test store the earlier call built
  std::vector<double> badTest(xTest);
  badTest[numTest] = static_cast<double>(numLevels);
  check(!store.buildTest(badTest.data(), numTest),
        "a test level code outside the training table is refused");
  bool preserved = store.numTestObservations == numTest;
  for (size_t j = 0; j < p && preserved; ++j)
    for (size_t i = 0; i < numTest && preserved; ++i)
      preserved = store.test.codeAt(j, i) == denseTestCodes[j * numTest + i];
  check(preserved, "a refused test view leaves the test store untouched");

  printf("ok: test store retention\n");
}

// A view over a parent whose factor columns are NOT plain doubles: one parent
// built through the code channel, one mixed parent (dense block plus a CSC
// column). buildFromParent copies the grid and gathers codes rather than
// values, so a view must bin exactly as its parent whatever the parent
// retained - kinds, level counts, cut grids, every train and test code, and
// the raw of a designated leaf covariate the parent can serve.
//
// Deterministic throughout: the suites after this one read the same rng
// stream.
static void testViewOverCodedAndMixedParent() {
  const size_t n = 96, p = 4, numLevels = 5, numCategories = 4;
  // parent columns: 0 numeric, 1 ordered factor, 2 categorical, 3 numeric
  const ColumnKind kinds[p] = { ColumnKind::numeric, ColumnKind::orderedFactor,
                                ColumnKind::categorical,
                                ColumnKind::numeric };
  std::vector<double> values(n * p);
  for (size_t i = 0; i < n; ++i) {
    values[i] = 0.125 * static_cast<double>(i % 31);
    values[n + i] = static_cast<double>(i % numLevels);
    values[2 * n + i] = static_cast<double>(i % numCategories);
    values[3 * n + i] = 0.0625 * static_cast<double>((3 * i) % 41);
  }

  std::vector<size_t> rows, testRows;
  for (size_t i = 0; i < n; i += 3) rows.push_back(i);
  for (size_t i = 1; i < n; i += 5) testRows.push_back(i);
  // the ordered factor is the leaf covariate: a categorical one is refused as
  // one, so it is the single kind that needs a double for a non-splitting
  // reason
  const size_t gather[1] = { 1 };

  auto viewAgreesWithParent = [&](const ColumnStore& parent,
                                  const ColumnStore& view, const char* what) {
    bool ok = view.isView && view.types == parent.types &&
      view.categoryCounts == parent.categoryCounts &&
      view.numCuts == parent.numCuts && view.cutPoints == parent.cutPoints &&
      view.requestedNumCuts == parent.requestedNumCuts &&
      view.numObservations == rows.size() &&
      view.numTestObservations == testRows.size();
    for (size_t j = 0; j < p && ok; ++j) {
      for (size_t i = 0; i < rows.size() && ok; ++i)
        ok = view.codeAt(j, i) == parent.codeAt(j, rows[i]);
      for (size_t i = 0; i < testRows.size() && ok; ++i)
        ok = view.test.codeAt(j, i) == parent.codeAt(j, testRows[i]);
    }
    check(ok, what);
  };

  auto gatheredRawAgrees = [&](const ColumnStore& view, const char* what) {
    std::vector<double> unused;
    const double* raw = view.rawColumn(1, unused);
    const double* rawTest = view.rawTestColumn(1, unused);
    bool ok = unused.empty();
    for (size_t i = 0; i < rows.size() && ok; ++i)
      ok = raw[i] == values[n + rows[i]];
    for (size_t i = 0; i < testRows.size() && ok; ++i)
      ok = rawTest[i] == values[n + testRows[i]];
    // the values alone: a leaf over the view derives its constants from
    // them, the subset's own rows
    check(ok, what);
  };

  // the reference: a plain double parent, every column in one block
  ColumnStore denseParent;
  built(denseParent.build(values.data(), n, p, 20u, false, kinds, gather, 1));
  ColumnStore denseView;
  denseView.buildFromParent(denseParent, rows.data(), rows.size(),
                            testRows.data(), testRows.size(), gather, 1);
  viewAgreesWithParent(denseParent, denseView,
                       "a view over a double-backed parent bins as its parent");
  gatheredRawAgrees(denseView,
                    "a view over a double-backed parent gathers its covariate");

  // the coded parent: the two factor columns cross as int32 level codes, the
  // two numeric ones as doubles, each channel packed over the columns it
  // serves
  std::vector<double> valueBlock(2 * n);
  std::vector<std::int32_t> codeBlock(2 * n);
  const std::int32_t channels[p] = { 0, ~0, ~1, 1 };
  for (size_t i = 0; i < n; ++i) {
    valueBlock[i] = values[i];
    valueBlock[n + i] = values[3 * n + i];
    codeBlock[i] = static_cast<std::int32_t>(values[n + i]);
    codeBlock[n + i] = static_cast<std::int32_t>(values[2 * n + i]);
  }
  PredictorSource coded;
  coded.numRows = n;
  coded.numColumns = p;
  coded.denseValues = valueBlock.data();
  coded.denseCodes = codeBlock.data();
  coded.denseChannels = channels;
  coded.columnTypes = kinds;
  ColumnStore codedParent;
  built(codedParent.build(coded, nullptr, 20u, false, gather, 1));
  check(codedParent.types == denseParent.types &&
          codedParent.categoryCounts == denseParent.categoryCounts &&
          codedParent.train.codes == denseParent.train.codes,
        "a coded parent holds the codes the double-backed one does");
  ColumnStore codedView;
  codedView.buildFromParent(codedParent, rows.data(), rows.size(),
                            testRows.data(), testRows.size(), gather, 1);
  viewAgreesWithParent(codedParent, codedView,
                       "a view over a coded parent bins as its parent");
  gatheredRawAgrees(codedView,
                    "a view over a coded parent gathers its covariate");

  // the mixed parent: column 3 moves to CSC storage, the rest stay dense, so
  // the parent's build takes the mapped arm
  std::vector<double> mixedDense(3 * n);
  for (size_t i = 0; i < n; ++i) {
    mixedDense[i] = values[i];
    mixedDense[n + i] = values[n + i];
    mixedDense[2 * n + i] = values[2 * n + i];
  }
  // a sparse column of the same logical values: the entries the dense column
  // holds nonzero, in ascending row order
  std::vector<int> pointers = { 0, 0 };
  std::vector<int> cscRows;
  std::vector<double> cscValues;
  for (size_t i = 0; i < n; ++i)
    if (values[3 * n + i] != 0.0) {
      cscRows.push_back(static_cast<int>(i));
      cscValues.push_back(values[3 * n + i]);
    }
  pointers[1] = static_cast<int>(cscRows.size());
  const std::int32_t mixedSources[p] = { 0, 1, 2, ~0 };
  PredictorSource mixed;
  mixed.numRows = n;
  mixed.numColumns = p;
  mixed.denseValues = mixedDense.data();
  mixed.cscColumnPointers = pointers.data();
  mixed.cscRowIndices = cscRows.data();
  mixed.cscValues = cscValues.data();
  mixed.columnSources = mixedSources;
  mixed.columnTypes = kinds;
  ColumnStore mixedParent;
  built(mixedParent.build(mixed, nullptr, 20u, false, gather, 1));
  check(mixedParent.types == denseParent.types &&
          mixedParent.categoryCounts == denseParent.categoryCounts &&
          mixedParent.train.codes == denseParent.train.codes,
        "a mixed parent holds the codes the double-backed one does");
  ColumnStore mixedView;
  mixedView.buildFromParent(mixedParent, rows.data(), rows.size(),
                            testRows.data(), testRows.size(), gather, 1);
  viewAgreesWithParent(mixedParent, mixedView,
                       "a view over a mixed parent bins as its parent");
  gatheredRawAgrees(mixedView,
                    "a view over a mixed parent gathers its covariate");

  printf("ok: view over a coded and a mixed parent\n");
}

// Both whole-data entrances used to trust their caller. The store's own now
// checks membership in each factor column's fixed level table before it writes
// a code, and the sampler's checks BOTH sides before anything moves, so a test
// matrix it cannot ingest refuses the call rather than leaving new training
// values beside no test set.
static void testSetDataRefusals() {
  const size_t n = 40, p = 2;
  const std::uint32_t numCategories = 4;
  const ColumnKind kinds[p] = { ColumnKind::categorical,
                                ColumnKind::numeric };
  std::vector<double> x(n * p);
  for (size_t i = 0; i < n; ++i) {
    x[i] = static_cast<double>(i % numCategories);
    x[n + i] = 0.25 * static_cast<double>(i % 7);
  }
  ColumnStore store;
  built(store.build(x.data(), n, p, 10u, false, kinds));
  std::vector<xint_t> original(store.train.codes);

  std::vector<double> replacement(x);
  replacement[0] = static_cast<double>(numCategories);  // one level past
  check(!store.setData(replacement.data(), n),
        "setData refuses a code outside the column's level table");
  check(store.train.codes == original,
        "a refused setData leaves the codes untouched");
  replacement[0] = 0.0;
  check(store.setData(replacement.data(), n),
        "setData takes a replacement whose codes are all levels");
  check(store.categoryCounts[0] == numCategories,
        "setData keeps the level count fixed");

  printf("ok: setData refusals\n");
}

// The code channel's ordinal threshold. The flat replay routes a coded column
// by comparing its int32 code against codeThresholdBelow(cut) instead of
// converting the cell, so that comparison must agree with the double one for
// EVERY int32 code, including at both ends of the range and against the
// doubles no code can be compared against at all.
static void testCodeThresholdBelow() {
  const double cuts[] = {
    0.5, 1.5, 2.5, 3.5,               // the ordered factor's midpoint grid
    -0.5, 0.0, 1.0, -1.0, 7.25, -7.25,
    2147483646.0, 2147483647.0, 2147483648.0, 4e9,
    -2147483647.0, -2147483648.0, -2147483649.0, -4e9,
    1e300, -1e300,
    std::numeric_limits<double>::infinity(),
    -std::numeric_limits<double>::infinity(),
    std::numeric_limits<double>::quiet_NaN()
  };
  const std::int32_t codes[] = {
    0, 1, 2, 3, 4, 63, 64, 65534, 65535, 100000,
    -1, -2, 2147483647, -2147483647,
    std::numeric_limits<std::int32_t>::min() + 1
  };
  bool agrees = true;
  for (double cut : cuts) {
    std::int64_t threshold = codeThresholdBelow(cut);
    for (std::int32_t code : codes)
      agrees &= (static_cast<double>(code) <= cut) == (code <= threshold);
  }
  check(agrees,
        "the coded ordinal comparison is the double one, code for code");
  // a NaN cut admits nothing, matching a comparison against NaN
  check(codeThresholdBelow(std::numeric_limits<double>::quiet_NaN()) <
          static_cast<std::int64_t>(std::numeric_limits<std::int32_t>::min()),
        "a NaN cut admits no code");
  printf("ok: coded ordinal threshold\n");
}

namespace {

/// Rows of five columns, with a view holding every column dense and one holding
/// three of them CSC: 0 numeric, 1 numeric and mostly zero, 2 numeric and half
/// zero, 3 categorical and mostly its level 2, 4 an ordered factor. A store
/// built from the second ranks columns 1 and 3 and densifies column 2.
struct RowsInTwoStorages {
  static constexpr size_t p = 5, gather[1] = { 4 };
  static constexpr ColumnKind kinds[p] = {
    ColumnKind::numeric, ColumnKind::numeric, ColumnKind::numeric,
    ColumnKind::categorical, ColumnKind::orderedFactor
  };
  static constexpr std::int32_t sources[p] = { 0, ~0, ~1, ~2, 1 };
  static constexpr xint_t references[p] = { 0, 0, 0, 2, 0 };
  size_t n;
  std::vector<double> values, block, cscValues;
  std::vector<int> cscRows;
  int pointers[4] = { 0, 0, 0, 0 };

  RowsInTwoStorages(size_t n_, size_t step, bool withMissing) :
      n(n_), values(n_ * p), block(2 * n_) {
    // another step is another scale too, and so other cut points
    const double scale = static_cast<double>(step);
    for (size_t i = 0; i < n; ++i) {
      const size_t k = i * step;
      values[i] = 0.125 * scale * static_cast<double>(k % 23);
      values[n + i] =
        i % 8 == 0 ? scale * (0.5 + static_cast<double>(k % 5)) : 0.0;
      values[2 * n + i] =
        i % 2 == 0 ? scale * (static_cast<double>(k % 9) - 4.0) : 0.0;
      values[3 * n + i] = i % 9 == 0 ? static_cast<double>((i / 9) % 4) : 2.0;
      values[4 * n + i] = static_cast<double>(k % 5);
    }
    if (withMissing)
      values[n + 3] = values[2 * n + 5] =
        std::numeric_limits<double>::quiet_NaN();
    std::copy_n(values.begin(), n, block.begin());
    std::copy_n(values.begin() + 4 * n, n, block.begin() + n);
    for (size_t c = 0; c < 3; ++c) {
      for (size_t i = 0; i < n; ++i) {
        const double value = values[(c + 1) * n + i];
        if (value == static_cast<double>(references[c + 1])) continue;
        cscRows.push_back(static_cast<int>(i));
        cscValues.push_back(value);
      }
      pointers[c + 1] = static_cast<int>(cscRows.size());
    }
  }
  PredictorSource view(bool stored) const {
    PredictorSource source;
    source.numRows = n;
    source.numColumns = p;
    source.columnTypes = kinds;
    source.denseValues = stored ? block.data() : values.data();
    if (!stored) return source;
    source.cscColumnPointers = pointers;
    source.cscRowIndices = cscRows.data();
    source.cscValues = cscValues.data();
    source.columnSources = sources;
    source.referenceCodes = references;
    return source;
  }
  ColumnStore store(bool stored) const {
    ColumnStore result;
    built(result.build(view(stored), nullptr, 12u, true, gather, 1));
    return result;
  }
};

/// Whether \p a and \p b hold the same rows on the same grids in the same
/// storage, the missing-value flags aside.
bool sameTraining(const ColumnStore& a, const ColumnStore& b) {
  if (a.numObservations != b.numObservations || a.cutPoints != b.cutPoints ||
      a.numCuts != b.numCuts || a.cutMass != b.cutMass ||
      a.categoryCounts != b.categoryCounts ||
      a.requestedNumCuts != b.requestedNumCuts ||
      a.useQuantiles != b.useQuantiles || a.hasSparse != b.hasSparse ||
      a.builtFromCsc != b.builtFromCsc ||
      a.gatheredRawValues != b.gatheredRawValues ||
      a.gatheredRawColumns != b.gatheredRawColumns ||
      a.cscColumnOwned != b.cscColumnOwned ||
      a.train.codes.size() != b.train.codes.size())
    return false;
  for (size_t j = 0; j < a.numPredictors; ++j) {
    if (a.columnIsSparse(j) != b.columnIsSparse(j) ||
        a.columnIsCscBacked(j) != b.columnIsCscBacked(j))
      return false;
    for (size_t i = 0; i < a.numObservations; ++i)
      if (a.codeAt(j, i) != b.codeAt(j, i)) return false;
  }
  return true;
}

} // namespace

// A replacement is read as a build reads it: whatever storage a store has, new
// rows in any storage and number leave the store a build on them makes, which
// goes on to take what that one takes.
static void testSetDataStorages() {
  auto checkAt = [](bool condition, const std::string& what) {
    check(condition, what.c_str());
  };
  const RowsInTwoStorages before(144, 1, true);
  for (bool from : { false, true })
    for (bool to : { false, true })
      for (size_t n : { size_t{144}, size_t{216}, size_t{72} }) {
        char label[64];
        std::snprintf(label, sizeof label, "%s rows to %zu %s ones",
                      from ? "CSC" : "dense", n, to ? "CSC" : "dense");
        const std::string where(label);
        const RowsInTwoStorages after(n, 7, false);
        ColumnStore made = after.store(to), store = before.store(from);
        checkAt(made.columnIsSparse(1) == to && made.columnIsSparse(3) == to &&
                  made.columnIsCscBacked(2) == to && !made.columnIsSparse(2),
                where + ": the storage is the one meant");
        built(store.buildTest(before.view(from)));
        checkAt(store.setData(after.view(to), {}, after.gather, 1),
                where + ": the replacement is taken");
        checkAt(sameTraining(store, made), where + ": as a build reads them");
        checkAt(store.numTestObservations == 0 && store.test.codes.empty(),
                where + ": the test rows on the old grid go");
        const std::vector<std::uint8_t> carried = { 0, 1, 1, 0, 0 };
        checkAt(store.hasMissing == carried &&
                  made.hasMissing == std::vector<std::uint8_t>(5, 0),
                where + ": a missing-value flag carries over");

        // a quantile grid asked for again, and one set
        std::vector<double> column(after.values.begin() + n,
                                   after.values.begin() + 2 * n);
        for (double& value : column) value = value == 0.0 ? 0.0 : value + 1.0;
        const double cuts[2] = { 0.25, 3.0 };
        for (ColumnStore* s : { &store, &made }) {
          if (to) {
            s->mutateCscColumnFromDense(1, column.data(), true);
          } else {
            const size_t changed = 1;
            s->setColumns(column.data(), &changed, 1, true);
          }
          s->setCutPointsForColumn(2, cuts, 2, after.values.data() + 2 * n);
        }
        checkAt(sameTraining(store, made),
                where + ": and then changes as a build's store does");
      }

  // the grid kept, one supplied, and another count of cuts asked for
  const RowsInTwoStorages after(216, 7, false);
  const std::vector<std::uint32_t> asked(after.p, 5u);
  for (bool to : { false, true }) {
    const std::string where = to ? "CSC rows: " : "dense rows: ";
    ColumnStore kept = before.store(true);
    const std::vector<std::vector<double>> held(kept.cutPoints);
    DataReplacement replacement;
    replacement.grid = DerivedValueChoice::keep;
    checkAt(kept.setData(after.view(to), replacement, after.gather, 1) &&
              kept.cutPoints == held,
            where + "a grid kept is the one held");
    bool coded = true;
    for (size_t j = 0; j < 3; ++j)
      for (size_t i = 0; i < after.n; ++i)
        coded &= kept.codeAt(j, i) ==
                 kept.codeFor(j, after.values[j * after.n + i]);
    checkAt(coded, where + "and the new rows are coded on it");

    replacement = {};
    replacement.maxNumCuts = asked.data();
    replacement.useQuantiles = false;
    ColumnStore derived = before.store(true), made;
    built(made.build(after.view(to), asked.data(), 0u, false, after.gather, 1));
    checkAt(derived.setData(after.view(to), replacement, after.gather, 1) &&
              sameTraining(derived, made),
            where + "a grid is derived at the count and by the rule asked for");
  }

  // a code outside a column's table is refused in every place one can stand:
  // a stored value, and the reference its implicit rows read
  RowsInTwoStorages wrong(72, 7, false);
  wrong.cscValues[static_cast<size_t>(wrong.pointers[2])] = 4.0;
  const xint_t references[5] = { 0, 0, 0, 4, 0 };
  PredictorSource wrongReference = after.view(true);
  wrongReference.referenceCodes = references;
  ColumnStore store = before.store(true);
  const ColumnStore untouched = before.store(true);
  check(!store.setData(wrong.view(true)) && !store.setData(wrongReference) &&
          sameTraining(store, untouched) &&
          store.hasMissing == untouched.hasMissing,
        "a CSC view with a code outside the table is refused, the store as it "
        "was");

  printf("ok: setData in every storage\n");
}

// Dropping the test data is a ROWLESS test build: the view carries no dense
// block and no CSC storage for the ingestion copies to read, so each copy must
// skip rather than run at zero length over a null source (memcpy is undefined
// on a null argument even for zero bytes). Run after a populated test build,
// which is the shape that leaves the owned buffers holding capacity - a live
// destination beside the source that is not there.
//
// Deterministic: the suites after it read the same rng stream.
static void testEmptyTestStore() {
  uint64_t savedRngState = rngState;
  const size_t n = 60, numTest = 24, p = 3;

  std::vector<double> xTrain(n * p);
  for (double& v : xTrain) v = runif01();
  ColumnStore store;
  built(store.build(xTrain.data(), n, p, 20));

  std::vector<double> xTest(numTest * p);
  for (double& v : xTest) v = runif01();
  built(store.buildTest(xTest.data(), numTest));
  check(store.numTestObservations == numTest,
        "the populated test build takes its row count");

  // the drop spelling every burn-in run takes: a null block over zero rows
  built(store.buildTest(nullptr, 0));
  check(store.numTestObservations == 0,
        "a rowless dense test build keeps no test rows");

  // the same over a mapped view whose CSC column stores no nonzeros at all,
  // so neither the source's value and row pointers nor the owned buffers exist
  const int emptyPointers[2] = { 0, 0 };
  const std::int32_t columnSources[p] = { 0, ~0, 1 };
  PredictorSource rowless;
  rowless.numRows = 0;
  rowless.numColumns = p;
  rowless.cscColumnPointers = emptyPointers;
  rowless.columnSources = columnSources;
  built(store.buildTest(rowless));
  check(store.numTestObservations == 0,
        "a rowless mixed test build keeps no test rows");

  // the training arm reads the same absent block through the twin of that
  // copy, so the same view stands the mapped build up as well
  ColumnStore rowlessStore;
  built(rowlessStore.build(rowless, nullptr, 20u, false));
  check(rowlessStore.numObservations == 0 && rowlessStore.numPredictors == p,
        "a rowless mapped training build keeps its columns and no rows");

  rngState = savedRngState;
  printf("ok: rowless test store\n");
}

// The uniform rule over a span that overflows (ends of opposite signs near
// DBL_MAX) gives finite points strictly increasing inside the range, where the
// increment loop gave Inf at every point; over a finite span it is the
// increment loop to the bit. A column over such a span builds that grid on the
// dense and the sparse store, an implicit zero seeding the sparse range.
static void testUniformGridOverflow() {
  const double top = std::numeric_limits<double>::max();
  ColumnStore store;
  const double seed[] = {0.0, 1.0};
  built(store.build(seed, 2, 1, 1));
  auto fill = [&](double lo, double hi, std::uint32_t count) {
    store.requestedNumCuts[0] = count;
    store.fillCutsOverRange(0, lo, hi);
    return store.cutPoints[0];
  };
  const std::pair<double, double> overflowing[] = {
    {-1.7e308, 1.7e308}, {-top, top}, {-9e307, top}};
  bool sound = true;
  for (const auto& range : overflowing)
    for (std::uint32_t count : {10u, 100u}) {
      std::vector<double> cuts = fill(range.first, range.second, count);
      sound &= cuts.size() == count;
      for (size_t k = 0; k < cuts.size(); ++k) {
        sound &= std::isfinite(cuts[k]) && cuts[k] > range.first &&
                 cuts[k] < range.second;
        if (k > 0) sound &= cuts[k] > cuts[k - 1];
      }
    }
  check(sound, "uniform grid over an overflowing span: finite, strictly "
               "increasing, inside the range");

  bool bitwise = true;
  const std::pair<double, double> finite[] = {{0.0, 1.0}, {-3.0, 7.0}};
  for (const auto& range : finite)
    for (std::uint32_t count : {10u, 100u}) {
      std::vector<double> cuts = fill(range.first, range.second, count);
      double increment =
        (range.second - range.first) / static_cast<double>(count + 1);
      std::vector<double> old(count);
      for (std::uint32_t k = 0; k < count; ++k)
        old[k] = range.first + static_cast<double>(k + 1) * increment;
      bitwise &= cuts.size() == old.size() &&
                 std::memcmp(cuts.data(), old.data(),
                             old.size() * sizeof(double)) == 0;
    }
  check(bitwise, "uniform grid over a finite span: the increment loop, to "
                 "the bit");

  // 40 values from -1e308 to 1e308, five cuts; the sparse column holds zeros
  const size_t n = 40;
  std::vector<double> x(n);
  const double step = 1e308 / 39.0 * 2.0;
  for (size_t i = 0; i < n; ++i)
    x[i] = -1e308 + static_cast<double>(i) * step;
  ColumnStore dense;
  built(dense.build(x.data(), n, 1, 5));
  bool denseSound = dense.numCuts[0] == 5;
  for (double cut : dense.cutPoints[0]) denseSound &= std::isfinite(cut);
  check(denseSound, "uniform grid over a +-1e308 dense column: 5 finite cuts");

  std::vector<double> values;
  std::vector<int> rows;
  for (size_t i = 0; i < n; ++i)
    if (i % 4 != 0) {
      values.push_back(x[i]);
      rows.push_back(static_cast<int>(i));
    }
  const int pointers[2] = {0, static_cast<int>(values.size())};
  const std::int32_t sources[1] = {~0};
  PredictorSource sparse;
  sparse.columnSources = sources;
  sparse.numRows = n;
  sparse.numColumns = 1;
  sparse.cscColumnPointers = pointers;
  sparse.cscRowIndices = rows.data();
  sparse.cscValues = values.data();
  ColumnStore csc;
  built(csc.build(sparse, nullptr, 5u, false));
  bool sparseSound = csc.numCuts[0] == 5;
  for (double cut : csc.cutPoints[0]) sparseSound &= std::isfinite(cut);
  check(sparseSound,
        "uniform grid over a +-1e308 sparse column with zeros: 5 finite cuts");
  printf("ok: uniform grid over an overflowing span\n");
}

/// Both ways to count a word's bits agree with the library's.
static void testCountBits() {
  std::uint64_t word = 0x9E3779B97F4A7C15u;
  bool same = true;
  auto agrees = [&](std::uint64_t x) {
    same = same && sumBits(x) == std::popcount(x) &&
      countBits(x) == std::popcount(x);
  };
  agrees(0u);
  agrees(~std::uint64_t{0});
  for (int bit = 0; bit < 64; ++bit) {
    agrees(std::uint64_t{1} << bit);
    agrees((std::uint64_t{1} << bit) - 1u);
  }
  for (int k = 0; k < 1000; ++k) {
    word = word * 6364136223846793005u + 1442695040888963407u;
    agrees(word);
  }
  check(same, "a word's bits are counted as std::popcount counts them");
  printf("ok: counting a word's bits\n");
}

void runDataTests() {
  testUniformGridOverflow();
  testCodeThresholdBelow();
  testColumnStoreCodes();
  testColumnKindAxis();
  testOrderedFactorGrid();
  testOrderedFactorGridSurvivesMutation();
  testIngestionRefusals();
  testColumnStoreView();
  testColumnStoreColumnSubset();
  testColumnStoreLeafGather();
  testColumnStoreMutation();
  testCodeForOrdinalBoundaries();
  testSetCutPointsOrphan();
  testRequestedCutCount();
  testDistinctCutGrids();
  testDefaultRuleWeightedGaps();
  testRefreshDerivesAsCreation();
  testSplitPlacement();
  testQuantileCutPoints();
  testQuantileGridSpread();
  testMapOldCutPointsOntoNew();
  testMapOldCutPointsStarvedWeightedMerge();
  testMapOldCutPointsRowsHeldMerge();
  testMissingIngestion();
  testMissingFlagSticky();
  testColumnVariation();
  testLevelsSeen();
  testTransientBlockAssembly();
  testSparseTestColumnStore();
  testSparseCategoricalTestColumnStore();
  testPredictorViewEquivalence();
  testPredictorSourceReaders();
  testCodeChannelIngestion();
  testMixedStoreRetention();
  testTestStoreRetention();
  testViewOverCodedAndMixedParent();
  testSetDataRefusals();
  testSetDataStorages();
  testEmptyTestStore();
  testCountBits();
}
