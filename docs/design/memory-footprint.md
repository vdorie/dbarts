# Memory footprint

Status: VALIDATED against measured peak resident set size by
[benchmarks/R/memory-footprint.R](../../benchmarks/R/memory-footprint.R) on
arm64 macOS, first at 80ff32b4, again after the transient copies came out of
packaging, again once the follow-ons had moved the starting-sigma, ingestion
and leaf-cache rows, and again against
[benchmarks/baselines/memory-footprint-ac2ee27c.csv](../../benchmarks/baselines/memory-footprint-ac2ee27c.csv),
recorded once a fit held its draws once. Every one of the 30 grid cells falls
within max(10 pct, 20 MB) of the model and the median absolute relative
residual is 1.6 pct against a 5 pct limit. The worst cell is probit at
n = 1e5, p = 20, T = 200, 6.2 MB high against a 21.3 MB tolerance. Five
recordings were made of that code; the kept one ran on the quietest machine
(1-min loadavg 2.8). One, at a loadavg of 7, put a linear-leaf
cell 23.9 MB high against 20.0, a cell the last three read within 1 MB, so the
grid is scored on a quiet machine. Sixteen of
the thirty cells sit at n = 1e4, where a prediction of 20 to 60 MB is scored
against page-level allocator behavior a byte model cannot reach. "What the
measurement moved" records the rows the first run changed, "What the removal
moved" the rows the second did, "What the re-record moved" the row the third
did, and "What the single copy moved" the rows the fourth did.

The closed-form model of what a fit allocates, per component, in the units the
allocations have. Every byte count is read off the element type and the
allocation site, not measured. Symbols: n rows, p predictors, T trees per
forest, C chains, S kept draws, nTest test rows, K categories, q designated
leaf covariates, nnz sparse nonzeros, m the mean live node count of a tree (the
one non-derived input, below). Recurring widths, each confirmed by `sizeof` on
arm64: [`xint_t`](../../src/bartcore/data.hpp) 2,
[`index_t`](../../src/bartcore/data.hpp) 4, [`Node`](../../src/bartcore/tree.hpp)
56, [`FlatNode`](../../src/bartcore/tree.hpp) 24. No row differs by build mode:
the reference build re-associates draw-path kernels and allocates nothing
differently.

## The table

| component | symbol | scope | bytes/unit | units | exists when |
| --- | --- | --- | --- | --- | --- |
| train cut codes | [`CodeBlock::codes`](../../src/bartcore/data.hpp) under [`ColumnStore::train`](../../src/bartcore/data.hpp) | sampler | 2 | n*p | dense-stored columns (always, off CSC rank storage) |
| test cut codes | [`ColumnStore::test`](../../src/bartcore/data.hpp) | test row | 2 | nTest*p | a test set |
| cut grid | [`ColumnStore::cutPoints`](../../src/bartcore/data.hpp) | sampler | 8 | up to n.cuts (default 100) per numeric column | always |
| column metadata | [`ColumnStore::numCuts`](../../src/bartcore/data.hpp), [`ColumnStore::categoryCounts`](../../src/bartcore/data.hpp), [`ColumnSource`](../../src/bartcore/data.hpp) | sampler | ~70 per column per row set | p | always |
| sparse column | [`SparseColumnData`](../../src/bartcore/data.hpp) | sampler | 0.1875*n + 2*nnz | per rank-stored column, replacing its 2*n codes | a CSC column at or below 20 pct density |
| owned dense raw | [`ColumnStore::ownedDenseValues`](../../src/bartcore/data.hpp), [`ColumnStore::ownedTestValues`](../../src/bartcore/data.hpp) | sampler | 8 | n (nTest) per real dense-backed column | CSC/mixed build; test side on any test build |
| gathered leaf raw | [`ColumnStore::gatheredRawValues`](../../src/bartcore/data.hpp) and the leaf's standardized copy of it | sampler | 16, or 8 on a CSC/mixed build, which gathers none | n*q | a designated-covariate leaf (linear) |
| new rows' covariates | [`PredictScratch::covariates`](../../src/bartcore/chain.hpp) | predict call | 8 | 4096*q per thread that predicts, at most | the linear leaf |
| result of predict | [`allocPrediction`](../../src/R_interface_bartcore.cpp) | saved sample | 8 | m*L*S*C, m the new rows, and as much again for a variance forest's | a predict call |
| predict draw blocks | [`PredictScratch::draws`](../../src/bartcore/chain.hpp) | predict call | 8 | B*m*L per thread that predicts, between them an eighth of the S*C draws or one a thread, and at most 16 each | a fit's predict, not `$predict` |
| owned conditioning vectors | [`BartcoreHolder::ownedResponse`](../../src/bridge_core.hpp), [`BartcoreHolder::ownedWeights`](../../src/bridge_core.hpp), [`BartcoreHolder::ownedOffset`](../../src/bridge_core.hpp) | sampler | 8 | 3*n | always, sized in [`createHolder`](../../src/R_interface_bartcore.cpp) whether filled or not |
| owned test offset | [`BartcoreHolder::ownedTestOffset`](../../src/bridge_core.hpp) | test row | 8 | nTest | always, same site |
| leaf map | [`Forest::leafOf`](../../src/bartcore/combiner.hpp), a [`LeafMap`](../../src/bartcore/leaf_map.hpp), from [`Chain::initForestFitStorage`](../../src/bartcore/chain.hpp) | chain | 1, or 4 from the first tree of the forest past 256 nodes on | n*T per forest | always |
| dense tree fits | [`Forest::treeFits`](../../src/bartcore/combiner.hpp) | chain | 8 | n*T per forest | non-constant leaf, beside the leaf map |
| total fits | [`Forest::totalFits`](../../src/bartcore/combiner.hpp) | chain | 8 | n per forest | always |
| residual store | [`Forest::treeY`](../../src/bartcore/combiner.hpp) | chain | 8, or 4 under storage="single" | n per forest | always |
| single weights | [`PassWeights`](../../src/bartcore/rowpass.hpp), the weights as the passes over the rows read them | sampler; chain where a sweep or a forest changes them | 4 | n, whatever the forests | storage="single" and weights: the user's, or those of Student-t errors, logistic and nbinom latents, a variance forest or a basis |
| move scratch | [`RowScratch`](../../src/bartcore/tree_rows.hpp), two lists of rows lent to every tree of the chain in turn | chain | 4 | 2*n, whatever the forests | always |
| live trees | [`Tree::nodes`](../../src/bartcore/tree.hpp) | tree | 56 | T*m per forest, plus 296 per tree for the Tree object | always |
| live leaf values | [`Forest::muByTree`](../../src/bartcore/combiner.hpp) | tree | 8 | T*m per forest, plus 24 per tree | constant leaf |
| rescaled response | [`GaussianResponse::yRescaled_`](../../src/bartcore/model.hpp) | chain | 8 | n | gaussian, aft |
| latent channels | [`ProbitResponse::latents_`](../../src/bartcore/model.hpp) and its working twin | chain | 8 | 2*n | probit, ordinal, logistic, nbinom |
| rows of large totals | [`PolyaGammaResponse::precisions_`](../../src/bartcore/model.hpp), [`PolyaGammaResponse::read_`](../../src/bartcore/model.hpp) | chain | 8 | n, and n more from a read of the latents to the next sweep | logistic, nbinom with such a row |
| their latents | [`GammaRowSet::rows_`](../../src/bartcore/gammarows.hpp) | chain | 24 | the rows of large totals, up to twice as many as it grows | logistic, nbinom, multinomial with such a row |
| row mask | [`GaussianResponse::activeRows_`](../../src/bartcore/model.hpp), [`GaussianResponse::composite_`](../../src/bartcore/model.hpp) | chain | 8 | 2*n | an active-row mask installed |
| variance forest | [`VarianceForest::leafOf`](../../src/bartcore/chain.hpp), a [`LeafMap`](../../src/bartcore/leaf_map.hpp); its trees and leaf values are as a mean forest's | chain | 1, or 4 from the first of its trees past 256 nodes on | n*Tv | heteroscedastic |
| variance scratch | [`VarianceForest::combinedVariance`](../../src/bartcore/chain.hpp), [`VarianceForest::scaledSquares`](../../src/bartcore/chain.hpp) and the chain's mean weights | chain | 8 | 3*n, and n more ([`VarianceForest::rowCounts`](../../src/bartcore/chain.hpp)) where a precision weight or the mask is 0 | heteroscedastic |
| multinomial glue | [`MultinomialForestCombiner::above_`](../../src/bartcore/combiner.hpp), [`MultinomialForestCombiner::combined_`](../../src/bartcore/combiner.hpp) | chain | 8 | 2*n*K, plus n*K more under a category offset | multinomial; and every per-forest row above runs K times |
| ordinal cutpoints | [`OrdinalResponse::gamma_`](../../src/bartcore/model.hpp) | chain | 8 | 2*(K-1) | ordinal |
| test fits | [`Forest::totalTestFits`](../../src/bartcore/combiner.hpp), from [`Chain::resizeTestStorage`](../../src/bartcore/chain.hpp) | test row | 8 | nTest per forest per chain | a test set |
| test-row leaf map | [`Forest::testLeaves`](../../src/bartcore/combiner.hpp) and [`VarianceForest::testLeaves`](../../src/bartcore/chain.hpp), a [`TestLeafMap`](../../src/bartcore/test_leaf_map.hpp), from [`Chain::provideTestLeaves`](../../src/bartcore/chain.hpp) | test row | 1, or 4 as the leaf map's row has it | nTest*T per forest per chain, plus 1 per tree | a test set, once a run has recorded its fits |
| saved trees | [`Forest::savedTrees`](../../src/bartcore/combiner.hpp) | saved sample | 24 | S*T*m per forest per chain, plus about 40 per saved tree of vector object and allocator header | keepTrees |
| kept draws' other values | [`KeptDraws`](../../src/kept_draws.hpp) | saved sample | 8 | S*(3 + Q) per chain, Q the thresholds, or the amplitudes and the forests; as much again in a stored state | keepTrees |
| stored state trees | [`storeFlatTrees`](../../src/R_interface_bartcore.cpp) | saved sample | 13 (4 variable + 8 value + 1 flags) | T*m per forest per chain, plus 4 per tree; times S again under keepTrees | storeState called |
| result train channel | [`allocChannel`](../../src/R_interface_bartcore.cpp), [`installChannel`](../../src/R_interface_bartcore.cpp) | saved sample | 8 | n*L*S*C, L the reported locations (K for multinomial, else 1) | keepTrainingFits |
| result test channel | [`testExpr`](../../src/R_interface_bartcore.cpp), filled from [`Results::testFits`](../../src/bartcore/chain.hpp) | saved sample | 8 | nTest*L*S*C | a test set |
| result varcount | [`varcountExpr`](../../src/R_interface_bartcore.cpp), filled from [`Results::variableCounts`](../../src/bartcore/chain.hpp) | saved sample | 4 | p*F*S*C, F the forest axis | always |
| result sigma, k, thresholds, shape | [`sigmaExpr`](../../src/R_interface_bartcore.cpp), [`ordinalThresholdsExpr`](../../src/R_interface_bartcore.cpp), filled from [`Results::sigma`](../../src/bartcore/chain.hpp), [`Results::ordinalThresholds`](../../src/bartcore/chain.hpp) | saved sample | 8 | S*C each; (K-1)*S*C for ordinal thresholds | per family |
| result variance channel | [`varianceTrainExpr`](../../src/R_interface_bartcore.cpp), [`varianceTestExpr`](../../src/R_interface_bartcore.cpp) | saved sample | 8 | n*S*C, plus nTest*S*C | heteroscedastic |
| fit draw blocks | [`FitDraws`](../../src/fit_draws.hpp), and the engine's one draw a chain ([`Sampler::provideObserverScratch`](../../src/bartcore/sampler.hpp)) | chain | 8 | (B + 1)*(n + nTest)*L, B an eighth of S from 1 to 16; the other per-draw channels hold as much of their own width | a fit's run, not `$run` |
| ordinal probability array | [`ordinalCategoryProbabilities`](../../R/bart.R) | saved sample | 8 | n*K*S*C, beside the n*S*C latent channel | ordinal, built R-side |
| raw predictors, caller's | the matrix the caller passes | sampler | 8 | n*p | always, beside the store's 2*n*p codes |
| raw predictors, ingestion high-water | [`dbartsData`](../../R/data.R) | sampler | 8 | up to n*p, plus nTest*p | a copy where `subset` or a missing value drops a row; a matrix kept whole is held as the caller passed it, named or not. Measured per host and shape, not derived - see below |
| starting-sigma linear model | [`estimateSigmaFromLinearModel`](../../R/utility.R), [`residualStandardError`](../../R/utility.R) | sampler | 8 | twice 5 (p+2)^2 transiently, or twice 512 (p+2) more than its square where that is greater - the rows [`dbarts_linearModelSumOfSquares`](../../src/R_interface_linearModel.cpp) holds at once, p + 2 being the columns of the design with its intercept and the response, and the copy the last regression writes over; factors enter as indicator columns, which are a design of n*p made in R where the predictors hold one; under the sparse routine ([`sparseResidualStandardError`](../../R/utility.R)) the stored entries and two dense squares as wide as the columns left beside the widest factor | no number given as `sigest`, and the family estimates a residual sd (not binary, not a fixed residual scale) |
| leaf cache | [`LeafCache`](../../src/bartcore/leaf_cache.hpp), of a linear leaf's sums ([`LinearGaussianLeaf::heldSums_`](../../src/bartcore/model.hpp)) | chain | 8 | (q + 1)(q + 2) a leaf, and as much for each leaf a move proposes until its tree is drawn, and no more than 256 MiB over all chains | the linear leaf |
| linear-leaf pass scratch | [`LinearGaussianLeaf`](../../src/bartcore/model.hpp)'s `slots_` and `isIn_` | chain | 8 | q + 1 and up to 4 a node of the largest tree so far | the linear leaf |
| linear-leaf factor scratch | [`LinearGaussianLeaf`](../../src/bartcore/model.hpp)'s `factorScratch_` | chain | 8 | (n_leaf + q + 1)(q + 2) at the largest leaf below the switch so far, up to (n + q + 1)(q + 2) | the linear leaf, only once a leaf's relative ridge falls below theta* (k / scale near 1e-8 on tied leaves, or leaves of hundreds of thousands of rows); empty otherwise |
| fit-path warm-up | the R session itself | sampler | not a byte count | one-off: byte-compiling the fit closures and populating the S4 dispatch tables | the first fit of a session |
| ingestion transients | [`makeIndicatorModelMatrix`](../../R/data.R) | sampler | 8 | up to 2*n*p live at once - the model frame's columns and the numeric matrix built from them, before the store quantizes | the formula and data-frame doors |
| quantile collector | [`QuantileGrid`](../../src/bartcore/data.hpp)'s [`sortedUnique`](../../src/bartcore/data.hpp) | sampler | 8 | n reserved per column, one column at a time | usequants |
| retained sampler | [`keepSampler`](../../R/bart.R) | sampler | the whole engine total above | 1 | keepTrees or keepSampler |

The engine writes recorded draws straight into the R vectors the bridge
allocates, so no engine-side copy of any result channel exists. A sampler's
`$run` returns them as they are. A fit stores them the other way round, a
value's draws side by side, and its run writes them so: each chain keeps up to
sixteen draws and turns those ([`FitDraws`](../../src/fit_draws.hpp)), so a
prediction channel is held once beside a block a chain, on every family and
either setting of combineChains. The bridge sets the dimensions and the names
where it allocates the array, since setting either on an element of a list in
R copies it. Turning the finished array in place would hold as little and took
five times as long as a second array; a block of one draw took 1.4 times as
long as one of sixteen at n = 5e3, S = 500, C = 4.

Which INSTANT a total describes matters. Two compete: ingestion, where the
starting-sigma least squares is live, and the run, where the per-chain blocks
and the result channels are. The least squares frees its design before the
sampler takes its memory, so the peak is the larger of the two and not their
sum. The design is 8*n*(p + 1) bytes and the per-chain leaf maps n*T*C, so
the estimate sets the peak only where 8*p is past T*C. At n = 6e5, p = 100,
T = 75, C = 1, S = 5 on Linux, the peak above a named matrix's fit's start:

| x | `sigest` | before | now |
| --- | --- | --- | --- |
| filled in place, a column at a time | not given | 2105 MiB | 480 MiB |
| the same | given | 1220 MiB | 458 MiB |
| `matrix(runif(n * p), n)` | not given | 2270 MiB | 642 MiB |
| the same | given | 1365 MiB | 611 MiB |

The macOS allocator keeps a freed block's pages resident, so the estimate still
raises the audit's peak there, by 8.8 MB at p = 10, 24.2 at p = 20 and 39.6 at
p = 50 (n = 1e5, T = 200, S = 10, each the paired difference between the call
with and without `sigest`). The formula and
data-frame doors add their own model-frame transients on top; the audit
measures the matrix door, where they do not exist.

Two rows above are not byte counts and are measured per host rather than
derived, probed once per recording. The script reports each in its own column
beside the closed form, so the gate never hides behind them.

- The fit-path warm-up, 9.1 MB on this host: the R session's one-off growth
  from byte-compiling the fit closures and populating the S4 dispatch tables.
- The ingestion high-water of the predictor copies.
  [`dbartsData`](../../R/data.R) copies the caller's matrix only where a row
  is dropped, by `subset` or as incomplete, and a matrix kept whole, as the
  audit's cells are, is held as it came. What the probe reads above the
  caller's own matrix and response is what else ingestion allocates, the
  tests of the values above all.

Each allowance is the high-water of its OWN instant, and the model sums them,
which over-counts wherever a later instant recycles an earlier one's pages.

## The non-derived inputs

m, the mean live node count of a tree, is the one quantity not fixed by the
source. It enters the live-tree rows (negligible: 0.09 MB at T = 200, m = 8) and the
saved-tree and stored-state rows (where it is the whole term). The
current estimate is 3.8 at n = 2e3, growing slowly with n; the reference cases
below assume 8 at n >= 1e5. The audit measures it by summing the `tree.sizes`
blocks [`storeFlatTrees`](../../src/R_interface_bartcore.cpp) writes and
dividing by C*T: 5.73 at n = 2e4, T = 75, C = 2. That is a SHORT-RUN count -
the audit's cells run n.burn = 0, so the trees never reach their stationary
size - and so it neither confirms nor moves the reference cases' 8; it is a
lower bound on it. Two node counts exist and differ: the flattened
live count m that storeState and saved trees write, and the arena length
[`Tree::nodes`](../../src/bartcore/tree.hpp) holds. The arena only grows -
a death recycles its pair through [`freePairs`](../../src/bartcore/tree.hpp)
rather than shrinking the vector - so it is a high-water mark at or above the
live count, and 56*T*m is a LOWER bound on the live-tree row, not an upper one.
Step 2 can measure only the flattened count; the arena high-water is not
observable from R, and no channel reports it.

The leaf cache holds no rows. An entry is a leaf's cross-products and sums, or
its kernel, and the mark that names the set of rows it was made from
([`Node::rowsMark`](../../src/bartcore/tree.hpp)). A node has two while a move
proposes other rows for it, and an entry goes at its tree's draw where its node is
no longer a leaf of those rows, so what it holds is bounded by its budget alone and is
small for a linear leaf. Until 2026-12-27 a linear entry kept a copy of its
leaf's rows to be compared, 4*n a tree and chain, which was the largest single
term of such a fit after its own fits; "What the measurement moved" has how that
was found and pruned.

## Reference cases

MB is 1e6 bytes. Both are `bart` calls on the defaults except where named:
S = 500, C = 4 (case 1) are defaults, T = 200 is set. Gaussian, constant leaf,
no test set, keepTrees FALSE, dense matrix, m = 8.

Case 1: n = 1e5, p = 20, T = 200, C = 4, S = 500.

| component | scope | MB |
| --- | --- | --- |
| cut codes 2*n*p, cut grid 8*100*p | sampler | 4.02 |
| owned conditioning vectors 24*n | sampler | 2.40 |
| leaf map n*T | chain | 20.00 |
| total fits, residual, rescaled response 24*n | chain | 2.40 |
| move scratch 8*n | chain | 0.80 |
| live trees, leaf values, Tree objects | chain | 0.17 |
| per chain | | 23.37 |
| engine total, 4.02 + 2.40 + 4*23.37 | | 99.9 |
| x 8*n*p, y 8*n, sigma, varcount | R | 17.0 |
| yhat.train 8*n*S*C | R | 1600.0 |
| draw blocks 8*n*C*17 | R | 54.4 |
| peak, of which the engine is 6 pct | | 1771.3 |

Case 2: n = 1e6, p = 50, C = 1, everything else as above.

| component | scope | MB |
| --- | --- | --- |
| cut codes and cut grid | sampler | 100.04 |
| owned conditioning vectors 24*n | sampler | 24.00 |
| leaf map n*T | chain | 200.00 |
| total fits, residual, rescaled response 24*n | chain | 24.00 |
| move scratch 8*n | chain | 8.00 |
| live trees, leaf values, Tree objects | chain | 0.17 |
| per chain | | 232.17 |
| engine total | | 356.2 |
| x 8*n*p, y, sigma, varcount | R | 408.1 |
| yhat.train 8*n*S | R | 4000.0 |
| draw blocks 8*n*17 | R | 136.0 |
| peak, of which the engine is 7 pct | | 4900.3 |

Both cases were measured on this host while packaging held three arrays and
then two, each as a single `bart` call under `/usr/bin/time -l` with
n.burn = 0 and `sigest` supplied: 5847.0 MB and then 4234.8 in case 1, 15172.7
and then 11161.5 in case 2, each drop one whole prediction array to within
12 MB. Neither has been measured since the last copy went; "What the single
copy moved" has the grid. Those runs, and the grid, held four bytes to a leaf and a list of rows for
every tree, 8*n*T a chain where there is 1 now.

What the lists took was measured on this host as they went (2026-12-27), as the
peak footprint of a sampler built and swept three times, p = 5, medians of 3:

| n | T | C | leaf | with lists | without |
| --- | --- | --- | --- | --- | --- |
| 1e5 | 200 | 1 | constant | 204.7 | 124.6 |
| 1e5 | 200 | 4 | constant | 515.8 | 200.0 |
| 1e6 | 75 | 1 | constant | 688.6 | 388.3 |
| 1e6 | 200 | 1 | constant | 1313.5 | 513.6 |
| 1e5 | 200 | 1, and 1e5 test rows | constant | 237.9 | 157.9 |
| 1e5 | 200 | 1 | linear, q = 1 | 432.1 | 291.2 |
| 1e5 | 75, and 40 variance trees | 1 | constant | 194.5 | 164.2 |

From T = 75 to 200 a tree takes 1.0 byte a row, 5.0 with lists, and from C = 1
to 4 at 1e6 rows and 75 trees a chain takes 107 a row, 75 of them the map.

The variance trees kept their lists then, and a factor a row beside them. With a
map in place of both the last row takes 115.0 MB (2026-12-31). At 1e5 rows, 75
trees and 200 variance trees a sampler takes 135.2 MB and took 357.0, against
114.0 with no variance forest.

Two channels carry no row above, both owed once
[6. Memory consequence](per-draw-callbacks.md#6-memory-consequence)'s
`keepFits = FALSE` argues from their absence: a heteroscedastic fit's
variance channel is one more n*S*C array, the same size as `yhat.train`'s own
single copy - 1600.0 MB at case 1's shape, 4000.0 MB at case 2's; a BCF fit's
per-forest fits channel is n*F*S*C at F = 2 forests (mu and tau), twice
that - 3200.0 MB and 8000.0 MB. Both are the formula alone, not measured on
an actual heteroscedastic or BCF fit; the run writes both channels as it
writes `yhat.train`, so each is held once beside its blocks.

What the consuming arcs read off this: the three owned conditioning vectors
plus the test offset (dec-B87, [docs/decisions.md](../decisions.md)) are
24*n + 8*nTest, 2.4 MB in case 1 (2.4 pct of the engine) and 24.0 MB in case 2
(6.7 pct); one more chain costs the per-chain line, 23.4 MB and 232.2 MB,
keepTrees costs 24*S*T*m + 40*S*T = 23.2 MB per chain in both. The cost of one
more thread inside a chain is a FORWARD claim this note does not make:
within-chain threading is not in the tree, and dec-B89's arc measures it.

## Where this disagrees with the plan's Context

- The four owned conditioning vectors are NOT confined to the data-handle path
  today: [`createHolder`](../../src/R_interface_bartcore.cpp) sizes all four
  unconditionally on the ordinary creation route, so they are already in the
  baseline rather than added by dec-B87, and the total is 3*8*n + 8*nTest,
  not 4*8*n. The reference-case engine totals rise by that amount.
- The per-chain block was 163.0 MB, not 162.5, with four bytes to a leaf: the move scratch's high-water
  4*n and the per-tree Tree/muByTree objects are real and were unlisted.
- dec-B104's "about 2.8 times the training predictions" is FIXTURE-SPECIFIC,
  and the disagreement is with that decision's wording alone (the plan's step 4
  already carries the caveat). What storeState writes under keepTrees is
  13*T*m per chain per saved draw against an 8*n*S*C prediction array, so the
  ratio is 13*T*m/(8*n) = 2600/n at T = 200 and m = 8: it crosses 2.8 near
  n = 930 and falls like 1/n, reaching 0.03 in case 1. Its provenance is the
  auto-store that fired only for keepTrees fits, gated on keepTrees, so the
  ratio was measured on a review fixture's small n; the concatenated per-forest
  vectors storeState writes were already the layout then, so small n is the
  whole explanation and R list overhead is not part of it. That auto-store is
  gone, reverted by dec-B33 and confirmed by dec-B104. retired:
  [R/bart.R:144-150](https://github.com/vdorie/dbarts/blob/6c740a41e5bb7da90d2e58494e8f622e8131ce87/R/bart.R#L144-L150)
  The audit anchors the arithmetic: at n = 2e4, T = 75, m = 5.73, C = 2 and
  S = 100 one draw's stored state is 0.00035 of the run's whole prediction
  array (13*T*m/(8*n*S)) and 0.035 of a single draw's (13*T*m/(8*n)). Neither
  reaches 2.8 anywhere but at n in the hundreds, so the manual carries the
  per-draw form with its condition and not the decision's bare number.

## What the measurement moved

The run at 80ff32b4 changed five rows and added none that a byte count
could have been read off without it.

- The single raw-predictor row split in two. The caller's own matrix, 8*n*p,
  is derived; the copies [`dbartsData`](../../R/data.R) makes on top of it -
  the persistent subset copy and, when a row is dropped, a transient
  complete-cases copy (taken unconditionally until this arc) - are a
  measured allowance, because the derived bound is an upper bound on how
  much of them survives to the peak. The measured p slope of the fit's peak
  runs 14.9 to 30.0 bytes per n*p depending on the pair, straddling the 18 a
  two-copy model gives and the 26 a three-copy one does; the single-copy
  model the note started with gave 10 and was wrong everywhere.
- The starting-sigma linear model is a new row and, on a short run with no
  `sigest`, the largest single R-side term. It is a least-squares fit over
  the whole design, not a sampler allocation, which is why the audit's cells
  supply `sigest` and price it on a paired excursion instead. It was `lm`
  when the row was written, at about 4*n*(p+1) for the model frame, the na
  filter, the model matrix and the QR; it is now the QR alone, over a design
  matrix built directly (below).
- The leaf statistics cache is a new row and was the largest single term of
  a designated-covariate fit: 276 MB at n = 1e5, T = 200, C = 1, where the
  whole rest of the fit is 350 MB. Without it the linear cell missed by
  274 MB, the only cell that missed at all. The first formula tried, 4*n per
  cached NODE, was wrong and only looked right because it saturated the
  256 MiB budget; leaf memberships partition the observations, so the live
  lists are at most 4*n per tree, and what made the cache large was retained
  vector capacity across an arena-indexed store that was never pruned. The
  budget counts the live lists only and bound no cell measured. The prune
  above took the row to one partition per tree and the cell's peak RSS from
  689.0 MB to 518.2 MB.
- Gathered leaf raw doubled, 8*n*q to 16*n*q: the leaf keeps its own
  standardized copy beside the store's gather.
- Two rows are not byte counts at all and are measured per host: the
  fit-path warm-up and the ingestion high-water. Naming them, and reporting
  each in its own column beside the closed form, is the honest form; folding
  them into a per-unit coefficient would have hidden R-collector effects
  inside an allocation model. A third, the training-fit mean's collector
  churn, was carried while the mean went through `apply`, came out with it
  and is back as a coefficient (below).

Nothing in the engine's own rows moved. The n*T pair measured 8.02 to 8.06
bytes per n*T under a constant leaf across every cell, against the derived
8, and the per-chain and per-sampler rows carried the chain excursion to
within 2 pct.

## What the removal moved

The second ranked row landed inside this arc, and it moved three rows of the
model above.

- The transient-copy rows lost their extra copy and their conditional. The
  combined-chain reshape is one `aperm` whose flattening is a `dim<-`, and
  the posterior mean is reduced over the returned layout, where an
  observation's draws are one contiguous slab. Measured on the duplicates
  probe at a 32 MB channel, the reshape's heap high-water went from 2.00
  times the array to 1.01 and the mean's from 2.48 to 1.47 - each exactly one
  array apart.
- The order the mean sums in is what fixes where the reduction can live.
  `mean()` adds in the order it is handed and applies a second correction
  pass over the same order, so a reduction over the engine's
  observation-major array would change the last bits of every reported mean.
  Reducing after the permutation keeps them identical, which is what lets the
  removal be gated by comparing whole packaged fits.
- The collector-churn allowance came out of the model, on the evidence that
  scoring the grid with it kept gave an 8.6 pct median absolute relative
  residual against a 5 pct limit with every residual negative, and 4.2 pct
  either side of zero without it. That evidence was confounded and the row is
  back; "What the re-record moved" has it.

## What the re-record moved

The recording at 9171ff64 prices the three follow-on rows, and scoring it
brought one row back.

- The ingestion allowance halved, 2.1 to 2.4 copies of 8*n*p down to 1.05 to
  1.45, which is the transient complete-cases copy leaving the probe. The
  fit's own peak did not follow it down everywhere: at n = 1e5, p = 20 the
  probe fell 18.2 MB and the cell fell 4.1, while at n = 1e5, p = 50 the
  probe fell 41.1 and the cell fell 39.4. Whether a transient's pages are
  still resident at packaging was never a byte count, and the allowance had
  been standing in for a row that is.
- That row is the posterior-mean reduction's churn, dropped when `apply` was
  replaced. The reduction that replaced it churns less, not too little to
  resolve: the same cell reads 250.8 MB gaussian and 232.9 MB probit at
  n = 1e5, p = 20, T = 200, C = 1, S = 10, and 303.4 against 304.8 under
  `keepTrainingFits = FALSE`, which drops the training channel and its
  posterior mean together. The 17.9 MB is the mean's, and probit takes none
  because it reports none. The removal looked right against the grid because
  the ingestion allowance was over-counting by about the same amount at the
  cells that decided it; with the ingestion allowance honest, the three
  n = 1e5, p = 20 gaussian cells missed the tolerance by 22.9, 23.3 and
  23.3 MB and nothing else did.
- Restored at 180 bytes per reduced observation to a 20 MB ceiling, the grid
  scores 3.7 pct with no cell outside, against 2.8 pct with three cells
  outside. The median rose because the n = 1e4 cells turn from about 0.4 MB
  under to about 1.4 MB over, which is a megabyte and a half read against a
  20 to 50 MB prediction; the per-cell gate is what moved.
- No engine row moved. The leaf-cache multiplier the prune took from 3.2 to
  1.1 levels holds over the grid's two linear cells: 9.4 MB high at T = 200
  and 0.7 MB low at T = 75, against tolerances of 41.9 and 21.4 MB.

## What the single copy moved

A fit's run writes its draws in the order the fit stores them, a matrix kept
whole is not copied for its column names, and the starting-sigma least squares
decomposes one design outside R's heap.

- The two transient-copy rows became the draw blocks' row, 17 draws a chain
  at most where a whole array stood.
- The posterior means are `colMeans` over the returned array, which allocates
  its result alone, so the churn row and its measured coefficient are gone.
  `colMeans` sums in one pass, in C's long double, a plain double on arm64,
  where `mean()` corrects its sum in a second, so a mean can differ in its
  last digits.
- The ingestion bound fell from 8*n*p to nothing on a matrix kept whole. The
  copy had been made to assign the matrix the attributes it already carried.

- A column's distinct values were taken for every predictor, to refuse a fit in
  which each holds one value: 69 MB of garbage at n = 1e5, p = 20, which had
  arrived after the third recording and which no row held. The check now stops
  at the first column that varies.
- The look for an infinite predictor before the regression took each column
  through a copy and two logicals, 32 MB of garbage at that shape. How much of
  it the collector had left at the peak hung on the heap's history, so the same
  fit read 533 MiB or 1096 at n = 6e5, p = 100 by how the caller had made x. It
  now reads the matrix in place.
- The same script on the code before these read 14 cells outside the tolerance.
  At n = 1e5, p = 20, T = 200, C = 1 the cell fell from 291.6 MB to 212.3 at
  S = 10 and from 559.1 to 388.4 at S = 200, and at n = 1e6 from 2257.8 to
  2045.4.

## The largest avoidable allocations, ranked

By bytes saved per line of change, at the two reference cases. The key is
UNCONDITIONAL value first: the two rows that pay at the reference cases as
they stand lead, and the rows below them are ordered by bytes per line within
their condition, which the recommendation column names. Everything below the
second row is its own TODO entry rather than a change in this arc.

| item | saved, case 1 | saved, case 2 | change | recommendation |
| --- | --- | --- | --- | --- |
| name `keepTrainingFits = FALSE` (legacy `keeptrainfits`) in the manual as the large-n lever | 3200 MB | 8000 MB | one sentence | taken, in the manual's Memory section; the figures are the two live copies, down from three |
| take the column means over the returned layout and build that layout in one permutation, so neither extra copy exists | 1600 MB | 4000 MB | the R reshape and mean | TAKEN, measured 1612.2 MB and 4011.2 MB |
| write the draws in the returned layout as the run makes them, so the last copy goes too | 1546 MB | 3864 MB | a draw observer in the bridge ([`FitDraws`](../../src/fit_draws.hpp)) | TAKEN: 1600 and 4000 MB of copy for 54.4 and 136.0 of blocks. Finishing a fit is faster by the copy and by the means |
| drop the transient complete-cases copy of the predictor matrix when nothing is missing | 16 MB | 400 MB | one branch in [`dbartsData`](../../R/data.R) | TAKEN, one guard in [`dbartsData`](../../R/data.R): the row selection runs only when a row is actually dropped. Measured at n = 1e5, p = 50, T = 200, S = 10 with `sigest` supplied, 410.0 MB to 367.6 MB - 42.4 MB against the derived 8*n*p of 40.0 |
| prune the leaf statistics cache, or bound it by resident bytes rather than by tracked member bytes | 0 (constant leaf) | 0 (constant leaf) | the store and the draw | TAKEN, as the prune: a tree's draw let go of the slots that were not live leaves, and the store of a cross-product (retired: [`storeCrossproduct`](../../src/bartcore/model.hpp)) capped its room at twice the leaf's rows. CONDITIONAL on a designated-covariate leaf, where the cache was 4*n per arena level per tree per chain and became one partition per tree; since 2026-12-27 it holds no rows, and only the letting go remains ([`LeafCache::dropAllButLeaves`](../../src/bartcore/leaf_cache.hpp)). Measured at n = 1e5, T = 200, C = 1 on the linear leaf: peak RSS 689.0 MB to 518.2 MB, member lists 248.3 MB to 86.1 MB, the fit 1.8 pct slower on the same cell. The honest-budget alternative was declined: it would have refused entries at a ceiling the cache was already near instead of giving the bytes back |
| a cheaper starting sigma than an `lm` over the whole design | 0 today (packaging peaks higher) | 0 today | a few lines in [`estimateSigmaFromLinearModel`](../../R/utility.R) | TAKEN, in two steps: [`residualStandardError`](../../R/utility.R) called the QR routine `lm` calls on the design matrix `model.matrix` would have built, with no model frame and no second design; it now reduces the rows a block at a time to as many as there are columns, with no copy of the design, and its estimate is `lm`'s to rounding. The figures are the first step's. Measured at n = 1e5, T = 200, S = 10 with no `sigest`: 348.9 to 318.5 MB at p = 10, 411.8 to 357.3 MB at p = 20, 588.5 to 511.2 MB at p = 50. Zero at either reference case, which supplies `sigest` |
| a flat arena for saved trees instead of a vector per tree (keepTrees only) | 4 MB/chain at keepTrees TRUE | 4 MB/chain at keepTrees TRUE | one engine struct | own TODO entry, post-release |
| drop the raw x when no mutation surface is in use | 16 MB | 400 MB | ingestion and predict both touched | not recommended; re-quantization needs it |
| leafOf in one byte, four from the first tree past 256 nodes on | 60 MB/chain | 600 MB/chain | [`LeafMap`](../../src/bartcore/leaf_map.hpp) | TAKEN (dec-B1030). Two bytes, with a refusal past 65535 nodes, were declined by measurement before it |
| no list of rows for a mean tree, its rows read off the leaf map | 80 MB/chain | 800 MB/chain | [`MappedRows`](../../src/bartcore/tree_rows.hpp), and the moves over it | TAKEN, for every leaf: a linear leaf's cache, keyed by a mark in place of its rows, gives up as much again. The variance forest followed, at 1 byte a row a tree where it had 12 |

What the consuming arcs take from this. Within-chain threading (dec-B89,
[docs/decisions.md](../decisions.md)) weighs the per-chain block, 23.4 MB in
case 1 and 232.2 MB in case 2, against a per-thread block this note contains
no row for at all: no allocation here is indexed by thread, so at large n
threads inside a chain are the cheap parallelism and chains are the expensive
one. The header arc (dec-B87) takes its owned conditioning vectors as a share
of the per-sampler total: 24*n + 8*nTest is 2.4 MB of case 1's 99.9 MB engine
(2.4 pct) and 24.0 MB of case 2's 356.2 MB (6.7 pct), and the measurement
leaves both unchanged - the rows the audit moved are all R-side or leaf-model
rows, none of them on the conditioning path.
