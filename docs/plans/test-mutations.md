# test-mutations: at(), test rows stated as the training rows with a difference

Status: S1 and S1L LANDED 2026-12-28 (3a5690748, dec-A760); S2 LANDED 2027-01-01 (79f959799, dec-A813; [Landing note, S2](#landing-note-s2)); S3 open. The surface rule as built is in
[at.md](../design/at.md), which holds where this plan differs from it.

Planned 2026-12-13 on main 0db6eb9cb; revised the same day from its blind critique (sound with
changes; scratch/tm-crit/report.md, [Critique and revision](#critique-and-revision)); the four calls a user sees
ruled by the maintainer the same day (dec-B941 to dec-B944, [Calls ruled by the
maintainer](#calls-ruled-by-the-maintainer)). The surface is ruled (dec-B906 to dec-B909,
dec-B941 to dec-B944); the rest are planner's calls with their alternatives. All four slices land in 1.0-0
(dec-B1055). The code it cites is of 2026-12-13, and some of it has moved since: check each slice's premises on
main before its build. Amended 2026-12-27: gp leaves are out of the package (dec-B1098), and the slices below no
longer have an arm for them.

agent: S1 one sonnet implementer and one sonnet reviewer; S1L, S2 and S3 one opus implementer each and one opus
reviewer each who runs the mutants under each slice.
rng: NONE in every slice: nothing new draws a random number. Training draws are bitwise unchanged at every commit.
Values for an at() object equal predict on the hand-built stacked rows: bitwise in S1; to rounding on saved-tree
replays after S2 (dec-B786), predictive draws at a seed then equal to rounding too; S3's in-run test fits bitwise
equal to a materialized test set. A linked test
offset after a training-offset change equals recomputing the offset to rounding (S1L).
window: none owed; at() is new and 0.9-34 had nothing like it. pdbart's values move by rounding (S2), and by more
where the offset reads the variable being set and rows are drawn, weighted out or dropped, which was wrong
(dec-A814). Its predictive draws at a seed move too, since their noise is drawn in the pieces of the grid; 0.9-34's
pdbart drew none.
budget: about 6,200 written lines over four slices, about 10,600 if they overrun as approximate-draws S1 did (1.7
times); about 65 agent-hours; [Cost](#cost).

## Goal

A user states test rows as "these rows, with these variables changed": `predict(fit, at(z = list(0, 1)))`,
`bart(..., test = at(z = 1 - z))`, `survivalProbabilities(fit, times = 5, newdata = at(trt = list(0, 1)))`, a
sampler's `$setTestPredictor(at(x = as.list(g)))`. Every value equals predict on the rows built by hand, stacked
setting after setting, reshaped to the door's margins plus one labeled settings margin. The engine routes once the
trees that split on no changed column, and in a running sampler whose base is its training rows, the test rows
follow every predictor change and untouched trees cost a leaf lookup. pdbart and pd2bart keep their calls and
results and run on the new path; the four pdbart board items each become a smaller build on it and stay open.

## Context

Premises below were read on main 0db6eb9cb or run on scratch/libs/tmut (main 160ada1b5, shipped mode; the R and
engine files these premises touch have not changed in ways that bear on them since). Probes are in
scratch/tm-plan/probes; marked [ran] (by me), [read] (the source, by me) or [panel] (scratch/tm-panel, not rerun).
The critic's premises I build on I reran (r1, r2, r4 are copies of its q1, q2, q4).

Today's shapes and routes:

- `predict` gives draws x rows; `combineChains = FALSE` chains x draws x rows; `fit$yhat.test` and
  `extract(fit, sample = "test")` draws x test rows; a sampler's `$run()$test` rows x samples, x chains with
  several, and `$predict` rows x samples [ran, p1-shapes.R]. `ci.level` gives rows x 3 (est, ci.lower, ci.upper),
  K-widened channels rows x K x 3 ([`posteriorInterval`](../../R/generics.R)) [read].
- Predictive noise is drawn in R over the expected-value array, in its element order
  ([`predict.bart`](../../R/generics.R)) [read]. So draws x rows x settings, as `dim<-` of the stacked draws x
  (rows x settings), draws the stacked call's noise at a seed; a multinomial draws x rows x K x settings is an
  `aperm` of the stacked layout and must be drawn before it.
- Saved-tree replay: [`Sampler::predictColumns`](../../src/bartcore/sampler.hpp) fans (chain, draw) slabs out
  through [`fanOutPredictSlabs`](../../src/bartcore/sampler.hpp); each slab zeroes the rows and adds each tree in
  tree order (`Chain::predictFromSavedSample`). Every raw read goes through a
  `Columns` type (`DenseColumns`,
  [`PredictorSourceColumns`](../../src/bartcore/data.hpp)), whose comment names the seam: "a source that maps store
  columns onto other storage substitutes here without a second code path" [read].
- In-run test fits: computed only on recorded sweeps; each tree's draw routes every test row
  (`routeTestRows` in
  [`Chain::sampleParametersAndSetFits`](../../src/bartcore/chain.hpp)) and adds into `totalTestFits` in tree
  order. Every test descent reads codes through
  `ColumnStore::testCodeAt` (tree descent, the variance forest's
  [`Chain::refreshVarianceTestFits`](../../src/bartcore/chain.hpp)) [read]. The constant leaf keeps each training
  row's leaf in `leafOf` ([`Forest`](../../src/bartcore/combiner.hpp)), current after each move; every training
  row stays in the partition under zero weight and `setActiveRows` [panel: synthesis section 4, read there].
  [`Tree::findBottomNodeForObservation`](../../src/bartcore/tree.hpp) already descends a training row with one
  column's code overridden [read]. A training row's code and a test row's code for the same raw value come from the
  same quantizer, `ColumnStore::codeFor`, for dense and sparse columns [critic, read; the factor test build not read].
- A row's fit is not the same quantity on every route [ran]: on the linear leaf the training fit and predict at the
  same row differ by 1e-15 relative; on the constant leaf the training totals are not bitwise
  predict's either, since they are kept by difference updates. So a per-tree shortcut must take each tree's own leaf
  value, never the training total.
- Offsets: no test offset of an ordinary test set follows the training offset (dec-B975): `offset.test = offset`
  gives it a starting value, `$setOffset` and the C API's
  [`dbarts_sampler_setOffset`](../../inst/include/dbarts/dbarts.h) move the training offset alone and
  `$setTestOffset` the test one, so nothing in the package links the two until S1L. A formula term evaluated on
  flipped test rows (`offset(5 * z)`, test = the data with z flipped) gives the test rows 5 * (1 - z) and does not
  follow `$setOffset` [ran, p1-shapes.R]. A numeric `offset.test` adds to the
  `offset()` terms evaluated on the test rows, and an `offset.test` expression is evaluated in the test rows
  [ran, r2-offsets.R]. A base offset plus a delta is not bitwise the re-evaluated offset: (o + 5 zb) + (5 zs - 5 zb)
  differs from o + 5 zs [ran, r2-offsets.R].
- Formulas: dbarts refuses interaction terms (`a:b`, `a * b`) in a formula [ran, r2-offsets.R]; a fit stores its
  terms and offset expression with no environment, "every other name is fixed at its value when fitting, so a fit
  carries no frame of the function that made it" ([`dbarts`](../../man/dbarts.Rd)) [read].
- The data object's `x.test` is read about 61 times in R/ [ran, grep], among them the hazard expansion's
  `n.test = NROW(data@x.test)` and the test-offset paths of `$setOffset` and `$setTestOffset`. A hazard fit's test
  rows are every subject at every period, period-major, while its training rows are the at-risk periods only
  ([`expandDiscreteTimeHazard`](../../R/dbarts.R)) [critic, read].
- pdbart: [`pdbart.setVariables`](../../R/partialDependence.R) copies the rows per grid value;
  [`pdbart.fitDrawsAt`](../../R/partialDependence.R) predicts each copy; without saved trees
  [`pdbart.drawsAt`](../../R/partialDependence.R) stacks the copies as test rows and runs again; the hazard route
  builds person-period rows in R ([`pdbart.hazardDrawsAt`](../../R/partialDependence.R)). 0.9-34's pdbart did the
  same: `x.test <- sampler$data@x; x.test[, xind[j]] <- levs[[j]][i]`, then `sampler$predict(x.test)` or
  `rbind` into `setTestPredictor` [ran on scratch/libs/cran, p3-cran.R]. No snapshot file
  (`test-reproducibility-*.R`) calls pdbart [read].
- Tree shares: each variable was split on by 5% to 27% of trees in 75-tree, 10-predictor probe fits, about 1.5
  internal nodes a tree; a hazard fit's period column by 23% to 33% [panel: all four designers ran it]. The panel's
  speedups are projections; the board item owes an x86 timing before engine work.
- R semantics [ran, p2-semantics.R, r1-base.R]: `mutate()` evaluates its arguments in order, each seeing the
  earlier ones' new values, `transform()` reads every argument in the original rows; `transform(d, z = 0:1)`
  recycles 0:1 down the rows; `$` on a data frame partially matches a name silently, `$` on an environment returns
  NULL for a missing name rather than an error; `as.list(quantile(x, 1:19/20))` on a binary x holds 2 distinct
  values and on values 1 to 5 holds 5 or 6 of 19 by sample (a type-7 quantile can fall between two values, 2.6
  [ran, m4-main.R]), its names `"5%"`, `"10%"`, ... always distinct; `as.character()` gives 0.1 + 0.2 and 0.3 the
  same label; an array may carry repeated dimnames, indexing by one returning the first.
  Base R and the recommended packages export no `at`; 0.9-34 had none.
- Outside names [ran, m1-main.R, m1-cran.R, m1-aes.R]: a dbarts fit fixes a formula's outside names at fit time,
  functions as values among them ([`storeExpression`](../../R/data.R)); lm and 0.9-34's `bart2` read the
  formula's environment at each predict; formulas and ggplot2 `aes()` objects made in a for loop all read the loop
  variable's last value. scratch/tm-plan/m-premises.md lists these and the premises behind dec-B942 to dec-B944.
- C API: `dbarts_sampler_numTestObservations` and the run's test channel are
  flat; the C API has no predictor setter [read].

Design sources: the panel (scratch/tm-panel/: engine, user, api and bayes designs, synthesis/synthesis.md and
decisions.md); the first note (scratch/test-mutations/design.md); C40 (scratch/close-out-2026-12-11/check/C40.md);
the critique (scratch/tm-crit/report.md). pdbart's design: [pdbart-on-bart.md](../design/pdbart-on-bart.md).

## Ruled

- dec-B906: the constructor is `at()`.
- dec-B907: a fit-level result has the door's margins plus one settings margin, last, labeled, kept at length 1:
  draws x rows x settings; chains x draws x rows x settings; multinomial draws x rows x categories x settings;
  survival draws x times x rows x settings. Crossed variables share the margin, labeled like `"x1 = 0.2, x2 = 3"`,
  the first varying fastest, as in pd2bart. Read literally, `ci.level` gives rows x 3 x settings.
- dec-B908: a sampler's `$run()$test` and its other test results are rows x settings x samples; the C API keeps its
  flat count, converted in the bridge.
- dec-B909: a value is a bare expression evaluated in the base rows as `mutate()` reads it, one value per row, a
  single value recycling; settings applied to every row are a list (`at(z = list(0, 1))`,
  `at(x = as.list(quantile(x, 1:19/20)))`, `at(dose = list(observed = dose, plus10 = 1.1 * dose))`). "As
  `mutate()` reads it" rules the order: arguments are evaluated in turn, each seeing the earlier ones' changes. The
  exact marker and the pronouns are this plan's calls. Evaluated after subset and na.action, and again when a
  sampler's training rows change.
- Offsets: dec-B211 ("Add each row's offset before averaging") and dec-B217 ("Follow predict, with no new
  argument"): an offset expression or `offset()` term is evaluated on the new rows, a plain-vector offset applies
  to the rows it was given for and to no others, whatever their number (dec-B976). dec-B900 is a constraint, not this
  plan's rule: if stan4bart's `treatment =` is ever routed through `test = at(...)`, that route must keep dec-B900's
  result (the formula's offset() terms and an offset expression naming data columns evaluated on the flipped data, a
  vector offset the fit's, offset_test adding to it).
- dec-B941: at() looks up the names in its expressions that are not columns when it is written and keeps their
  values; columns of the rows it is used in still win; a name that did not exist when at() was written is refused at
  use; a function the user wrote is refused in an at() that a fit or sampler stores, as in a formula.
- dec-B942: a running sampler's at() test offset follows every training-offset change, from R, through the C API
  or by a sweep hook: the engine keeps each setting's change to the offset terms and adds it whenever the training
  offset is written. Settles C40's open S9.
- dec-B975: an ordinary test offset starts from the fit's and is never linked to it; each setter, in R and in C,
  changes only the offset it names. at() test rows over the training rows are the one exception, dec-B942's, since
  they are training rows by definition.
- dec-B976: a plain-vector offset, or a multinomial fit's offset matrix, is never copied onto other rows: a test
  set beside it without `offset.test`, and predict on new rows without `offset`, stop. at() without `data =` names
  the fit's own rows, so it keeps each base row's own value; at() with `data =` is other rows and stops.
- dec-B943: at() refuses, with an error naming it, a variable the fit or sampler it is used with does not use (in
  no part of its formula, offset, weights or a forest's basis).
- dec-B944: at() refuses settings of one variable whose labels repeat, with an error naming the label and asking
  for names; settings with equal values and distinct labels each keep their slice; pdbart, labeling its own
  settings, keeps its behavior.
- Standing: transform per row, average last (dec-B210, dec-B223); exact tests never constrain efficient computation
  (dec-B786); counting from 0 in C and C++ and from 1 in R (dec-B931), which binds any later C settings index; data
  slots are read-only (dec-B554); no size caps (the help states rows x settings x draws).
- Not this plan's: stan4bart's `treatment =` and its deprecation (the maintainer's call); bartCause's adoption
  (the board item "Predict treatment effects at new rows without going down each tree twice");
  bartc-continuous-treatment-effects (dec-B933), which at() serves through shift settings such as
  `at(dose = list(observed = dose, plus10 = 1.1 * dose))`.

## Design

### The meaning, one rule

An at() object is a base (rows) and an ordered list of named expressions. At a door it resolves to settings; the
result is the door's result for the stacked rows (base rows at setting 1, then at setting 2, ...), reshaped so the
settings margin is last. That one rule settles offsets, weights, bases, factors, missing values, rbart's grouping
variable (answered as `predict.rbart` answers a newdata group), every family and predictive draws: each is what
predict does at those rows. Three places have no predict analog and are ruled: when outside names are read
(dec-B941), a live sampler's offset after an offset change (dec-B942) and a name the fit does not read (dec-B943).

### The constructor

`at(..., data = NULL)`; `data` after the dots so it is matched only by full name: `at(d = 1)` sets d [ran, a mock of
the capture in p4-capture.R]. The value is a small S3 object of class `dbartsAt` holding the captured expressions,
the values of their outside names read when at() is written (dec-B941, P20), `data` (forced when written), and no
environment; `print` shows the expressions and the base. The expressions are evaluated only when a door resolves
the object, because only the door knows the rows; programmatic use goes through `do.call(at, list(z = quote(1 -
z)))` [ran, p4-capture.R], whose outside names are read in `do.call`'s caller.

Outside names (dec-B941, P20). When at() runs it walks each expression's names (`all.names()`, so `d` and `shift`
in `shift(x) + d` alike) and reads each from where at() was called, with inheritance: a value is kept as it is
(R shares it until either copy is modified); a function is kept as the function itself, as
[`storeExpression`](../../R/data.R) does for a formula; a name found nowhere is recorded as absent. At resolution the mask is the setting's rows over the kept
values, over nothing: a column wins over a kept value of the same name, and a name that is neither a column nor
kept is refused before anything runs ("'d' did not exist when at() was written"). A door that stores the object
(`test =` of `bart`, `rbart_vi`, `dbartsData` and `dbarts`, `$setTestPredictor`, `$setTestPredictorAndOffset`)
keeps a function of the user's with it (dec-B1135).

Resolution (R, one internal function every door calls):

1. Base rows. `data` given: coded as that door codes `newdata`. `NULL`: the door's own rows after subset and
   na.action; for `survivalProbabilities` on a hazard fit, the subjects (one row each), expanded to person-periods
   after the settings are applied. Factor columns are seen as factors with their labels, on a fit and on a sampler
   alike (dec-B677, dec-B678). A fit's training rows come from its stored predictors and terms where that suffices:
   a constant setting of a variable held only through a transformed column (`log(x)`, `poly(x, 2)`, `ns(x, 4)`) is
   rebuilt from the stored terms' `predvars` with no raw data. An expression may also read a
   variable the fit has only through a transformed column, whose values the data object keeps
   ([`withReadValues`](../../R/at.R)); one the fit did not read is refused with "give the rows as at(..., data = )".
   pdbart and pd2bart start from the same rows, those the fit was made from, and do not read the data of the stored call
   again (dec-B1112, which revises dec-B219). A sampler's are its current predictor columns (P10).
2. Evaluation, argument by argument in order (dec-B909), in a mask holding the base rows' variables, over the values kept when at() was written (dec-B941). A value that is a list (not a data frame)
   is settings (P1): each element one setting, of length 1 or one per base row. Any other value is one setting, of
   length 1 or one per base row. A list argument multiplies the settings, the first list argument varying fastest.
   An argument whose `all.vars()` names no variable set by an earlier argument is evaluated once, in the base rows,
   so a pure crossing keeps one slot per value (a 20 x 20 grid has 20 slots for x2, not 400). An argument that does
   name one is evaluated once per earlier setting, in that setting's rows (`at(z = list(0, 1), zx = z * x)` keeps a
   data column zx in step with z: two settings); if it is a list, its length must be the same in every earlier
   setting, otherwise it is refused ("'x2' gives 3 settings where z = 0 and 4 where z = 1").
3. Checks, each refused by name before anything runs: a name set that the fit or sampler does not use, in no part
   of its formula, offset, weights or a forest's basis (dec-B943: "at() sets 'w', which this fit does not use"); a
   name read that is neither a column nor kept (dec-B941); the response; an aft or hazard fit's time and status and
   a hazard fit's period; a name given twice; a length other than 1 or the base rows; a factor value not a level
   label of the fit (predict's message, [`codeByLevels`](../../R/utility.R)), an ordered factor
   by label too; settings of one argument whose labels repeat (dec-B944: "the settings of 'z' repeat the label "0";
   give them different names"), while equal values under distinct labels, as `as.list(quantile(x, 1:19/20))` gives
   on discrete x, each keep their slice; an empty `at()`.
4. Per setting, the changed variables reach model-matrix columns through the fit's terms (a variable rebuilds every
   term made from it, dec-B208), coded as predict codes newdata. A column equal on every row is a constant.
5. Per setting, the offset, the predictive weights and each forest's basis follow predict's rule on that setting's
   rows: re-evaluated where they read a changed variable, the base row's own value otherwise (a plain-vector offset
   stays each base row's over the fit's own rows, dec-B900's vector case, and is refused with `data =`, dec-B976). A
   cell a setting leaves missing (`at(x = log(x))` at x = 0) is answered as predict answers that stacked row: by
   `na.action`, padded NA in that setting's slice only ([`padPredictedRows`](../../R/data.R)).
6. Labels (P3): a list argument's element names, else its values as text; several list arguments
   `"x1 = 0.2, x2 = 3"`; no list argument, the expressions (`"z = 1 - z"`).

### Doors and shapes

Every door that takes rows takes the object; none gains an argument.

- Fit level (dec-B907): `newdata` of `predict` for every class (`predict.bart`, multinomial, ordinal, negative
  binomial, hurdle with the settings applied to both parts, `predict.rbart`), and of `survivalProbabilities`;
  `test =` of `bart`, `rbart_vi` (its test rows' groups those of the base rows, unless a setting changes the
  grouping variable) and `dbartsData`, read back through `extract` and `fitted` with `sample = "test"`. The fit's
  test elements take the settings margin: `yhat.test` and `s.test` draws x rows x settings, `yhat.test.mean` rows x
  settings, the stored `offset.test` rows x settings; the rows margin carries the base rows' names. `combineChains
  = FALSE` and the multinomial K margin keep their places.
- `offset`, `weights` and `offset.test` given with an object (P5): one value, one per base row (the same in every
  setting), or one per stacked row (rows x settings in stacked order, as a test set of that many rows takes today);
  a name or expression is evaluated per setting on the stacked rows, as `offset.test = o + z` is evaluated in test
  rows today [ran]. A multinomial category offset keeps its rows x K meaning, per base row.
- Sampler level (dec-B908): `test =` of `dbarts`, `$setTestPredictor`, `$setTestPredictorAndOffset` and `$predict`.
  `$run()$test` is rows x settings x samples (x chains), the R draw callback's test entry rows x settings; the
  compiled callback and the C API stay flat, rows fastest then settings, so the bridge sets a `dim` and moves
  nothing. With no rows named the test rows are a relation: they follow `$setPredictor`, `$updatePredictor` and the
  per-observation updates, an expression evaluated again only when a column it reads changes (the
  same trigger in S1 and S3, so an expression reading no changed column, or drawing random numbers, is not run again
  and the user's random number stream does not move). `$setData` brings its own test rows or none.
  `$setTestPredictor(x, column = )` on an at() test set is
  refused ("the test rows are at() settings; give a new at() or a matrix"). `$setTestOffset` and
  `$setTestPredictorAndOffset`'s `offset.test` take P5's forms and replace the link of dec-B942 with
  a plain test offset, which follows nothing (dec-B975). An at() test set with `data =` names rows that are not
  training rows; its offset is evaluated on them and is not linked (P21). The data object holds the object in a new
  read-only slot, `x.test` NULL, and every reader of the test rows goes through one accessor (P11).
- Refused: at() as training data (`$setPredictor`, `$setData`'s x), inside another at(), at `xbart` (its test rows
  are its folds) and at `bartBT`'s `x.test`, the 0.9-34 compatibility door, which no ruling asks to grow (P12).
- Without saved trees, predict's rule stands (one chain replays its current trees, several are refused); the
  refusal adds "or ask for the rows at fit time with test = at(...)" (P7).

### pdbart and pd2bart

Same arguments, results and plots. Each grid becomes `at(<variable> = list(<levs>), data = <averaged rows>)`, one
crossed object for pd2bart, averaged per draw over row chunks in R (dec-B210's transform per row, then the weighted
mean). The four board items stay open and each gets a seam:

- pdbart-ice: `predict(fit, at(x = as.list(g)))` is already every individual curve; the item adds per-row summaries
  over draws, chunked by rows.
- pdbart-per-category: a multinomial or ordinal predict gives draws x rows x K x settings; the item averages per
  category and lifts pdbart's refusal.
- pdbart-hazard-compiled: survivalProbabilities on an at() expands subjects to person-period rows and sets the
  subject covariates over them; trees that touch neither the period nor a set column are routed once. Making the
  period an overridden slot and the survival product an engine consumer is that item's work.
- pdbart-closed-arguments: untouched; at() adds no pdbart argument.

### Engine and bridge

The engine stays family-blind and R-agnostic; the bridge converts.

The spec: a base source (a `PredictorSource`, or in S3 the store's training rows with an optional row index), the m
overridden store columns, a slot list (each slot one column's cells: a constant, or one value per base row, raw
doubles or category codes as test cells are coded) and a V x m slot table (setting s uses slot id or "base" for
column j). Two settings using one slot agree on that column, so sharing needs no comparison of columns; the
resolver's once-in-the-base-rows rule (step 2) is what keeps a crossing's slots shared. A linear leaf forest's
covariate columns count as read by every tree of that forest.

Replay over saved or current trees (S2): a third `Columns` type, `OverlayColumns<Base>`, returns a slot's cell for
an overridden column and the base's otherwise, on every channel the replay reads (doubles, and the integer code
channel `CodeCells` indexes directly), so `addFlatPredictionsBelow` and the linear and function leaf replays take it
unchanged. Per (chain, draw) slab and row block: each tree's key is the set of overridden columns it splits on
anywhere in its flat nodes (plus leaf covariates); the settings group by their slot tuple on the key, fixed per key
per call; the tree is routed once per group into that key's accumulator; at the end each (row, setting) cell is the
sum over keys of its group's accumulator, then `fitScale` and `fitShift`. Untouched trees form the empty key and
are routed once over the base. The multinomial replay combines before the softmax; the variance replay
multiplies; the per-forest replay keeps forests apart for R's per-setting blend (an amplitude-coupled fit's basis
rebuilt per setting by [`buildCodeBasis`](../../R/forestBasis.R), then [`predictBlend`](../../R/generics.R)). The
slab partition is unchanged, so results are bitwise identical at every thread count; they differ from predict on
the stacked rows by reassociation (P13). Output is the stacked layout, which R reshapes. A setting that reaches
several store columns (`ns(x, 4)`, an `I(z * x)` term, a factor under `factors = "indicators"`) makes one key of
them all, so keys do not multiply with the columns.

In-run test rows (S3): the test side of [`ColumnStore`](../../src/bartcore/data.hpp) gains an overlay form beside
the block: training base (optional row index b), slots quantized against the store's grid with their raw values
owned for re-quantization, the slot table. `testCodeAt(j, i)` maps i to (base row r, setting v) and reads the slot or
the training code at b(r); leaf covariates for test rows are gathered per (row, setting). Every existing test site
then works unchanged. The saving is one fast path in `sampleParametersAndSetFits`: for a tree whose live split
columns and leaf covariates both miss setting v's overridden columns, the cell takes that tree's own leaf value for
the base row: `muByTree[t][leafOf]` for the constant leaf, the tree's training fit slab for the linear leaf (the
same arithmetic, 1e-15 apart [ran, r4]). Touched trees descend with an override set
(generalizing `findBottomNodeForObservation`'s one override). Adding in tree order keeps the constant and linear
leaves' test fits bitwise equal to a materialized test store (P14). Mutations: training codes are read live; a grid
change re-quantizes slots from their raw values, as test columns are today; R pushes new per-row slot values when a
column an expression reads changes. The test offset is S1L's link, unchanged. A test
set given with `data =` in a sampler, and every hazard fit's at() test set (its test rows are not a row index into
the at-risk training rows), are materialized into today's block store (P15).

The offset link (S1L, dec-B942; at() test rows alone, dec-B975 having ended every other): a test set whose rows are
the training rows under settings may carry, in place of a test offset, a link: per test row i its base training row
b(i) (i mod n in the stacked layout) and a delta d(i), the setting's change to the offset terms (0 where no offset
term reads a set variable), computed in R. Each chain then reads its test offset as its own current training offset at
b(i) plus d(i), at the point today's code adds the test offset, on the scale today's test offset is held on (each
chain adds `testOffset` to its test fits after the scale and shift, in [`Chain`](../../src/bartcore/chain.hpp)'s draw
output [read]); a multinomial sampler's category test offset, rows x K through the combiner, is linked per category
the same way. So every write is followed with no bookkeeping: the sampler-wide setter (`$setOffset`, `$setData`,
`dbarts_sampler_setOffset`) and a sweep hook's per-chain `setOffset` or level shift alike; chains on different offsets
get different test offsets. R re-sends d when a column an offset term reads changes. `$setTestOffset` and
`$setTestPredictorAndOffset`'s `offset.test` replace the link with a plain test offset. Values equal the offset
re-evaluated on the setting's rows to rounding (40,654 of 100,000 rows differ, by at most 8.9e-16 [ran, m2-main.R])
and equal a materialized test set given o(b(i)) + d(i) bitwise. The C API gains nothing: the link is installed from R
only, and a compiled caller that wants one installs its test rows from R.

C API: nothing in this build. A later `dbarts_sampler_predictOverlay` taking a structSize-led overlay struct
(settings counted from 0, dec-B931) is the shape if a compiled consumer needs it.

## Slices

Each slice is gated and reviewed on its branch. S1 and S1L, the complete feature, merge together (dec-B494); S2 and
S3 each merge alone. Each slice is a board item of its own (dec-B1048).

Order: S1, S1L, S2, S3. S1 and S1L together are the complete feature: the language, every door, the relation, by
materializing, and the offset link dec-B942 rules; S1L has no timing gate and goes ahead whatever S2 and S3 show.

What ships if a timing gate fails. S1 and S1L ship. S2 and S3 are independent speedups: S2's replay serves
saved-tree doors and pdbart's fit routes, S3's overlay store serves in-run test rows, and neither uses the other's
engine code beyond the spec struct, which whichever lands first builds. If S2's gate fails, S2 stops before any R
wiring, the saved-tree doors and pdbart keep S1's materializing route, and S3 goes ahead on its own gate. If S3's
gate fails, in-run at() test sets keep S1's re-materializing route with S1L's link. Either failure is reported with
its timings before the merge.

### S1: the whole surface, computed by materializing (R surface; no draw change)

at(), its print method, the resolver with dec-B941's capture, every door and shape above, and the sampler
relation, computed by building the stacked rows in R and calling today's paths: predict on the stacked rows, an
ordinary test matrix rebuilt and re-installed by R when a column an expression reads changes. A sampler's at() test
offset is installed as a plain test offset, predict's rule on the stacked rows; following later offset changes is
S1L's, so S1 writes no offset-following code in R. One accessor for the test rows replaces the direct `x.test`
reads (P11), with each of the 61 sites audited. pdbart unchanged (it moves in S2). Help: man/at.Rd (the rule, the
list marker, name lookup with `.data` and `.env`, that outside names are read when at() is written and a stored
at() keeps them, the unused-variable and repeated-label refusals, that `as.list(quantile(...))` labels settings by
its names, the cost rows x settings x draws), the doors' help pages, the sampler's method docstrings, NEWS. A
design note docs/design/at.md as the one home of the surface rule; the plan points to it.

Gates: test files `test-at.R` (fit level) and `test-at-sampler.R`, each comparing identically against base R's
hand-built stacked rows (`do.call(rbind, lapply(settings, function(s) transform(base, ...)))`):

- families: gaussian, student, probit, logistic, negative binomial, multinomial, ordinal, hurdle, aft, hazard
  (survivalProbabilities on the subject base), a variance forest (`type = "sigma"`), an amplitude-coupled fit and
  rbart (a setting of the grouping variable);
- predictor kinds: numeric, unordered and ordered factors by label, a factor under `factors = "indicators"`,
  sparse columns, a column with missing values, a transformed column (`log(x)`, `ns(x, 4)`) set to a constant
  without raw data;
- ppd at a seed, multinomial included;
- offsets: `offset(o + 5 * z)`, an offset expression, a vector offset, the refusal of a plain vector with `data =` at
  any row count (dec-B217, dec-B976), P5's three forms and their expression form, a sampler's installed at() test
  offset against hand-computed values;
- shapes: the length-1 margin, labels, crossing order, `ci.level`, the fit's other test elements;
- resolution: dependent arguments, the slot count of a 20 x 20 crossing (20 + 20), the ragged-crossing refusal, base
  rows taken after na.action, a cell a setting leaves missing;
- outside names (dec-B941): `d <- 1; s <- at(x = x + d); d <- 2` then `predict(fit, s)` shifts by 1; three at()
  objects written in a for loop over d shift by 1, 2 and 3; a column beats a kept value of the same name; a name
  defined only after at() is written is refused at use; `.env$d` reads the kept value; a function from no package
  accepted by `predict` and refused by `bart(test = )` and `$setTestPredictor`; a stored at() through `saveRDS` and
  `readRDS` in a fresh environment gives the same values;
- unused variable (dec-B943): `at(w = list(0, 1))` on a fit without w refused with its message, at a fit door and a
  sampler door; a variable read only by an offset term, a weight or a basis accepted;
- repeated settings (dec-B944): `at(z = list(0, 0))` and `at(z = list(0.3, 0.1 + 0.2))` refused with the message;
  `at(x = as.list(quantile(x, 1:19/20)))` on a 0/1 x gives 19 slices labeled `"5%"` to `"95%"`; `at(z = list(a =
  0, b = 0))` gives two equal slices; pdbart with `levs = list(c(0, 0, 1))` still gives 3 curves;
- refusals with their messages, `.data$missing` an error;
- the relation through each mutation, with an expression reading no changed column not re-run (a counter in it);
- a `saveRDS` and `readRDS` round trip, `$copy()` and a state restore of a sampler with an at() test set.

Then the R-surface chain: the touched test files, snapshots, lint_package, air, rc-codoc, win-drift,
doc-freshness, the exact gates with `quick` (a fit carries a new slot), `pkgdown::check_pkgdown(".")` for at.Rd.

Mutants, not run, since S1 changes no engine code (dec-B1056); the tests that would catch them are owed: (1)
evaluate arguments in the base rows, transform's rule (the dependent-argument test fails); (2) the second list
argument fastest (crossing order); (3) drop the settings margin at length 1; (4) accept a variable the fit does not
use (the dec-B943 test); (5) keep the base row's offset where the term reads a set variable; (6) draw ppd after the
multinomial `aperm`; (7) `.data` as a data frame (a partial-name test) or a bare environment (the missing-name
test); (8) skip the re-install after `$setPredictor`; (9) look outside names up at resolution in the caller's
frame, not the values kept when written (the d <- 2 and for-loop tests); (10) take the base rows before na.action;
(11) evaluate an independent argument once per earlier setting (the slot count); (12) read `@x.test` directly at
the hazard expansion (the hazard at() test set); (13) re-run every expression at every predictor change (the
counter); (14) accept repeated labels (the `list(0, 0)` test); (15) refuse repeated values (the quantile test);
(16) let a kept value beat a column (the column test); (17) accept a function from no package at a storing door.

### S1L: the offset link (engine; rng none)

Built as below, but for the category test offset of a multinomial sampler, which R keeps in step with no link in
the combiner: only R sets category offsets, a hook's and the C API's `setOffset` being refused there. S1's
offsets at the settings (`predict` and the test rows alike) moved from (offset - term) + term again to offset +
change, one formula with the link's, so values where an offset term reads a set variable moved by rounding.

The link of [Engine and bridge](#engine-and-bridge): per test row a base training row and a delta, read by each
chain against its own current training offset at the point today's code adds the test offset; the bridge entry
that installs it (base rows implicit as i mod n, the delta n x V) and drops it on `$setTestOffset`; R computing the
delta at installation and re-sending it when a column an offset term reads changes; the data object's test offset
read through P11's accessor as the training offset at the base row plus the delta. `--preclean` if a `facade.hpp`
virtual changes.

Gates (engine tier): tests/cpp: test fits of a linked test set against the same rows with a plain test offset
o(b(i)) + d(i), bitwise, after a sampler-wide `setOffset`, after `dbarts_sampler_setOffset` through the C API
(tests/cpp/test_capi.cpp), after a sweep hook's per-chain `setOffset` and its level shift (two chains on different
offsets), and after `setData`; a multinomial sampler's category test offset, per category; a delta of 0 on every
row reads the training offset in force, where an ordinary test set given `offset.test = offset` stays at its
starting value after the same changes (dec-B975); training draws
bitwise unchanged; sanitizers. tinytest: an at() test set under `offset(o + 5 * z)` with `test = at(z = 1 - z)`
after `$setOffset` against the offset re-evaluated on the flipped rows (`all.equal`, and the hand-computed o(b) + d
identically); `$setTestOffset` breaking the link; a test set with `data =` not linked; a `saveRDS` round trip of a
fit and `$copy()` of a linked sampler. The full suite, the trio, snapshots, verify-anchors, the R chain.

Mutants: (1) follow only R's `$setOffset` (the link recomputed in R, the C API test fails); (2) read the
sampler-wide offset, not the chain's own (the hook test with two chains); (3) base row i / V instead of i mod n
(the layout); (4) the delta dropped (the `offset(5 * z)` test); (5) the link kept after `$setTestOffset`; (6) the
delta not re-sent after `$setPredictor` changes a column an offset term reads; (7) an ordinary test set given
`offset.test = offset` linked too.

### S2: settings that go down a tree with the rows (engine; rng none)

Rechecked 2027-01-01 against the replay as S4 of engine-abstractions left it. This text replaces the slice's first
one, and with it the S2 paragraph of [Engine and bridge](#engine-and-bridge), P13's sum by key, P18's slot table for
this slice, and P19's statement that the period stays a base column. The shape and its figures come from a throwaway
prototype on git tree 8406db6e8, timed on dbarts-x86 (i3-14100, 4 cores) with the machine to itself: the best of three
calls each way, in one library.

The rows stay stacked, as S1 builds them. R passes one number more: the rows are V settings of the same n rows, setting after
setting ([`PredictorSource`](../../src/bartcore/data.hpp) holds it). The engine reads from the cells which settings
agree on a column and which hold one value in every row, so a wrong number costs time and changes no value. Then the
settings go down each tree with a block of rows. A split on a column that no setting changes parts the rows. A split on a
changed column parts the settings that hold one value there, with the node's own row test and
[`partitionRows`](../../src/bartcore/rowtest.hpp), and the rows stay together; settings that differ by row take the
rows down once for each distinct set of values. A leaf that every setting reaches adds to a total that the settings share,
any other to the rows of its own settings. Sums are in tree order within each of the two parts, so a prediction agrees with
predict on rows built by hand to rounding (dec-B786). Slabs, threads, layouts, offsets and the C API are as they were,
and results are the same at any thread count. A linear leaf whose covariate a setting changes takes the plain route.

Step 1: the engine part with tests/cpp, and the bridge's argument on the two predict entries. No virtual changes, but a
header does (`--preclean`).

Step 2: predict, survivalProbabilities and a sampler's `$predict` pass the number, wherever no row was left out. On a
hazard fit it is settings times periods, of the same subjects, so its survival without at() runs on the same path.

Step 3, the timing gate, before pdbart and before the merge. One library, each call both ways, on arm64 and on the
x86 box, at 1 and 4 threads, 200 trees: `z = 0, 1`, two settings that differ by row and an 11-point grid, at 1e4 rows
and 100 draws with 10 and with 100 predictors and at 1e5 rows and 10 draws; a 20 x 20 grid at 1e3 rows and 50 draws;
`ns(x, 4)` at 11 points and a factor of 5 levels under `factors = "indicators"`, at 1e4 rows and 50 draws; the 11-point
grid once at 1,000 draws; a hazard fit of 1,000 subjects; a formula of 1,000 columns, its `bart()` timed beside it. Go on
if no call is slower at two settings and the 11-point and 20 x 20 grids are at least twice as fast. A hazard fit and the
formula of 1,000 columns are held to no slower for the whole call and twice as fast in the engine, since R's own work is
most of what is left there. Otherwise stop with the figures: the plain route stays, and S3 is not affected.

On x86 the prototype gave, for the whole call at 1 and 4 threads: two settings x1.7 to 2.1, by row x1.4, 11 points x3.9
to 6.7, 20 x 20 x9 to 10, hazard at 11 points x2.3 and x1.4, 1,000 columns x1.9 and x1.3.

Step 4: pdbart's averages of a fit, the aft and hazard ones and those of a sampler with kept trees ask for a grid at a
time, in chunks of rows under the bound the survival averages have. Its calls, arguments and results stay. `type =
"ppd"` keeps a call a level, so its seeded draws do not move.

Gates (engine tier): tests/cpp: settings against the same rows taken plainly, each cell within 1e-12 times the sum of its
terms' absolute values, for constant, monotone and linear leaves (a covariate changed and not), multinomial, variance
and per-forest replays, kept and live trees; doubles, codes and sparse cells, cuts and masks of one word and of several,
missing cells; settings of one value, by row, both in one column, and equal ones; 1, 200 and 4,097 rows; 1, 2 and 7
threads bytewise equal; a tree whose only changed split is deep on one side, its values by hand; the path counts of
test_cells.cpp; sanitizers. tinytest: S1's and pdbart's comparisons with hand-built rows at 1e-10 where they were
identical and fail; rows left out by `na.exclude`; a hazard fit; pdbart's `ppd` identical at a seed. The full suite, the
equivalence trio, the arm64 snapshots, verify-anchors and the R chain.

Mutants: (1) the shared total taken where V - 1 settings reach a leaf; (2) the shared total not cleared between blocks
of rows; (3) two settings judged equal by their first cell; (4) a setting that differs by row read as one value; (5) the
second group of settings given only the rows the first left on one side; (6) the test made at row i, not at the
setting's own rows; (7) the variance replay's shared total started at 0 or added in; (8) a changed linear covariate not
sent to the plain route; (9) the leaf number lost past a subtree nothing reaches (linear slopes); (10) the number of
settings passed after rows were left out; (11) settings passed without the periods on a hazard fit (the path count);
(12) pdbart's last chunk dropped.

Cost: package code about 300 lines, tests 370, timing script 100, records 30; 14 agent-hours to build, 4 to review.

### S3: in-run test rows from the training rows (engine; rng none)

Step 1: the overlay test store, the fast path (constant and linear as above), the override-set descent,
re-quantization, the per-row slot push, S1L's offset link reading its base row through the overlay's row map (the
base row index where one is given, not i mod n), the install and replace entries in the bridge. `--preclean`.

Step 2, the timing gate: `benchmarks/R/bench-sampler.R compare` against main's baseline, with a plain-test-set
metric added if the harness has none, showing no metric more than 5% slower (the branch in `testCodeAt` is paid by
every test-set user); and a run with an at() test set against the same run with the materialized test set, 1e4
rows, 10 predictors, 200 trees, 1000 recorded sweeps, a flip (V = 2) and an 11-point grid, at 1 and 4 threads, on
arm64 and x86. Proceed if the at() run is at least 1.5 times as fast on the 11-point grid and no slower on the flip
(P16); otherwise stop and report.

Step 3: the R sampler and `test =` switched from re-materializing to the overlay; pdbart's sampler route
(`pdbart.drawsAt`) onto it with the averaged rows as the base's row index. valgrind.yaml with `run=full` on the
branch (the bridge hands the engine owned slot data).

Gates (engine tier): tests/cpp: test fits of an overlay store against a materialized store over a run, bitwise on
the constant and linear leaves, training
draws bitwise unchanged; a setting that changes a linear leaf covariate and no split column; through
`setPredictor`, `updatePredictor`, a per-observation session, `setCutPoints` and `setData`; a tree gaining and
losing a split on a set column between sweeps; S1L's offset tests rerun on an overlay store, with a row index;
thread identity; sanitizers. tinytest: `bart(test = at())` and the sampler relation against S1's
materialized results (bitwise on the constant and linear leaves), the linked offsets against S1L's, a
hazard fit's at() test set (materialized). The full suite, the trio, snapshots, verify-anchors, the R chain.

Mutants: (1) the fast path reads `leafOf` before the move's patch; (2) the override set applies only its first
column; (3) no re-quantization on a grid change; (4) no slot push after `$setPredictor` on a column an expression
reads; (5) the link's base row taken as i mod n under a row index (the row-index offset test); (6) a row index
ignored (pdbart's averaged rows); (7) settings laid out base-row-slowest (the channel shape); (8) leaf covariates
left out of the fast path's test; (9) a hazard at() test set
given the overlay instead of materialized.

## Calls ruled by the maintainer

The four calls a user sees went to the maintainer as one message each (scratch/tm-plan/m1-message.md to
m4-message.md, premises rerun in scratch/tm-plan/m-premises.md) and were ruled on 2026-12-13, each the message's
option (a) (scratch/rulings-2026-12-13.md).

- dec-B941, when outside names are read: when at() is written, the values kept; columns win at use; a name absent
  when written refused at use; a function from no package refused in a stored at(). Revises this plan's draft
  (read once, at first use). The alternatives shown were reading at first use and reading at every use from where
  at() was written. Built in S1 ([The constructor](#the-constructor), S1 mutants 9, 16, 17).
- dec-B942, a live sampler's test offset: it follows every training-offset change, from R, the C API or a sweep
  hook. The alternatives shown were following R's `$setOffset` only and never following. Built in S1L, its own
  slice so that it ships whatever the timing gates show.
- dec-B943, a variable the fit or sampler does not use: refused. The alternatives shown were a warning and silent
  acceptance. Built in S1 (step 3, mutant 4).
- dec-B944, repeated settings: repeated labels refused, equal values under distinct labels kept. The alternatives
  shown were refusing repeated values, accepting everything, and dropping repeated values in silence. Built in S1
  (step 3, mutants 14 and 15).

## Planner calls

Each with its alternative.

- P1 The settings marker is a list value, as the ruling's examples write it (the board item names it a plan call).
  Alternative: an exported helper (`values(0, 1)`), or `I()`.
- P2 Pronouns: `.data`, an environment of the base rows whose `$` and double-bracket methods stop on an unknown name (a
  bare environment returns NULL [ran, r1]), and `.env`, the values kept when at() was written (dec-B941), with the
  same stopping methods. Alternative: none, data columns masking outer names as in
  `transform()`. Dropped 2026-12-28 for the alternative: no ruling asks for them, base R's `with()` and `transform()`
  have none, and a user renames a variable. Columns win (dec-B941), and the help shows a clash.
- P3 Labels: element names, else `as.character()` of the values; text that repeats is refused (dec-B944). Alternative:
  `format()` at 7 digits.
- P4 Joint settings from a table are not in this build; dependent arguments cover pairs, as in
  `at(x1 = list(0, 1), x2 = 1 - x1)`. Alternative: an unnamed data frame, one setting per row.
- P5 `offset`, `weights` and `offset.test` with an object: one value, one per base row, or one per stacked row;
  names and expressions evaluated per setting. Alternative (the first draft's C10): a rows x settings matrix,
  dropped because a multinomial offset is already rows x K, ambiguous when V = K, and an offset that reads a data
  column is already set per setting by at().
- P6 `ci.level` rows x 3 x settings, dec-B907 read literally. Alternative: rows x settings x 3.
- P7 The no-trees refusal gains "or ask for the rows at fit time with test = at(...)". Alternative: unchanged.
- P8 `as.data.frame()` for at() objects stays internal (the tests' oracle). Alternative: export it.
- P9 Class `dbartsAt`. Alternative: class `at`.
- P10 (Not built: `dbarts()` takes what `bart()` takes, and the first change of a predictor stops, changing nothing.)
  A live sampler's relation needs every variable a setting's columns read held current, as a plain column or
  in the sampler's model frame where its setters keep it current (dec-B678; the builder checks which setters do); a `dbarts()`
  sampler refuses at installation a setting whose columns read a variable held only through a transformed column
  (`y ~ z + I(z * x)` with x not its own term), naming the variable and the ways out (`data =`, or x as its own
  column); fits never refuse, since nothing changes their rows. Alternatives: refuse at the predictor change; or
  resolve once and go stale silently.
- P11 (S1 as built keeps plain rows beside the object in both a data object and a sampler; the form that holds only
  what differs comes with S3.) `x.test` NULL for an at() test set, the object in a new read-only slot, and one accessor for the test rows and
  their count replacing the direct `@x.test` reads. Alternative: `x.test` holding the materialized rows, n x V x p in
  memory, every reader unchanged.
- P12 at() refused at `bartBT`. Alternative: accepted, as at every other test door.
- P13 Saved-tree replay sums by key, agreeing with the stacked rows to rounding (dec-B786). Alternative: tree-order
  sums, bitwise, with n x V additions per tree that the key grouping avoids.
- P14 In-run test fits by per-tree leaf lookup in tree order, bitwise to a materialized store on the constant and
  linear leaves. Alternative: the training total plus the touched trees' differences, fewer writes, to rounding
  (the training totals are not bitwise predict's [ran, r4]); built only if a timing asks.
- P15 A sampler test set with `data =`, and a hazard fit's at() test set, are materialized into the block store.
  Alternatives: an owned-rows overlay; for hazard, the period as an overridden slot (pdbart-hazard-compiled).
- P16 The timing gates' thresholds (S2: no slower at V = 2, twice as fast at 11 points and on the crossed grid; S3:
  no plain-test-set metric over 5% slower, 1.5 times as fast at 11 points). Alternative: build without gates.
- P17 Slice order: the whole surface first by materializing, so the engine slices change only speed and rounding
  under a fixed oracle and the language ships even if both gates fail; S1L second, the one engine piece a ruling
  requires. Alternative: engine first.
- P18 The engine spec is a slot table, not crossed axes, so crossing, dependence and joint settings lower to it
  alike. Alternative: axes with levels, unable to state dependence.
- P19 pdbart's averages stay in R over row chunks; an engine consumer interface waits for pdbart-hazard-compiled.
  The period stays a base column. Alternative: the engine lens's consumers and the period slot now.
- P20 dec-B941's capture walks `all.names()` and keeps values as they are, package functions by qualified name and
  a function from no package as itself (refused only at a storing door). Alternatives: capture `all.vars()` only and
  look functions up at use (a function the user redefines between writing and use would then be read at use,
  against the ruling's spirit); or copy values deeply (R's sharing already gives the ruled semantics at no copy).
- P21 An at() test set with `data =`, and a hazard fit's at() test set, are not linked to the training offset: their
  rows are not training rows, so their offset is evaluated on them, as for a matrix test set. Alternative: refuse a
  training-offset change while such a set is installed (no reading of dec-B942 asks for it).
- P22 The offset link is its own slice, S1L, after S1. Alternatives: inside S1 (the slice would span two tiers and
  take the engine tier's review); inside S3 (the ruled behavior would then hang on S3's timing gate); or in R's
  `$setOffset` (cannot follow the C API or a hook, so it does not meet dec-B942).

## Cost

| Slice | Package code | Tests | Help, records | Agent-hours | Core-hours |
|---|---|---|---|---|---|
| S1 | R 1,170 (the accessor and its 61 sites 150; the capture 60) | tinytest 830 (save, copy and restore 120; predictor kinds 100; the three ruled refusals and the capture 110) | 250 | 15 build, 4 review | 1.5 |
| S1L | engine 120, bridge 80, R 60 | tests/cpp 150, tinytest 100 | 30 | 5 build, 3 review | 2 (gates) |
| S2 | engine 550, bridge 200, R 150 (pdbart net -100), timing script 150 | tests/cpp 450, tinytest 200 | 50 | 14 build, 5 review | 3 (gates), 2 (timing, two machines) |
| S3 | engine 560, bridge 200, R 150, timing 100 | tests/cpp 400, tinytest 250 | 50 | 14 build, 5 review | 3 (gates), 1.5 (timing) |

About 6,200 written lines and 65 agent-hours; at approximate-draws S1's overrun, about 10,600 lines. The rulings
moved it from 5,600 lines and 56 hours: S1L (540 lines, 8 hours), the capture and the ruled refusals' tests in S1
(80 lines, 1 hour), the offset following moved out of S1's R and S3's engine (40 lines each). If S2's gate fails,
S2 costs its step 1 and step 2 (about 1,500 lines, 12 agent-hours) and ships nothing; S1, S1L and S3 are
unchanged. bartCause and stan4bart are not in these numbers.

## Verification

Per slice, on the slice's own library (`R CMD INSTALL --preclean -l <lib> .`, `R_LIBS=<lib>` absolute, mode checked
with `dbarts:::buildInfo()$mode`):

- `Rscript -e 'tinytest::test_package("dbarts", lib.loc = "<lib>")'` once, in one process, at the default ncpu.
- S1L, S2, S3: `cd tests/cpp && make && ./test_bartcore`, then with `OPT="-O2 -g -fsanitize=address,undefined"` and
  `ASAN_OPTIONS=detect_container_overflow=0`; the equivalence trio per benchmarks/README.md with every scenario
  "identical draws (same RNG stream)"; `Rscript benchmarks/R/mutation-battery.R verify-anchors`; the reference
  build's snapshot files; S2's and S3's timing gates, each log naming the machine, threads and sha.
- Every slice: `Rscript -e 'lintr::lint_package()'`, `air format --check .`, `Rscript tools/check-rc-codoc.R .`,
  `Rscript tools/check-win-drift.R .`, `Rscript tools/check-doc-freshness.R .`, each on its own exit status.
- S1: the exact gates of .github/workflows/exact-gates.yaml with `quick`; `pkgdown::check_pkgdown(".")`;
  `tools:::.build_news_db_from_package_NEWS_Rd("inst/NEWS.Rd")` non-NULL.
- S3: valgrind.yaml dispatched on the branch with `run=full`.
- Each mutant listed under an engine slice fails at least one named test, and the reviewer's log names it.

Expected: every listed test passes, every mutant is caught, the trio and snapshots unchanged, each timing gate met
on both machines or its slice stopped and reported.

## Not verified

- That a training code and a test code are equal for factor columns (the critic read `codeFor` for dense and sparse
  columns only); S3's tests/cpp comparison settles it, and a failure moves that gate to the terms-scaled tolerance
  under dec-B786.
- `leafOf` for rows under zero weight and `setActiveRows`: the synthesis read it; not reread here.
- The panel's tree shares and the first note's timings; the timing gates replace them.
- The per-family reshapes (multinomial `aperm`, hurdle, survival) were reasoned from the code, not run.
- That a sweep hook's per-chain offset write and level shift are held on the scale the test offset is added on, so
  S1L's per-chain read needs no conversion; S1L's tests/cpp settles it.

## Critique and revision

The blind critique (scratch/tm-crit/report.md, sound with changes) made 14 findings. All are taken; none is
rejected. I reran the premises it states before building on them: the gp leaf's 4.7e-4 (r4-gp.R: 4.66e-4, linear
1.02e-15), the quantile repeats and labels, the environment's NULL and `as.character()`'s collision (r1-base.R), the
offset forms, the delta's rounding and the interaction refusal (r2-offsets.R), and the 61 `@x.test` reads (grep).
The crossed-grid slot count follows from the first draft's step 2 as written (a later list argument evaluated once
per earlier setting gives one slot per evaluation), so it is taken by construction.

1. gp shortcut: taken; the gp leaf evaluates its test-row predictor at the base row's leaf, the covariate test is
   in the fast path, S3 tests and mutants 8 and 9.
2. Sequential evaluation and slot sharing: taken; independent arguments are evaluated once (step 2), an S1 slot-count
   test and mutant 11, the crossed grid timed through the resolver.
3. Hazard: taken; the subject base for the survival door (step 1), hazard at() test sets materialized (P15).
4. The rows x settings offset matrix: taken; dropped (P5), expression forms stated, the stacked-row length kept.
5. S1 against S3: taken; one re-evaluation trigger in both, the compiled-code question inside M2, M2 tested against
   hand-computed values, the delta's order shared and "exactly" corrected to installed values only.
6. C4: taken; reframed as M1 with the formula rule's evidence, fixed-at-resolution recommended.
7. `x.test` and save/load: taken; the accessor (P11), the round-trip, copy and restore gate, S1 recosted.
8. `$setTestOffset`: taken; P5's forms, breaking M2's link.
9. Timing: taken; multi-column settings, thread counts, S3's gate, and what ships when a gate fails.
10. Tolerance: taken; terms-scaled in tests/cpp, `all.equal`'s mean relative difference in tinytest.
11. C15 and C5: taken; M4 checks labels, P3 no longer claims distinctness, the help states the names label.
12. `.data`: taken; methods that stop on an unknown name (P2), S1 test and mutant 7.
13. P9 and C11: taken; constant settings of transformed columns from the stored terms (step 1), P10's example
    `I(z * x)`.
14. Smaller gaps: taken; the fit's other test elements' shapes, bartBT refused (P12), missing cells padded per
    setting, predictor kinds in the oracle, the code-channel mutant (S2 8), S1 mutant 10 (na.action), S3 mutants 8
    to 10, ppd equal to rounding after S2, factor columns as factors in a sampler's base.

From the round's instructions: the first draft's C1 is ruled by dec-B909 and listed under [Ruled](#ruled) with the
ragged-crossing refusal; C4, C9 and C15 are reframed as M1, M2 and M4; the other first-draft maintainer calls are
planner's calls (P1 to P12) or settled by the meaning rule (rbart's grouping variable).

Rulings (2026-12-13). The four maintainer calls, M1 to M4 above, were ruled as dec-B941 to dec-B944, each the
recommended option of its message. dec-B941 revised this plan's draft (read at first use) to reading when at() is
written: the constructor, step 2, P2, P20, S1's help, tests and mutants 9, 16 and 17 changed. dec-B942 moved the
offset following out of S1's R `$setOffset` and S3's engine into S1L, so it ships whatever the timing gates show
(P22). dec-B943 and dec-B944 confirmed the draft's refusals; S1 gained their tests and mutants 14 and 15.

Rulings (2026-12-19). dec-B975 ended the link between an ordinary test offset and the training one, and the flag
`testUsesRegularOffset` with it, so S1L adds the only link there is, for at() test rows over the training rows
(dec-B942 stands), and gains mutant 7. dec-B976 stops a plain-vector offset from being copied onto other rows at any
row count, so at() with `data =` is refused there even where the counts agree; at() over the fit's own rows is
unchanged.

## Landing note, S2

Built 2027-01-01 on branch at-predict, as the slice's text above has it. Where it differs:

- The gate passed on dbarts-x86 on every line, the machine to itself, best of three. Whole call at 1 and 4 threads:
  two settings x2.0 and x1.9 at 1e4 rows, by row x1.6 and x1.6, 11 points x6.6 and x5.4 (x6.6 and x3.9 at 100
  predictors, x6.8 and x6.4 at 1,000 draws), 20 x 20 x9.3 and x8.6, `ns(x1, 4)` x5.5 and x3.9, 5 levels as indicators
  x4.2 and x3.6. Engine alone: hazard at 11 points x6.2 and x4.8 (whole call x2.2 and x1.4), 1,000 columns x6.9 and
  x4.6 (x1.6 and x1.2). A hazard fit's survival without at(): x2.4 and x1.4. `bart()` at 1,000 columns took 0.5 s. The
  arm64 timing is owed.
- Comparisons with rows built by hand went to 1e-10 in two more test files than the slice names, test-hazard.R and
  test-predict-na-action.R: a hazard fit's survival takes the path without at() where no subject is left out, and not
  where one is.
- The equivalence baseline is recorded again, for its hazard scenario alone, which holds survival predicted from saved
  trees: 506 of its 3,720 values move, by at most 3.4e-16. With the number of settings dropped the same build gives the
  old values to the bit. The other 62 scenarios, and the two sibling baselines, do not move.
- pdbart's aft averages have no function of their own now: they are those of any other fit, with a margin of times.
- pdbart and pd2bart take a grid in pieces of as many rows as values, each of at most five million predictions or
  predictors (one million for the figures here). The review found the whole grid held at once, of a hazard fit's coded
  subjects and of an offset, which took 3.1 GB where main took 0.1, and thin chunks at 100 x 100 that were slower than
  one prediction a value. On dbarts-x86 at one thread, 10,000 rows, 20 trees and 10 draws, before and after: 11 x 11
  0.4 and 0.3 s, 50 x 50 8.1 and 5.0 s, 100 x 100 32.8 and 18.8 s, with at most 1.9 times the memory above the fit (76
  and 141 MB at 50 x 50). A hazard fit of 10,000 subjects takes no more than before.
- pdbart's and pd2bart's predictive draws go in those pieces too, where the slice's text above keeps a prediction a
  level. Each row's noise is still drawn by itself at each value, in another order.
- pdbart and pd2bart also evaluate an offset that reads the variable being set at the value set where rows are drawn or
  weighted out of the fit, which kept the unset value before: their values change there by more than rounding.
- Mended afterwards on branch linear-settings (dec-B969): settings of a linear leaf's covariate, which took the plain
  route, go down a tree together too, and share a total of the slopes. Constant and linear leaves take one walk, which
  has a leaf's fit as a sum of terms, one for each changed covariate beside the part that is the same in all. On
  dbarts-x86, the machine to itself, 10,000 rows, 75 trees, 100 draws, one thread, CPU time, best of three rounds in
  turn: pdbart at 11 values x3.6 with one covariate and x4.6 with three, at 100 values x4.4 and x6.8, predict at two
  settings x1.5 and x1.6, by row x1.3 and x1.5. Those of pdbart had pieces of one million numbers; with five million, on
  the same machine while others used it, they are x3.1 and x4.3, and x4.3 and x6.0. The timing script's lines all pass;
  those of 11 points with linear leaves are x4.2 and x4.7 at one thread, x3.2 and x3.6 at four. Values move by at most
  5.3e-15, since a row's slopes are added before they are multiplied; those of other settings and of plain predict do
  not move.
- A constant leaf's settings, whose code that mend shares, take 1.014 to 1.017 of their time before, as shipped, and
  another variable with linear leaves 0.999 to 1.007 (at two settings, by row and at 11 values, four calls a timing).
  A constant leaf's run no more instructions than before (45.9 million and 45.9, 74.7 and 74.7, 47.0 and 47.0), and
  with functions and loops aligned in both builds they are within 1.01: where the compiler puts the loops, not work.
- With linear leaves and two settings that differ by row in all five columns that the signal is in, a prediction takes
  1.1 to 1.3 times as long as on the plain route, which it took before that mend (the reviewer's timing, 10,000 rows, on
  the laptop): 1.2 with one covariate and 1.3 with three. With three such columns it takes 1.04 and 1.05 times as long,
  and with one .79 and .68. No route is chosen by it.
