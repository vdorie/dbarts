# basis-references, part 2: the sampler's model frame

Status: PLANNED 2026-12-17, not built. Design: [basis-references.md](../design/basis-references.md), sections 2.4 to
2.6, as revised by dec-B805; part 1 landed 2026-11-10 ([basis-references-part-1.md](basis-references-part-1.md)).
Rests on dec-B678 as revised by dec-B805, dec-B679, dec-B685, dec-B686, dec-B687, dec-B688 and dec-B692, with the
later rulings that touch a sampler's data: dec-B753 (the data field read-only), dec-B755 and dec-B756 (what
`model.frame(s$data)` shows), dec-B762 (`$setData` takes a several-forest sampler's rows), dec-B628 (`$setCounts`
removed) and dec-B875 (an aft `$setResponse` reads a Surv). Board item extract-predictors-not-samples is folded in
(dec-B692). Two questions are the maintainer's ([Calls](#calls)): slice 2's matrix interface waits on Q2 and slice 4 on Q1;
slices 1 and 3 wait on neither.

agent: slices 1 to 4 serial, each one sonnet implementer; slices 1, 2 and 4 a sonnet review (R surface) that runs
its mutants, slice 3 an opus review that runs its mutants (one ruled draw moves); slice 5 one sonnet implementer
for stan4bart and one sonnet review. A blind critique of this plan before slice 1.
rng: NEUTRAL for every call that runs today, but one: `$setData(s$data)` on a sampler holding a mask set by
`$setActiveRows` keeps the mask (dec-B688, slice 3). Expected bitwise against equivalence-5ae9275e (55),
bcf-equivalence-38da480c (19) and multinomial-equivalence-80b1c8d4 (11) after each slice; a moved stream is a stop.
budget: about 670 lines of R added, 650 changed and 190 removed over four slices; no `src/` or header change;
tests about 620 lines moved and 590 new; five help pages, two vignettes, one NEWS entry extended; about 18 lines in
stan4bart, none in bartCause or treatSens. About 38 agent hours (see [Cost](#cost)).

## Goal

A sampler's data holds the model frame the sampler runs on, lm's frame for the model it holds, with a matrix term
whole under its own column names, and beside it the columns its forests and its row mask need. The setters write
into it, deferring only the bookkeeping that would copy or split a whole matrix; a read of `s$data` and every
re-creation bring a deferred frame up to date first, so no reader and no reload sees a stale one (dec-B805).
`model.frame(s$data)` reads it; `s$data@x`, `@y`, `@weights` and `@offset` are stand-ins naming it, the one in
`x` keeping the coding record's attributes (dec-B686). Every package read of those four slots goes through
accessors in one file, a lint rule holding the line. `extract(s, "predictors")` is gone (dec-B692). stan4bart's
saved bundle keeps no sampler data (dec-B687).

## Context

- The design: [2.4 The sampler's data, under dec-B678](../design/basis-references.md#24-the-samplers-data-under-dec-b678),
  [2.5 What a block-holding object and its sampler hold, and what the consumers read](../design/basis-references.md#25-what-a-block-holding-object-and-its-sampler-hold-and-what-the-consumers-read),
  [2.6 Saved sizes](../design/basis-references.md#26-saved-sizes) and its [Calls made](../design/basis-references.md#calls-made)
  19 to 43; part 1's [What part 2 reshapes](basis-references-part-1.md#what-part-2-reshapes).
- dec-B805 revises two things this plan builds: dec-B678's "kept current by the setters" (a setter may defer and
  mark the frame stale, a read or a save updating it first) and the note's call 24 (a matrix term is held whole,
  not split into a column each). It leaves open whether a caller sees a switch for the deferral (question Q1).
- Today on main a sampler's data is the block-holding object part 1 left: the predictors in `x` (a
  `dbartsMixedMatrix` on the formula path, a plain matrix or `dgCMatrix` on the matrix interface), `y`, `weights`,
  `offset`, the `bases`, `counts` and `status` slots, held in the field `dataHeld` behind the read-only accessor
  `data` of [`dbartsSampler`](../../R/dbarts.R) (dec-B753). The setters write those slots: for example
  [`bartcoreSamplerSetPredictor`](../../R/bartcore.R) through [`installPredictorColumns`](../../R/bartcore.R),
  [`bartcoreSamplerSetResponse`](../../R/bartcore.R), [`bartcoreSamplerSetOffset`](../../R/bartcore.R). The mask
  and the per-forest weights are the fields `activeRows` and `forestWeights`, re-applied at each re-creation;
  [`bartcoreSamplerSetData`](../../R/bartcore.R) clears the mask. `model.frame(s$data)` decodes the block on read
  ([`decodeBlockFrame`](../../R/dataFrame.R)); [`extract.dbartsSampler`](../../R/generics.R) returns the coded block.
- The engine keeps no resident predictor matrix: dense columns become codes, raw values are kept only for leaf
  covariates ([Codes vs raw: the gathered mechanism](../design/data-store.md#codes-vs-raw-the-gathered-mechanism)).
  So "updated from the sampler" can only mean from values the R object keeps: the engine cannot give a
  predictor's values back.
- The bridge reads a setter's data object only to word a refused leaf-covariate update
  (`predictorUpdateOrRefuse` in [R_interface_bartcore.cpp](../../src/R_interface_bartcore.cpp)); it reads values from a
  data object at creation, `$setData`, a model change, a data handle and a re-creation.

Premises, run 2026-12-17 on a shipped library built from main's code at 26fef62a9 (no R or `src/` change since
2026-12-15) and on 0.9-34, 20,000 rows, 14 numeric columns and a 26-level factor, 75 trees, one chain, one thread,
each figure the median of 7 timed loops:

- **One iteration** takes 3.15 ms. `$setResponse` and `$setOffset` take 150 us, `$setWeights` 250 us. A column's
  `$setPredictor` takes 2.25 ms on a formula sampler and 3.15 ms on the matrix interface, where main copies the
  whole matrix; a whole-matrix `$setPredictor` takes 6.8 ms; a partial (`forceUpdate = "partial"`) update 4.0 ms.
- **The bookkeeping alone**, in a reference-class field holding an S4 object: a slot write is 25 us; a frame
  column's write 30 us; a column written into a matrix held whole in the frame copies the matrix, 0.2 to 0.3 ms
  at 15 columns, 1.9 ms at 100 and 4.3 ms at 500; splitting a whole matrix into frame columns takes 0.5 to 0.8 ms
  at 15 columns, 5.6 ms at 100 and 15 ms at 500; putting a whole matrix in as one column takes 20 us, and so
  does recording a column's new values beside the frame.
- **A saved sampler writes its data once.** It saves at 2.455 MB (its data 2.338 MB), against 2.561 MB on
  0.9-34; the matrix-interface sampler 2.458 MB. The design note's "4.55 MB, the data written twice" and its call
  30 are stale: the item saved-sampler-data-twice was fixed on 2026-11-09 (dec-A318, dec-A319:
  [`pinBorrowedSlices`](../../src/R_interface_bartcore.cpp) holds only the sparse vectors a CSC build points into,
  [`releaseOwnedSlices`](../../src/R_interface_bartcore.cpp) lets them go) and its TODO entry was removed at
  171eb74b3. Nothing of it is left for this plan.
- **0.9-34** held the user's matrix in `s$data@x` as given (`colnames()` `NULL` for an unnamed one), and its
  setters wrote `s$data@x`, `@y` and `@offset` at every call, also under `updateState = FALSE`; only the stored
  state waited for `storeState()`. So 0.9-34 never deferred the data.
- **`model.frame(s$data)` on main**: the matrix interface gives one column per matrix column (`V1`, `V2`, `V3` for
  an unnamed matrix); `y ~ poly(w, 2) + z` gives `poly(w, 2)` whole, as lm's frame does, from a block whose
  columns are `poly(w, 2).1`, `poly(w, 2).2`, `z`.
- **Reads to move.** In `R/`, 470 lines read or write `@x`, `@y`, `@weights` or `@offset`, about 35 of them a
  sparse matrix's own `@x`; 101 read a sampler's data by `$data@` directly, 18 read `attr()` of `data@x`. In the
  tests, 572 lines in 104 files read `$data@x`, `@y`, `@weights` or `@offset` of a sampler (908 lines in 124 files
  read those slots of any object); `extract(..., "predictors")` appears in 2 package files and 9 test files. The
  vignettes dbarts-as-a-component and working_with_saved_trees read `s$data@x`.
- **Consumers.** stan4bart reads a sampler's data in four places: `sampler$data@y` and `sampler$data@weights` in
  `install_bart_range`, `data@offset` in `restoreBartSampler`, and `colnames(samplers[[1L]]$data@x)` in its
  multivariate fit (`mvbart`, new since the design); its bundle cuts `@x` and `@x.test` to no rows and splices
  `fit$bartData@x` back at a rebuild. bartCause reads `attr(fit$fit$data@x, "term.labels")` twice, which dec-B686
  keeps answering; its `data.rsp` is its own `keep.data = FALSE` object, untouched. treatSens reads no slot; like
  stan4bart it calls [`dbarts_sampler_setResponse`](../../inst/include/dbarts/dbarts.h) and
  [`dbarts_sampler_setOffset`](../../inst/include/dbarts/dbarts.h) every iteration.

Premises of the board item and the design note that main contradicts:

- The second copy of a saved sampler's data (the note's In short, 2.6, call 30 and its last cost): fixed, above.
- The note's setters table lists `$setCounts`: removed by dec-B628, a count response going through `$setResponse`
  as its formula writes it. The binomial family (successes and failures) is not in the note at all.
- The note's 2.8 refuses `$setData` on a one-forest sampler handed a several-forest sampler's data: dec-B762 takes
  the rows and drops the bases, built.
- The note's call 24 splits a matrix term into a column each: revised by dec-B805.
- The board item names "stan4bart's three reads of sampler$data": there are four, and the bundle.
- The note's sizing (about 600 new and 360 changed lines of R, 740 test lines) is low: the reads grew with the
  families and doors added since 2026-11-08.

## Constraints

- No `src/` change, no change to `inst/include/dbarts/dbarts.h`, no engine change. If a slice finds it needs one,
  it stops and the change is planned on its own.
- No draw moves but dec-B688's. The engine is handed the values it is handed today, in the same layout.
- No object a user is handed carries a deferred update: `s$data`, `dbartsSpec()`'s `data`, a copy, a reload.
- A block-holding user object (`keep.data = FALSE`, `dbartsData(x, y)`) keeps its real slots (dec-B674).
- The flat C API's setters write no frame (call 42, kept; see [Calls](#calls)).
- Out of scope: the never-run sampler's reload (dec-B864, its own board item); a test frame in place of `x.test`
  (call 29); bartCause's and stan4bart's other examination items (consumer-slot-writes); call 21.
- Nothing saved by a development build is owed a reader (dec-B461).

## The doors

| door | after part 2 |
|---|---|
| `dbarts(f, d)`, `bart(f, d)`, `dbarts(x, y)`, `dbarts(o)`, `dbartsSpec(o)`, `bart(o)`, `rbart_vi(o)`, `xbart(o)`, [`ingestHurdleData`](../../R/bart.R), `new("dbartsSampler", ...)`, `$setData(o)` | the sampler's data made with the model frame (slice 2) |
| `s$data`, `dbartsSpec(o)$data` | the frame-holding kind; a deferred update folded in on read (slice 4) |
| `model.frame(s$data)`, `nobs(s$data)` | read the frame, decoded where exact (dec-B685, dec-B755, dec-B756), matrix terms whole (dec-B805) (slice 2) |
| `s$data@x`, `@y`, `@weights`, `@offset` | stand-ins naming `model.frame()`; `x`'s carries the coding record's attributes (dec-B686); `weights` and `offset` `NULL` where absent (slice 2) |
| `$setResponse`, `$setOffset`, `$setWeights`, `$setCategoryOffset`, a plain column's `$setPredictor`, partial updates, [`updatePredictorPerObservationJointly`](../../R/updatePredictorPerObservationJointly.R) | write their column (slice 2) |
| a column of a matrix term, the whole-matrix `$setPredictor` | write in slice 2; defer in slice 4 |
| `$setForestBasis`, `$setForestWeights`, `$setActiveRows` | write `(basis.<label>)`, `(forest.weights.<label>)`, `(active)` (slice 3) |
| `$copy()`, save and reload, `$setState`, `$installTrees` | read the frame; the two fields gone (slices 2 and 3) |
| `extract(s, ...)` | R's own "no applicable method" (slice 1) |
| `dbartsData(f, data = e)`, an environment | holds the frame shape (dec-B683; slice 2) |
| `$setTestPredictor`, `$setTestOffset`, `predict` | unchanged (call 29) |

## Slice 1: every read through one door

Tier: R surface, no draw change ([Process by risk](README.md#process-by-risk)): `extract()` on a sampler goes.
Files: a new `R/dataAccess.R`; the reads in `R/dbarts.R`, `R/bartcore.R`, `R/bart.R`, `R/spec.R`, `R/A_class.R`,
`R/model.R`, `R/partialDependence.R`, `R/data.R`, `R/xbart.R`, `R/utility.R`, `R/dataFrame.R`, `R/rbart.R`,
`R/mixedMatrix.R`, `R/generics.R`, `R/updatePredictorPerObservationJointly.R`; [.lintr](../../.lintr); `NAMESPACE`;
`man/extract.dbartsSampler.Rd` (deleted), `man/dbartsSampler-class.Rd`, `_pkgdown.yml`; tests.

### Steps

1. Accessors in `R/dataAccess.R`, each answering on today's block-holding object: the predictors as the engine
   reads them, the response, weights and offset, their writers for the setters, the coding record's attributes
   (term labels, terms, factor levels), and two helpers for a sparse matrix's or sparse vector's `@x`. Slice 2
   changes their bodies only. About 90 lines.
2. Every package read and write of the four slots moves to them: about 430 lines.
3. A custom linter in [.lintr](../../.lintr), beside the existing one: `@x`, `@y`, `@weights` and `@offset` in `R/`
   outside `R/dataAccess.R` are refused. Tests are not linted by it (call C7). About 30 lines.
4. `extract(s, "predictors")` goes (dec-B692): [`extract.dbartsSampler`](../../R/generics.R) and its argument check,
   the `NAMESPACE` entry, the help page and its `_pkgdown.yml` entry. The package's own calls (the draw path in
   `R/dbarts.R`, `R/partialDependence.R`) read the accessor. `dbartsSampler-class.Rd` points to
   `model.frame(s$data)`. About 40 lines removed.
5. Tests: each read of a sampler's `$data@x`, `@y`, `@weights` or `@offset` moves to `model.frame(s$data)` with
   `model.response()`, `model.weights()` and `model.offset()` where the test means the model's values, which main
   already answers, and to `dbarts:::` accessors where it pins the coded block; `extract(s, "predictors")` in 9
   files likewise. Reads of a block-holding user object's slots stay. About 620 lines in about 110 files.

### Pins (fail before, pass after)

- `extract(s)` and `extract(s, "predictors")` stop with R's "no applicable method".
- The lint rule: a planted `data@x` read in `R/bart.R` fails `lintr::lint_package()`; a planted `sparse@x` in
  `R/dataAccess.R` does not.

### Guards (pass before and after)

- The full suite once in one process; the touched files against main's library and the slice's give the same
  results. The equivalence trio bitwise; the four snapshot files.

Mutants for the review: an accessor reading the wrong slot (`y` for `offset`): the suite fails; the linter's
pattern dropping `@weights`: the planted-read pin fails.

### Gates

Lint (`lintr::lint_package()` against the slice's library: REQUIRED, the new linter runs nowhere else), air,
rc-codoc, win-drift, doc-freshness; the full suite once (110 touched files make it the touched-file gate);
`pkgdown::check_pkgdown(".")` (a topic removed); the equivalence trio bitwise and the four snapshot files on the
reference build. CI runs check, sanitizers and the rest.

## Slice 2: the sampler's data holds the model frame

Tier: R surface, no draw change. Files: `R/A_class.R` (slots, validity), `R/dataAccess.R` (bodies),
`R/dataFrame.R` ([`resolveDataObject`](../../R/dataFrame.R), [`model.frame.dbartsData`](../../R/dataFrame.R),
[`nobs.dbartsData`](../../R/dataFrame.R), the stand-ins), `R/data.R`, `R/bartcore.R` (the setters, the engine view
at each bridge call), `R/dbarts.R` (creation, [`recreatePointer`](../../R/dbarts.R), `$copy`, `$setState`,
`$installTrees`), `R/bart.R` (the hurdle and hazard cuts), `R/xbart.R` (the folds), `R/spec.R`;
`man/dbartsSampler-class.Rd`, `man/dbartsData.Rd`, the `model.frame` methods page, `man/makeind.Rd`, the two
vignettes, `inst/NEWS.Rd`.

### Steps

1. Slots: `model.frame` (a data frame, set on a sampler's data and an environment's object) and `x.sparse` (a
   sparse-bearing design's sparse columns as one `dgCMatrix`, call 33). On a sampler's data `counts`, `status`,
   `na.action` and the training row names are read from the frame (calls 32, 34, 35) and the slots stay `NULL`;
   `rows` is `NULL`, the frame holding the rows in. Validity per kind: the frame's row count, its response's and
   each per-row column's length agree. About 50 lines.
2. The frame, made by the resolution at every door of the table's first row. Columns: the response as the
   sampler reads it (coded doubles for a factor or logical response, call 23; an aft fit's time with `(status)`,
   call 34; a binomial or multinomial fit's count matrix as the formula wrote it, call 35 and C5); each predictor
   as lm's frame holds it, a factor as a factor of the recorded levels, a character column as one (call 26), a
   matrix term (`poly()`, `scale()`, a matrix variable) whole under its own column names, none where it had none
   (dec-B805); under `factors = "indicators"` the indicator columns (call 25); `(weights)`; `(offset)`, the summed
   offset (call 27); `(offset.category)`. Terms built from the frame's own columns, the response first and no
   `offset` attribute (call 38). The matrix interface's frame is `y` and `x`, the matrix whole as handed in (Q2;
   its alternative is a column each, main's `model.frame()` today). From a frame-keeping object it is made in the
   build's order (call 20); from a block-holding one the block's columns are shared and a matrix term's columns
   joined once. The bases stay in their slot until slice 3. About 150 lines.
3. The engine view: one function makes today's block-holding layout from the frame before each bridge call that
   reads values (creation, a data handle and creation from it, `$setData`, `$setModel`, the forests' model change,
   [`recreatePointer`](../../R/dbarts.R), and [`rawPredictorMatrix`](../../R/dbarts.R) for `$setState` and
   `$installTrees`): dense columns shared, an integer or logical column turned to doubles, a matrix term split into
   the columns the block names (`poly(w, 2).1`), `x.sparse` as the sparse part, the record's attributes set; the
   matrix interface's `x` handed as the matrix itself. A setter's bridge call is handed the record with the column
   names and no values, which is all the bridge reads there. About 50 lines.
4. The setters write their column: `$setResponse` (and `(status)`; a count matrix), `$setOffset` (`(offset)`, gone
   for `NULL`), `$setWeights`, `$setCategoryOffset`, `$setPredictor` of a plain column (a factor matched by label,
   as today), the partial update and the joint update (the merged column), `$setPredictor` of a matrix term's
   column (the term copied, as main copies the matrix interface's today) and the whole-matrix `$setPredictor`
   (every predictor column; split in R, about 0.5 ms at 15 columns, until slice 4 defers it). The records the
   sampler writes (`missing.seen`, `cutPoints`, `response.range`, `forest.calibration`, `standardization`) are
   unchanged. About 85 lines.
5. Stand-ins on a sampler's data (dec-B686): `x`'s carries `term.labels`, `factor.levels`, `varTypes`, `terms`
   and `drop` and no `dim`, so `nrow()`, `colnames()`, `[` and `as.matrix()` stop and `attr()` answers; `y`,
   `weights` and `offset` as on a user's object, `NULL` where absent. The wording names `model.frame()`, as part
   1's does. About 15 lines.
6. `model.frame(s$data)` reads the frame: the response decoded to its recorded type and levels, a Surv rebuilt,
   a character column back to characters, the formula's terms with the `offset()` terms removed and their sum in
   `(offset)`, a matrix term as held (no join), a sparse column sparse (dec-B756); the rest as held (dec-B685).
   The interim help sentence on an unnamed matrix of several columns (dec-B805's agent call) goes: held whole, it
   comes back unnamed. `nobs(s$data)` counts the frame's rows in. About 40 lines changed.
7. The internal row cuts (the hurdle's parts and merge, the hazard's person-period expansion, `xbart()`'s folds)
   cut the frame and clear its `na.action` (calls 13, 43).
8. An environment's object (dec-B683) holds the frame shape, its slots stand-ins. About 5 lines.
9. Help: the data field, the stand-ins, the frame's columns, `model.frame(s$data)` against lm's frame (dec-B685's
   list); the vignettes read `model.frame(sA$data)$theta` and the tree variables by name. NEWS: part 1's entry
   extended: "A sampler's data holds the model frame, which its setters write; its x, y, weights and offset slots
   no longer hold the matrix and the response: model.frame(sampler$data) returns them."
10. Tests: the stored-shape pins that slice 1 left on `dbarts:::` accessors, where they pinned the old storage.

### Pins (fail before, pass after)

- `model.frame(s$data)` equals `model.frame(lm(f, d))`, names, classes and values, for: `y ~ X` with an unnamed
  two-column matrix (main names its columns "1" and "2"), `scale(x2)`, `cbind(q = x)`, `poly(w, 2)`, a factor
  and a character column, and with dec-B685's listed differences only (the summed offset, indicators, counts,
  doubles for integers, the sampler's own columns) for `offset()` terms, a factor response under probit, an
  ordinal response, a binomial `cbind()`, a multinomial factor, `Surv()` under aft and hazard.
- The matrix interface (under Q2's recommendation): `model.frame(s$data)$x` is `identical()` to the matrix
  handed in, an unnamed one unnamed.
- After each setter of step 4, its column holds what it was given, and `model.response()`, `model.weights()` and
  `model.offset()` of the frame equal what the sampler runs on.
- The stand-ins: `nrow(s$data@x)` and `s$data@y[1]` stop naming `model.frame()`; `attr(s$data@x,
  "term.labels")` and `"factor.levels"` answer as on main; `is.null(s$data@weights)` on an unweighted sampler.
- A hurdle part's and a fold's frame carry no `na.action`.

### Guards (pass before and after)

- Draws: a seeded battery run against main's library and the slice's, compared bitwise: each family and
  interface, each setter of step 4 between runs, `$copy()`, `saveRDS()` and `readRDS()` with a run after,
  `$setData(s$data)`, `$setState`, `$installTrees`, `xbart()`, the hurdle, hazard and aft, a sparse and a mixed
  design. The equivalence trio bitwise; the four snapshot files; the exact gates in quick (a fit carries a new
  data shape).
- Saved size: the premises' sampler within 0.01 MB of main's 2.455 MB; a `keepTrees` fit within 0.01 MB.
- The refusals the bridge words from the data object (a leaf covariate's refused update) read as on main.
- Speed: `benchmarks/R/bench-sampler.R` against bench-sampler-127f04ee within 1.05 on every arm (the
  setPredictor accept and reject arms and the offset Gibbs step are the setters'); the whole-matrix setter is
  allowed its 0.5 ms until slice 4.
- bartCause's `attr(fit$fit$data@x, "term.labels")` reads, and stan4bart's suite with slice 5's patch.

Mutants for the review: a setter not writing its column (the frame pin fails); the engine view splitting a matrix
term in another order (the draw battery fails); an integer column handed unconverted (the battery or the bridge
fails); the stand-in carrying `dim` (the stand-in pin fails); `na.action` kept at a cut (the cut pin fails); the
response not decoded (the probit pin fails).

### Gates

Slice 1's, with the exact gates in quick and the speed compare. The equivalence trio bitwise is the gate for
the engine view.

## Slice 3: the sampler's own per-row columns

Tier: changes draws, for one ruled call (dec-B688); no engine change. Files: `R/A_class.R`, `R/dataAccess.R`,
`R/dbarts.R` (the two fields go; `getPointer`, `$copy`, `$setState`), `R/bartcore.R`
([`bartcoreSamplerSetActiveRows`](../../R/bartcore.R), [`bartcoreSamplerSetData`](../../R/bartcore.R)),
`R/forestBasis.R` (the held basis read), `man/dbartsSampler-class.Rd`.

### Steps

1. `(basis.<label>)`, a forest's basis, a number or a two-level factor, replaces the `bases` slot on a sampler's
   data (call 28); `basis.levels`, `basis.scale` and `basis.written` stay as records. The reader beside a sampler's
   data reads a held basis from it by its written expression (dec-B706). About 25 lines.
2. `(forest.weights.<label>)` (call 40) and `(active)` (dec-B688) replace the fields `forestWeights` and
   `activeRows`; their setters write the columns; re-creation, `$copy()` and `$setState` read them from the frame
   instead of re-applying fields. `$setData(s$data)` keeps the mask; data from `dbartsData()` carry none. About
   45 lines added, 60 removed.
3. Help: `$setActiveRows`, `$setForestWeights` and `$setData` no longer say the mask rides a field and is cleared;
   `$setData(s$data)` keeps it. `model.frame(s$data)` shows the three kinds of column (dec-B685).

### Draws that move

- D1 (dec-B688). `$setData(s$data)` on a sampler whose mask `$setActiveRows` set: the mask stays; today it is
  cleared. `$setData` stays refused on a sampler of several forests, so forest weights never meet it.

No equivalence scenario calls `$setData` after `$setActiveRows` (the implementer confirms by a scan of the three
harnesses and the four snapshot files; any found is listed in the landing note).

### Pins (fail before, pass after)

- D1: after `$setActiveRows(a)` and `$setData(s$data)`, the next draws are `identical()` to those of the same
  sampler without the `$setData` call (the sibling), and `model.frame(s$data)[["(active)"]]` is `a`.
- `$copy()` and a reload carry the mask and forest weights from the frame, draws identical to the sibling.

### Guards

- bcf-equivalence (its basis scenarios, `set_treatment` and `masked` among them) and multinomial-equivalence bitwise; part 1's D1 to D6 pins
  in `test-basis-doors.R`.

Mutants for the review: the mask column dropped at `$setData` (D1 fails); a held basis read by position, not
label (the reordered-list pin of part 1 fails); a reload not reading `(forest.weights.<label>)` (the reload pin
fails).

### Gates

Slice 2's.

## Slice 4: the deferral (dec-B805)

Tier: R surface, no draw change. Built as Q1 is answered; below is the recommended form, the setters deciding by
cost with no switch. Files: `R/A_class.R`, `R/dataAccess.R`, `R/dbarts.R` (the `data` accessor), `R/bartcore.R`,
`man/dbartsSampler-class.Rd` (the Saving section).

### Steps

1. An internal slot on a data object, `pending`: `NULL` except on the data a sampler holds. It is the stale mark
   and the values: per engine column, the newest vector a column's setter gave for a column of a matrix term; or
   the whole matrix (or data frame) the whole-matrix setter gave, the frame's predictor columns then dropped, so
   a stale frame never holds two copies of the predictors. About 30 lines.
2. The deferring setters, chosen by kind: a column setter on a matrix-valued column of the frame (a formula's
   matrix term, the matrix interface's `x`), and the whole-matrix setter on a frame of separate predictor
   columns. Each records its values (about 20 us) instead of copying or splitting. Every other setter writes its
   column at once (about 5 us over today's slot write). No size threshold (call C4). About 20 lines.
3. The fold: the `data` accessor of [`dbartsSampler`](../../R/dbarts.R) folds the pending values into the frame,
   stores the result and returns it, so `s$data`, `model.frame(s$data)`, `$setData(s$data)`, `dbarts(s$data)` and
   `dbartsSpec()` all see the current frame. The engine view and [`recreatePointer`](../../R/dbarts.R) fold first;
   the accessors that read names, dimensions or the record do not; a partial update of a pending column reads
   the pending vector. About 30 lines.
4. Save and reload: R runs no package code when it saves an object, so the save cannot fold (call C2). The saved
   sampler carries the pending values beside the frame, and the first read or re-creation after the reload folds
   them; nothing reads the frame stale. A sampler saved with a column of a matrix term pending saves that column
   twice at most; the help's Saving section says so in a sentence.

### Pins (fail before, pass after)

- After `$setPredictor(v, j)` on the matrix interface and on a `poly()` term's column: `s$data` folds,
  `model.frame(s$data)` holds `v`, and the held data's `pending` is then `NULL`.
- `saveRDS()` and `readRDS()` with a column pending: the reloaded sampler's frame holds `v` and its next draws are
  `identical()` to a sampler that never deferred (slice 3's library, by the cross-library battery).
- After a whole-matrix `$setPredictor` on a formula sampler, the held frame has no stale predictor columns.

### Guards

- Slice 2's draw battery and speed compare; `$setPredictor(v, j)` on the matrix interface at 20,000 rows and 15
  and 100 columns no slower than main's (a timing probe of a few seconds, recorded in the landing note).

Mutants for the review: the accessor not folding (the fold pin fails); the re-creation not folding (the reload
pin fails: the engine built on the stale column draws otherwise); the whole setter keeping the stale columns
(the no-stale-columns pin fails).

### Gates

Slice 2's.

## Slice 5: the consumers

Tier: R surface, in stan4bart's repository, prepared against slice 4's library. Its patch also runs on main's
dbarts (`model.frame()` of a sampler's data answers there, decoded from the block), so it lands on stan4bart's
main before dbarts' merge, and the revdep-smoke workflow checks the pairing (call C9). From the examination in the
note's 2.5 and dec-B687:

- `install_bart_range` reads the response and weights with `model.response()` and `model.weights()` of
  `model.frame(sampler$data)`; `restoreBartSampler`'s offset check with `model.offset()`. 3 lines.
- The bundle keeps no sampler data: the fit keeps the `dbartsSpec()` call it made, and a rebuild evaluates it on
  `fit$bartData` to make the sampler's data, then restores the state as today (dec-B687). About 12 lines; the
  bundle loses its data (0.007 MB at 750 rows).
- `mvbart` names its split counts from the frame it built rather than `colnames(samplers[[1L]]$data@x)`. 1 to 2
  lines.
- Pins: a `keepTrees` fit saved, reloaded and rebuilt predicts `identical()` to the live one, before and after;
  a multivariate fit identical; stan4bart's suite against main's dbarts and against slice 4's.
- bartCause: no change. Its suite and `bartc()` and `bcf()` fits identical against slice 4's library, its
  `term.labels` reads among them. treatSens: no change; its suite.

## Cost

Lines of R (added / changed / removed), test lines (moved / new), agent hours (implementer + review + fix round):

| slice | R | tests | help, docs | hours |
|---|---|---|---|---|
| 1 accessors, lint rule, `extract()` | 90 / 430 / 40, lint rule 30 | 620 / 20 | 2 pages, pkgdown | 5 + 2 + 1 |
| 2 the frame | 400 / 150 / 90 | 150 / 260 | 4 pages, 2 vignettes, NEWS | 9 + 2.5 + 2 |
| 3 per-row columns | 70 / 40 / 60 | 40 / 90 | 1 page | 3 + 2 + 1 |
| 4 the deferral | 80 / 30 / 0 | 0 / 110 | 1 sentence | 3.5 + 2 + 1 |
| 5 consumers | stan4bart about 18 | stan4bart about 15 | | 2 + 1 + 0.5 |
| plan critique, records | | | | 1.5 + 1 |

About 38 agent hours, above the note's sizing: the reads to move grew (430 lines against 360, 620 test lines
against 740 counted then as an upper bound by name), and dec-B805's deferral and the binomial family are new. The
bridge's 15 lines (call 31) are not built (C1).

## Records

At the landing: ledger entries for the calls below and the builders'; this plan's Landing note and Status; the
design note's Status line, its stale call 30 and its sizes marked as corrected here; the board items
basis-references-part-2 and extract-predictors-not-samples Done; the plans and design indexes. NEWS: slice 2's
extension of part 1's entry; nothing for `extract(s)` or the mask, which no release had.

## Verification

- `R_LIBS=<lib> Rscript -e 'tinytest::test_package("dbarts", lib.loc = "<lib>")'` once in one process: 0 failed;
  each new pin fails against main's library.
- On a `--preclean` reference install: `Rscript benchmarks/R/equivalence.R compare
  benchmarks/baselines/equivalence-5ae9275e.rds --bitwise --strict-coverage` and the bcf and multinomial
  harnesses against their current files: 55, 19 and 11 "identical draws" lines, no "max |z|" line; the four
  snapshot files 0 failed.
- The exact gates of `.github/workflows/exact-gates.yaml` with `quick`; the bench-sampler compare on a quiet
  window.
- The cross-library draw battery (slices 2 to 4): every fit `identical()` to main's, D1 aside.
- Each gate of [Process by risk](README.md#process-by-risk) on its own exit status ([Gate hygiene](README.md#gate-hygiene)).

## Calls

### For the maintainer

- **Q1, dec-B805's open point: a switch for the deferral, or the setters decide by cost.** Sized: two setters only
  would copy or split a whole matrix, a column's setter on a matrix term (0.2 to 0.3 ms at 15 columns, 1.9 ms at
  100, 4.3 ms at 500, against an iteration of 3.15 ms at 15) and the whole-matrix setter on a frame of columns
  (0.5 to 0.8 ms at 15, 5.6 ms at 100); every other setter writes one column for about 5 us over today. With the
  fold at every read and re-creation, a deferred frame is never seen stale, and a save carries the pending values,
  so a switch would change only speed and, in one case, a saved size. 0.9-34's `updateState` deferred the state,
  never the data. Shown: (a) the setters decide by kind, no switch, recommended; (b) `control@updateState`
  (dec-A14) governs it too: under `TRUE` every setter writes its column, under `FALSE` the two defer, and
  `storeState()` folds; (c) a new control setting for it. Cost: (a) as slice 4; (b) and (c) about 20 lines and a
  help sentence more.
- **Q2, the matrix interface's frame.** `dbarts(x, y)`'s `model.frame(s$data)`: (a) `y` and `x`, the matrix whole
  as handed in, its own column names or none, as lm's frame holds `y ~ x` and as 0.9-34's `s$data@x` held it,
  recommended; a column's setter then defers (slice 4), and a matrix kept beside its sampler is held once, not
  twice (the note's cost "held twice in a session", 2.4 MB at 20,000 by 15, goes); (b) a column each, as main's
  `model.frame(s$data)` shows today, placeholder names `V1`, `V2` for an unnamed matrix; a column's setter then
  writes one column and the whole-matrix setter defers.

### Agent calls

Each with its alternative, for the close-out (dec-B629); the landing does not wait for them.

- C1. The bridge's whole-matrix split (call 31) is not built: the deferral absorbs the split, so `src/` is
  untouched. Alternative: the 15-line bridge entry, the split at 0.08 ms in one copy, and the whole setter writing
  at once.
- C2. dec-B805's "a save updates it from the sampler first" is met by the saved object carrying the pending values,
  folded at the first read or re-creation after reload: R calls no package code at a save, and the engine keeps
  codes, not values, so nothing can be read back from it. Alternatives: an ALTREP column whose serialized form is
  computed at the save (about 150 lines of C, an API R marks experimental); or `storeState()` folding, as 0.9-34's
  state needed it (Q1's (b)).
- C3. The pending values live on the held data object as an internal slot that the `data` accessor folds away,
  so `$copy()` and a save carry them and no object a user is handed holds one. Alternative: a sampler field, as
  the mask is today, which data, model and state keep apart less cleanly.
- C4. Deferral by kind of setter, never by a size threshold. Alternative: defer above n times p cells, which is an
  arbitrary cap and makes the speed depend on the data's shape.
- C5. A count response's column holds the count matrix as glm's frame holds `cbind()`: the binomial family's
  successes and failures, as call 35 holds a multinomial one's, the trials made from it where read. Alternative:
  the trials stored beside it, a second copy.
- C6. The tests move to `model.frame(s$data)` in slice 1, on main's decoded frame, so slice 2 changes storage with
  few test edits. Alternative: the tests move with slice 2, one larger diff.
- C7. The lint rule covers `R/` only. Tests read the slots of block-holding user objects, which keep them.
  Alternative: tests too, with an exemption per user-object read.
- C8. A sparse matrix's own `@x` goes through two helpers in the accessors' file, so the rule has no exemption
  list. Alternative: a `nolint` comment at each of about 35 sites.
- C9. stan4bart's patch runs on both dbarts shapes and lands before dbarts' merge. Alternative: lockstep, as part
  1 (dec-A406), which this patch does not need.
- C10. `extract()` on a sampler gets R's own "no applicable method": no release had the method, so no tombstone is
  owed. Alternative: a stop naming `model.frame(s$data)`.
- C11. The flat C API's setters still write no frame (call 42): `model.frame(s$data)` shows the last values given
  through R. dec-B805's accurate frame reaches this: the engine holds the response and offset, so a read could
  pull them back when a C call changed them. Its users (stan4bart, treatSens) read no frame after a C call, and
  stan4bart's bundle keeps no data (dec-B687). Alternative: a change counter in the holder and a read pulling the
  response and offset back, about 40 lines in the bridge, no header change.
- C12. Slices 1, 2 and 4 take the R-surface tier with a sonnet review that runs its mutants, since no draw moves
  and the cross-library battery and the equivalence trio are the draw oracle; slice 3 takes the changes-draws tier
  for D1. Alternative: an opus review on slice 2, which touches every setter.
- C13. Integer and logical predictors are held as the build read them only until the engine view turns them to
  doubles; the frame holds doubles, as dec-B685's list says. dec-B805's "lm's frame exactly" is read as not
  revising that list. Alternative: the build's types kept in the frame until a setter writes the column.
- C14. A new file, `R/dataAccess.R`, holds the accessors alone, so the lint rule exempts one small file.
  Alternative: the accessors in `R/dataFrame.R` beside the stand-ins.
