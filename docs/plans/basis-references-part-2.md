# basis-references, part 2: the sampler's model frame

Status: LANDED 2026-12-18 in PR #103 (slices 1 to 4, the speed fix and extract-predictors-not-samples; stan4bart's slice 5
on its main at 08bbf56; dec-A601, [Landing note](#landing-note)). Design:
[basis-references.md](../design/basis-references.md), sections 2.4 to 2.6, as revised by dec-B805; part 1 landed
2026-11-10 ([basis-references-part-1.md](basis-references-part-1.md)). Rests on dec-B678 as revised by dec-B805,
dec-B679, dec-B685, dec-B686, dec-B687, dec-B688 and dec-B692, with the later rulings that touch a sampler's data:
dec-B753 (the data field read-only), dec-B755 and dec-B756 (what `model.frame(s$data)` shows), dec-B762 (`$setData`
takes a several-forest sampler's rows), dec-B628 (`$setCounts` removed) and dec-B875 (an aft `$setResponse` reads a
Surv). Board item extract-predictors-not-samples is folded in (dec-B692). The maintainer ruled both questions on
2026-12-17 ([Calls](#calls)): slice 2's matrix interface holds the matrix whole (Q2, dec-B957) and slice 4 defers by
kind with no setting (Q1, dec-B958); none is open. A blind critique (2026-12-17) found twelve points, taken in below.

agent: slices 1 to 4 serial, each one sonnet implementer; slices 2, 3 and 4 an opus review that runs its mutants
(slice 2's engine view feeds every bridge call that reads values, slice 3 moves ruled draws, slice 4's fold comes
before every re-creation: built wrong, each moves draws); slice 1 a sonnet review (R surface) that runs its
mutants; slice 5 one sonnet implementer for stan4bart and one sonnet review.
rng: NEUTRAL for every call that runs today, but a sampler's data carrying the mask set by `$setActiveRows`:
`$setData(s$data)` keeps it (dec-B688, D1) and the creation doors handed `s$data` take it (call C15, D2), both in
slice 3. Expected bitwise against equivalence-5ae9275e (55), bcf-equivalence-38da480c (19) and
multinomial-equivalence-80b1c8d4 (11) after each slice; a moved stream is a stop.
budget: about 715 lines of R added, 725 changed and 190 removed over four slices; no `src/` or header change;
tests about 670 lines moved and 640 new; five help pages, two vignettes, one NEWS entry extended; about 35 lines in
stan4bart, none in bartCause or treatSens. About 70 agent hours (see [Cost](#cost)).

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
  not split into a column each). dec-B958 ruled that no setting shows the deferral (question Q1).
- Today on main a sampler's data is the block-holding object part 1 left: the predictors in `x` (a
  `dbartsMixedMatrix` on the formula path, a plain matrix or `dgCMatrix` on the matrix interface), `y`, `weights`,
  `offset`, the `bases`, `counts` and `status` slots, held in the field `dataHeld` behind the read-only accessor
  `data` of [`dbartsSampler`](../../R/dbarts.R) (dec-B753). The setters write those slots: for example
  [`bartcoreSamplerSetPredictor`](../../R/bartcore.R) through [`installPredictorColumns`](../../R/bartcore.R),
  [`bartcoreSamplerSetResponse`](../../R/bartcore.R), [`bartcoreSamplerSetOffset`](../../R/bartcore.R). The mask
  and the per-forest weights are the fields `activeRows` and `forestWeights`, re-applied at each re-creation;
  [`bartcoreSamplerSetData`](../../R/bartcore.R) clears the mask. `model.frame(s$data)` decodes the block on read
  ([`decodeBlockFrame`](../../R/dataFrame.R)); `extract.dbartsSampler` returns the coded block.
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

- **One iteration** takes 2.8 to 3.15 ms. `$setResponse` and `$setOffset` take 150 us, `$setWeights` 250 us. A
  column's `$setPredictor` takes 2.0 to 2.25 ms on a formula sampler and 2.3 to 2.4 ms on the matrix interface,
  where main copies the whole matrix (the critique's rerun and ours differ by machine load; the critique's 2.42
  against 2.04 is the cleaner pair); a whole-matrix `$setPredictor` takes 6.2 to 6.8 ms; a partial
  (`forceUpdate = "partial"`) update 3.3 to 4.0 ms.
- **Against main, no setter of part 2 is slower without a deferral.** The two that would copy or split a whole
  matrix already do on main: the matrix interface's column setter copies the matrix (above), and the
  whole-matrix setter on a formula sampler splits it into the block (6.5 ms against 6.2 on the matrix interface at
  15 columns, 33.7 against 33.3 at 100; the critique's run). So the deferral is a speed gain over main, not a
  guard against a regression. At 100 columns the matrix interface's column setter takes 4.4 ms on main against 2.6
  on 0.9-34, which wrote the column in place from C, with an iteration of 3.0 ms on main against 8.6 on 0.9-34;
  at 15 columns 2.3 ms on main against 2.8 on 0.9-34 (run, 5 timed loops).
- **The bookkeeping alone**, in a reference-class field holding an S4 object: a slot write is 25 us; a frame
  column's write 30 us; a column written into a matrix held whole in the frame copies the matrix, 0.2 to 0.3 ms
  at 15 columns, 1.9 ms at 100 and 4.3 ms at 500; splitting a whole matrix into frame columns takes 0.5 to 0.8 ms
  at 15 columns, 5.6 ms at 100 and 15 ms at 500; putting a whole matrix in as one column takes 20 us, and so
  does recording a column's new values beside the frame.
- **A saved sampler writes its data once.** It saves at 2.455 MB (its data 2.338 MB), against 2.561 to 2.577 MB
  on 0.9-34 (ours and the critique's runs); the matrix-interface sampler 2.458 MB. The design note's "4.55 MB, the data written twice" and its call
  30 are stale: the item saved-sampler-data-twice was fixed on 2026-11-09 (dec-A318, dec-A319:
  [`pinBorrowedSlices`](../../src/R_interface_bartcore.cpp) holds only the sparse vectors a CSC build points into,
  [`releaseOwnedSlices`](../../src/R_interface_bartcore.cpp) lets them go) and its TODO entry was removed at
  171eb74b3. Nothing of it is left for this plan.
- **0.9-34** held the user's matrix in `s$data@x` as given (`colnames()` `NULL` for an unnamed one), and its
  setters wrote `s$data@x`, `@y` and `@offset` at every call, also under `updateState = FALSE`; only the stored
  state waited for `storeState()`. So 0.9-34 never deferred the data.
- **0.9-34's matrix interface** refused an integer matrix ("x must be of type real") and turned a data frame into
  its model matrix, a factor into indicator columns (`a f.a f.b f.c i`); its column setter wrote `s$data@x` only
  when the update was accepted.
- **`model.frame(s$data)` on main**: the matrix interface gives one column per matrix column (`V1`, `V2`, `V3` for
  an unnamed matrix), an integer matrix as doubles, a data frame as its own columns (`y x2 f i`, the factor a
  factor); a `dgCMatrix` stops ("cannot coerce class dgCMatrix to a data.frame"); `y ~ poly(w, 2) + z` gives
  `poly(w, 2)` whole, as lm's frame does, from a block whose columns are `poly(w, 2).1`, `poly(w, 2).2`, `z`. An
  aft fit's `Surv(t, st)` column holds numeric log times. A hazard fit's frame has the person-period rows (1830 for
  60 subjects), a column named `Surv(t, st)` holding the 0/1 period events, and `period` last; `model.response()`
  of it stops. `survival::survSplit()`, the peer that makes such rows, names the 0/1 column by the status
  variable (`st`).
- **Tree variables**: `extract(fit, "trees")$var` indexes the engine's columns (`poly(w, 2).1`, `poly(w, 2).2`,
  `g`), which `colnames(extract(fit, "varcount"))` names on main; the vignette working_with_saved_trees reads them
  as `colnames(fit$fit$data@x)` in four places and hands `fit$fit$data@x[1:5, ]` to its tree walker.
- **Draws on main that are not bitwise** (board item copy-after-response-swap-ulp): `$setData(s$data)` on an
  unmasked gaussian sampler moves the next draws by up to 4.6e-15, and `$copy()` by 4.9e-15 (the critique's run).
  So a pin comparing either against an in-library sibling fails for reasons that are not this plan's; its expected
  draws come from main's library.
- **Reads to move.** In `R/`, 470 lines read or write `@x`, `@y`, `@weights` or `@offset`, about 35 of them a
  sparse matrix's own `@x`; 101 read a sampler's data by `$data@` directly, 18 read `attr()` of `data@x`;
  `sampler$data` is read about 220 times in `R/`, 68 of them in `R/bartcore.R`, besides the bare `data` field
  inside reference-class methods. In the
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
- The note's 2.4 sizes the cost of holding a matrix term whole as a regression a setter must avoid: main already
  pays it (above), so the deferral is a gain over main.

## Constraints

- No `src/` change, no change to `inst/include/dbarts/dbarts.h`, no engine change. If a slice finds it needs one,
  it stops and the change is planned on its own.
- No draw moves but dec-B688's and its reading at the creation doors (C15). The engine is handed the values it is
  handed today, in the same layout.
- No object a user is handed carries a deferred update: `s$data`, `dbartsSpec()`'s `data`, a copy, a reload.
- A block-holding user object (`keep.data = FALSE`, `dbartsData(x, y)`) keeps its real slots (dec-B674).
- The flat C API's setters write no frame (call 42, kept; see [Calls](#calls)). Revised since by dec-B963: a read
  copies in what they set (C11).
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
| `dbarts(s$data)`, `bart(s$data)`, `xbart(s$data)`, `rbart_vi(s$data)`, `dbartsSpec(s$data)`, `$setData(s2$data)` | take the data's `(active)` column as the creation mask (call C15, D2; slice 3) |
| `getTrees`, `plotTree`, `pdbart`, `getVariableCounts` | read the engine view, folded first where they read values (slices 2 and 4) |
| `extract(s, ...)` | R's own "no applicable method" (slice 1) |
| `dbartsData(f, data = e)`, an environment | holds the frame shape (dec-B683; slice 2) |
| `$setTestPredictor`, `$setTestOffset`, `predict` | unchanged (call 29) |

## Slice 1: every read through one door

Tier: R surface, no draw change ([Process by risk](README.md#process-by-risk)): `extract()` on a sampler goes.
Files: a new `R/dataAccess.R`; the reads in `R/dbarts.R`, `R/bartcore.R`, `R/bart.R`, `R/spec.R`, `R/A_class.R`,
`R/model.R`, `R/partialDependence.R`, `R/data.R`, `R/xbart.R`, `R/utility.R`, `R/dataFrame.R`, `R/rbart.R`,
`R/mixedMatrix.R`, `R/generics.R`, `R/updatePredictorPerObservationJointly.R`, `R/forestBasis.R`, `R/records.R`,
`R/plotTree.R`, `R/forestPrint.R`, `R/fittingLevel.R`; [.lintr](../../.lintr); `NAMESPACE`;
`man/extract.dbartsSampler.Rd` (deleted), `man/dbartsSampler-class.Rd`, `_pkgdown.yml`; tests.

### Steps

1. Accessors in `R/dataAccess.R`, each answering on today's block-holding object: the predictors as the engine
   reads them, the response, weights and offset, their writers for the setters, the coding record's attributes
   (term labels, terms, factor levels), and two helpers for a sparse matrix's or sparse vector's `@x`. Slice 2
   changes their bodies only. About 90 lines.
2. Every package read and write of the four slots moves to them: about 430 lines.
3. A custom linter in [.lintr](../../.lintr), beside the existing one: `@x`, `@y`, `@weights` and `@offset` of
   any object, read or written, in `R/` outside `R/dataAccess.R` are refused, by the parse tree's slot tokens
   (so `@x.test` and `@xinfo` pass). Tests are not linted by it (call C7). About 40 lines.
4. `extract(s, "predictors")` goes (dec-B692): `extract.dbartsSampler` and its argument check,
   the `NAMESPACE` entry, the help page and its `_pkgdown.yml` entry. The package's own calls (the draw path in
   `R/dbarts.R`, `R/partialDependence.R`) read the accessor. `dbartsSampler-class.Rd` points to
   `model.frame(s$data)`. About 40 lines removed.
5. Tests, only where the answer is the same before and after slice 2 (call C6): each read of a sampler's
   `$data@x` and `extract(s, "predictors")` (9 files) moves to the `dbarts:::` accessors, whose answers slice 2
   keeps; a read of `@y`, `@weights` or `@offset` moves to `model.response()`, `model.weights()` or
   `model.offset()` of `model.frame(s$data)` where main's answer is slice 2's (a gaussian, probit or count fit, by
   formula or matrix). The reads whose answer slice 2 changes (an aft or hazard response, a matrix-interface
   predictor read through `model.frame()`, a sparse design) stay for slice 2. Reads of a block-holding user
   object's slots stay. About 300 lines in about 70 files.

### Pins (fail before, pass after)

- `extract(s)` and `extract(s, "predictors")` stop with R's "no applicable method".
- The lint rule: in a scratch copy of `R/bart.R`, each of a planted read of `o@x`, `fit$data@y`, `d@weights` and
  `obj@offset`, and a planted write `o@offset <- v`, fails `lintr::lint_package()`; a planted `sparse@x` in
  `R/dataAccess.R` and a planted `o@x.test` in `R/bart.R` do not. `slot(o, "x")` and `attr(o, "x")` are escapes
  the rule does not see; the review greps for them in `R/`.

### Guards (pass before and after)

- The full suite once in one process; the touched files against main's library and the slice's give the same
  results. The equivalence trio bitwise; the four snapshot files.

Mutants for the review: an accessor reading the wrong slot (`y` for `offset`): the suite fails; the linter's
pattern dropping `@weights`, keyed on the object name `data`, or blind to the left of an assignment: a
planted-read pin fails; the pattern catching `@x.test`: its pin fails.

### Gates

Lint (`lintr::lint_package()` against the slice's library: REQUIRED, the new linter runs nowhere else), air,
rc-codoc, win-drift, doc-freshness; the full suite once (70 touched files make it the touched-file gate);
`pkgdown::check_pkgdown(".")` (a topic removed); the equivalence trio bitwise and the four snapshot files on the
reference build. CI runs check, sanitizers and the rest.

## Slice 2: the sampler's data holds the model frame

Tier: R surface, no draw change, with an opus review that runs its mutants: the engine view feeds every bridge
call that reads values, so a wrong one moves draws (call C12). Files: `R/A_class.R` (slots, validity),
`R/dataAccess.R` (bodies),
`R/dataFrame.R` ([`resolveDataObject`](../../R/dataFrame.R), [`model.frame.dbartsData`](../../R/dataFrame.R),
[`nobs.dbartsData`](../../R/dataFrame.R), the stand-ins), `R/data.R`, `R/bartcore.R` (the setters, the engine view
at each bridge call), `R/dbarts.R` (creation, [`recreatePointer`](../../R/dbarts.R), `$copy`, `$setState`,
`$installTrees`), `R/bart.R` (the hurdle and hazard cuts), `R/xbart.R` (the folds), `R/spec.R` (and its bridge
call `leafCovariateInfiniteMessage`), `R/fittingLevel.R` (`setModelForests` takes the data);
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
   `offset` attribute (call 38). The matrix interface's frame is `y` and a column `x` holding the matrix whole, a
   `dgCMatrix` sparse, an integer matrix as doubles (call C13), its own column names or none; a data frame handed
   to the matrix interface gives its own columns, as on main (Q2, dec-B957; the alternative, a column each as main's
   `model.frame()` shows today, was not chosen). A hazard fit's frame (call C16) holds the
   person-period rows, the 0/1 period events in a column named by the `Surv()` call's status argument as written
   (`st` for `Surv(t, st)`, as `survSplit()` names it; `(event)` for a `Surv()` with none), and `period` last; its
   terms are those of the binary model, so `model.response()` answers the events. From a frame-keeping object it
   is made in the build's order (call 20); from a block-holding one the block's columns are shared and a matrix
   term's columns joined once. The bases stay in their slot until slice 3. About 170 lines.
3. The engine view: one function makes today's block-holding layout from the frame before each bridge call that
   reads values (creation, a data handle and creation from it, `$setData`, `$setModel`, the forests' model change
   through `setModelForests`, `leafCovariateInfiniteMessage`, [`recreatePointer`](../../R/dbarts.R), and
   [`rawPredictorMatrix`](../../R/dbarts.R) for `$setState`, `$installTrees`, `getTrees`, `plotTree`, `pdbart` and
   `getVariableCounts`): dense columns shared, an integer or logical column turned to doubles, a matrix term split into
   the columns the block names (`poly(w, 2).1`), `x.sparse` as the sparse part, the record's attributes set; the
   matrix interface's `x` handed as the matrix itself. A setter's bridge call is handed the record with the column
   names and no values, which is all the bridge reads there. About 50 lines.
4. The setters write their column: `$setResponse` (and `(status)`; a count matrix), `$setOffset` (`(offset)`, gone
   for `NULL`), `$setWeights`, `$setCategoryOffset`, `$setPredictor` of a plain column (a factor matched by label,
   as today), the partial update and the joint update (the merged column), `$setPredictor` of a matrix term's
   column (the term copied, as main copies the matrix interface's today) and the whole-matrix `$setPredictor`
   (every predictor column; split in R, as main splits it into the block, until slice 4 defers it). The records the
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
   list); the vignette dbarts-as-a-component reads `model.frame(sA$data)$theta`; working_with_saved_trees names a
   tree's `var` by `colnames(extract(fit, "varcount"))` (call C17), the reader that names the engine's columns, in
   its four places, and hands its tree walker the predictor columns from the data it fit (`as.matrix(data[,
   names])`, the fit being numeric), where it handed `fit$fit$data@x[1:5, ]`; the ordered-factor sentence reads
   the codes from `as.integer()` of the factor. `extract()`'s help says the same of `var`. NEWS: part 1's entry
   extended: "A sampler's data holds the model frame, which its setters write; its x, y, weights and offset slots
   no longer hold the matrix and the response: model.frame(sampler$data) returns them."
10. Tests: the reads slice 1 left (an aft or hazard response, the matrix interface through `model.frame()`, a
   sparse design) move to `model.frame(s$data)`; the stored-shape pins slice 1 left on `dbarts:::` accessors, where
   they pinned the old storage. About 330 lines in about 50 files.

### Pins (fail before, pass after)

- `model.frame(s$data)` equals `model.frame(lm(f, d))`, names, classes and values, for: `y ~ X` with an unnamed
  two-column matrix (main names its columns "1" and "2"), `scale(x2)`, `cbind(q = x)`, `poly(w, 2)`, a factor
  and a character column, and with dec-B685's listed differences only (the summed offset, indicators, counts,
  doubles for integers, the sampler's own columns) for `offset()` terms, a factor response under probit, an
  ordinal response, a binomial `cbind()`, a multinomial factor, `Surv()` under aft (a `Surv` rebuilt, where main
  holds log times).
- The hazard frame: `nrow()` the person-period rows, names `st`, the predictors, `period`;
  `model.response(model.frame(s$data))` the 0/1 events the sampler runs on, where main's stops.
- The matrix interface (Q2, dec-B957): names `y`, `x`; `model.frame(s$data)$x` is `identical()` to
  the matrix handed in for a double matrix, named or unnamed; to the matrix turned to doubles for an integer one
  (C13); a `dgCMatrix` comes back `identical()`, where main stops; a data frame gives its own columns, as on
  main.
- After each setter of step 4, its column holds what it was given, and `model.response()`, `model.weights()` and
  `model.offset()` of the frame equal what the sampler runs on.
- The stand-ins: `nrow(s$data@x)` and `s$data@y[1]` stop naming `model.frame()`; `attr(s$data@x,
  "term.labels")` and `"factor.levels"` answer as on main; `is.null(s$data@weights)` on an unweighted sampler.
- A hurdle part's and a fold's frame carry no `na.action`.

### Guards (pass before and after)

- Draws: a seeded battery run against main's library and the slice's, compared bitwise: each family and
  interface, each setter of step 4 between runs and each followed by `$copy()` and by `saveRDS()` and `readRDS()`
  with a run after (a setter's column is read only at a re-creation, so a wrong one draws right until then),
  `$setData(s$data)`, `$setState`, `$installTrees`, `xbart()`, the hurdle, hazard and aft, a sparse and a mixed
  design. The equivalence trio bitwise; the four snapshot files; the exact gates in quick (a fit carries a new
  data shape).
- Saved size: the premises' sampler within 0.01 MB of main's 2.455 MB; a `keepTrees` fit within 0.01 MB.
- The refusals the bridge words from the data object (a leaf covariate's refused update) read as on main.
- Speed: `benchmarks/R/bench-sampler.R` against bench-sampler-127f04ee within 1.05 on every arm (the
  setPredictor accept and reject arms and the offset Gibbs step are the setters'); the matrix-interface and
  whole-matrix setters at 20,000 rows no slower than main's (a probe of a few seconds).
- bartCause's `attr(fit$fit$data@x, "term.labels")` reads, and stan4bart's suite with slice 5's patch.

Mutants for the review: a setter not writing its column (the frame pin fails); the engine view splitting a matrix
term in another order (the draw battery fails); an integer column handed unconverted (the battery or the bridge
fails); the stand-in carrying `dim` (the stand-in pin fails); `na.action` kept at a cut (the cut pin fails); the
response not decoded (the probit pin fails); a setter writing a wrong value into its column that the engine call
does not read (the battery's copy or reload after that setter fails); the hazard response named `Surv(t, st)`
(the hazard pin fails).

### Gates

Slice 1's, with the exact gates in quick and the speed compare. The equivalence trio bitwise is the gate for
the engine view.

## Slice 3: the sampler's own per-row columns

Tier: changes draws, for dec-B688 and its reading at the creation doors (call C15); no engine change; an opus
review that runs its mutants. Files: `R/A_class.R`, `R/dataAccess.R`,
`R/dbarts.R` (the two fields go; `getPointer`, `$copy`, `$setState`, the creation mask read from the data), `R/bartcore.R`
([`bartcoreSamplerSetActiveRows`](../../R/bartcore.R), [`bartcoreSamplerSetData`](../../R/bartcore.R),
`installCreationMask`, removed since), `R/dataFrame.R` (the doors' resolution), `R/forestBasis.R` (the
held basis read), `man/dbartsSampler-class.Rd`, `man/dbarts.Rd`.

### Steps

1. `(basis.<label>)`, a forest's basis, a number or a two-level factor, replaces the `bases` slot on a sampler's
   data (call 28); `basis.levels`, `basis.scale` and `basis.written` stay as records. The reader beside a sampler's
   data reads a held basis from it by its written expression (dec-B706). About 25 lines.
2. `(forest.weights.<label>)` (call 40) and `(active)` (dec-B688) replace the fields `forestWeights` and
   `activeRows`; their setters write the columns; re-creation, `$copy()` and `$setState` read them from the frame
   instead of re-applying fields. `$setData(s$data)` keeps the mask; data from `dbartsData()` carry none. About
   45 lines added, 60 removed.
3. The creation doors (call C15): `dbarts()`, `bart()`, `xbart()`, `rbart_vi()`, `dbartsSpec()` and
   `$setData()` handed data with an `(active)` column take it as the creation mask, through
   `installCreationMask` (removed since) at creation as a mask handed to the door is today, its scale read
   over the rows it keeps (dec-B296, dec-B363); a weighted nbinom fit installs no mask: its weights ride its data's
   `(weights)` column, so `bart(fit$fit$data)` takes them again (a guard). The same doors take an ordinal sampler's data, which hold
   the categories as 1 to K where `dbartsData()` holds a factor's from 0: `dbarts(s$data)` of an ordinal sampler
   stops today at "must be an integer category index" (the slice 2 review), and this step reads the ordinal
   sampler's codes as given (the data carry the mark `ordinalCodes`). About 15 lines.
4. Help: `$setActiveRows`, `$setForestWeights` and `$setData` no longer say the mask rides a field and is cleared;
   `$setData(s$data)` keeps it, and a new sampler made from a sampler's data takes it. `model.frame(s$data)` shows
   the three kinds of column (dec-B685).

### Draws that move

- D1 (dec-B688). `$setData(s$data)` on a sampler whose mask `$setActiveRows` set: the mask stays; today it is
  cleared. `$setData` stays refused on a sampler of several forests, so forest weights never meet it.
- D2 (call C15). `dbarts(s$data)`, `bart(s$data)`, `xbart(s$data)`, `rbart_vi(s$data)`, `dbartsSpec(s$data)` and
  `s2$setData(s$data)` after `s$setActiveRows(a)`: the new sampler starts with the mask; today it has none.

No equivalence scenario hands a masked sampler's data to a door (the implementer confirms by a scan of the three
harnesses and the four snapshot files; any found is listed in the landing note).

### Pins (fail before, pass after)

Expected draws come from main's library through the cross-library battery, never from an in-library sibling:
main's `$setData(s$data)` and `$copy()` are not bitwise even unmasked (premises).

- D1: after `$setActiveRows(a)` and `$setData(s$data)`, the next draws are `identical()` to main's
  `$setData(s$data)` followed by `$setActiveRows(a)` with the first call's `updateScale` (the implementer checks
  first that this form installs what slice 3 installs, bitwise, and names the form in the landing note); and
  `model.frame(s$data)[["(active)"]]` is `a`.
- D2: `dbarts()`, `dbartsSpec()` and `$setData()` on a masked sampler's data are `identical()` to main's sampler
  made from the same data with the mask handed at creation (the `active` argument of the sampler's `initialize`,
  which `installCreationMask` serves); the implementer checks that this form, and not `$setActiveRows(a,
  updateScale = TRUE)` after creation (dec-B363), is the one slice 3 matches, and says which in the landing note.
  `bart()`, `xbart()` and `rbart_vi()`, which run at once: `fit$active` (dec-B728) is `a`, where main records none;
  they reach the mask through the same resolution as `dbarts()`, whose pin covers the install.
- `$copy()` and a reload of a masked sampler and of one with forest weights: draws `identical()` to main's copy
  and reload of the same sampler, which re-apply the fields.

### Guards

- bcf-equivalence (its basis scenarios, `set_treatment` and `masked` among them) and multinomial-equivalence bitwise; part 1's D1 to D6 pins
  in `test-basis-doors.R`.

Mutants for the review: the mask column dropped at `$setData` (D1 fails); the mask dropped at `dbarts()` (D2
fails); the creation mask installed with the scale of every row (D2 fails on nbinom); a held basis read by
position, not label (the reordered-list pin of part 1 fails); a reload not reading `(forest.weights.<label>)` (the
reload pin fails).

### As built

- The columns: `(active)`, `(basis.<label>)` and `(forest.weights.<label>)`, the label a forest's own or
  `forest<i>`; a numeric basis is a plain column (a matrix whole where it has several columns), a levels basis a
  factor. The block dimnames and per-forest column names ride the `layout` record of `x`; the engine's view
  carries the mask in a new slot `active`.
- D1 matched main's `$setData(s$data, updateScale = u)` followed by `$setActiveRows(a, updateScale = u)`, bitwise,
  for gaussian and nbinom at `u` FALSE and TRUE. D2 matched main's sampler made with `active = a` handed to
  `new("dbartsSampler", ...)`, bitwise, for gaussian, nbinom and probit; the form `$setActiveRows(a, updateScale =
  TRUE)` after creation is not bitwise equal for gaussian (the standardization is read over the rows kept at
  creation there). `s2$setData(s$data)` matched main's `setData` then `setActiveRows` as D1.
- The ordinal sampler's data take the mark `ordinalCodes`; `dbarts(s$data, family = "ordinal")` fits.
- `xbart(s$data)` composes the mask into the fold weights (the data's weights, or 1, times the mask, the mask then
  dropped), so a masked row has weight 0 in every fold's fit and loss; it is bitwise `xbart(dbartsData(y ~ ., d,
  weights = a))`. The engine entry that builds a fold's view takes no mask, so this needs no engine change.
- A sampler made from a sampler's own data, for a copy or a prior draw (`samplerFromOwnData`), is not a creation and
  does not read the mask: `samplePriorPredictive` of a masked nbinom sampler is bitwise main's.
- No equivalence scenario, and none of the four snapshot files, hands a masked sampler's data to a door (scanned).

### Gates

Slice 2's.

## Slice 4: the deferral (dec-B805)

Tier: R surface, no draw change, with an opus review that runs its mutants: the fold comes before every
re-creation, so a missed fold moves draws. Built as Q1 was ruled (dec-B958): the setters defer by kind, with
no setting. Files: `R/A_class.R`, `R/dataAccess.R`, `R/dbarts.R`
(the `data` accessor, the methods' reads), `R/bartcore.R`, `R/plotTree.R`, `R/partialDependence.R`,
`man/dbartsSampler-class.Rd` (the Saving section).

### Steps

1. An internal slot on a data object, `pending`: `NULL` except on the data a sampler holds. It is the stale mark
   and the values, in the order given: at most one whole matrix (or data frame) the whole-matrix setter gave, the
   frame's predictor columns then dropped so a stale frame never holds two copies of the predictors, and after it
   the newest vector per engine column that a column's setter gave for a column of a matrix term. A whole-matrix
   setter clears the column entries before it; a column setter after one is recorded after it, never written into
   the dropped frame. About 30 lines.
2. The deferring setters, chosen by kind: a column setter on a matrix-valued column of the frame (a formula's
   matrix term, the matrix interface's `x`, Q2's ruling), and the whole-matrix setter on a frame of separate
   predictor columns. Each records its values (about 20 us) instead of copying or splitting. Every other setter
   writes its column at once (about 5 us over today's slot write). About 20 lines.
3. One fold, `foldPending()`, applies the pending values to the frame in their order, stores the result and
   clears the slot. About 30 lines.
4. The read audit. Every read of a sampler's data in `R/` (about 220 `sampler$data`, and the bare `data` field
   inside the reference-class methods, which is the active binding) goes through one of two accessors in
   `R/dataAccess.R`, and the landing note lists each site with its accessor:
   - `heldData(sampler)`, no fold: every setter (each reads names, weights or the record and hands the bridge the
     record, never the values), the readers of names, dimensions and records (`getVariableCounts`' names,
     `resolveColumnIndex`, the records the sampler writes).
   - `currentData(sampler)`, folding first: the `data` accessor (so `s$data`, `model.frame(s$data)`,
     `$setData(s$data)`, `dbarts(s$data)`, `dbartsSpec()`), the engine view and
     [`recreatePointer`](../../R/dbarts.R), `$copy()`, `$setState`, `$installTrees`, and the value readers
     (`getTrees` and `plotTree` with their observation counts, `pdbart`, all through
     [`rawPredictorMatrix`](../../R/dbarts.R)).
   A partial update of a pending column reads the pending vector. About 60 lines changed.
5. Save and reload: R runs no package code when it saves an object, so the save cannot fold (call C2). The saved
   sampler carries the pending values beside the frame, and the first read or re-creation after the reload folds
   them; nothing reads the frame stale. A sampler saved with a column of a matrix term pending saves that column
   twice at most; the help's Saving section says so in a sentence.

### Pins (fail before, pass after)

- It defers: with `trace()` counting calls of `dbarts:::foldPending`, two `$setPredictor(v1, j)` and
  `$setPredictor(v2, j)` calls and a `$run()` on the matrix interface and on a `poly()` term's column fold zero
  times, the held data's `pending` holding `v2`; then `s$data` folds once, `model.frame(s$data)` holds `v2`, and
  `pending` is `NULL`.
- Interleavings: a whole-matrix `$setPredictor(X2)` then `$setPredictor(v, j)`: the frame shows `X2` with column
  `j` equal to `v`; `$setPredictor(v, j)` then `$setPredictor(X2)`: the frame shows `X2`.
- Tree readers after a deferred setter: `s$getTrees()`, `plotTree()`'s counts, `pdbart()` and
  `s$getVariableCounts()` equal main's library on the same calls (the cross-library battery).
- `saveRDS()` and `readRDS()` with a column pending: the reloaded sampler's frame holds `v` and its next draws are
  `identical()` to main's library's sampler after the same calls, saved and reloaded (main never defers).
- After a whole-matrix `$setPredictor` on a formula sampler, the held frame has no stale predictor columns.

### Guards

- Slice 2's draw battery and speed compare; `$setPredictor(v, j)` on the matrix interface at 20,000 rows and 15
  and 100 columns no slower than main's (2.3 and 4.4 ms; a timing probe of a few seconds, recorded in the landing
  note). The trace pin, not the timing, is the proof that it defers.

Mutants for the review (the test file fails each): every
setter folding; the accessor not folding; the re-creation not folding (the reload pin draws on the stale column);
`getTrees` reading the held data (the saved-trees pin); a column setter writing into the dropped frame under a
pending whole matrix; the whole setter keeping the stale columns; a partial update not folding; a mixed call not
dropping the pending value; a copy reading the held data; the response not first after the fold; a setter that
reads `data` and so folds; the first value kept where a second one is recorded; `$` reading `data`. A second
whole matrix keeping the first one's columns cannot be told apart, as a column handed while a whole matrix is
pending folds it first, so no column is pending beside a whole matrix.

### As built

- `pending` is a list on the held data: `whole` (the matrix the whole setter gave), `order` (the frame's column
  order when the predictor columns were put aside), `shapes` (the attributes of each matrix term, so a fold
  rebuilds a term the frame no longer holds) and `columns` (the newest vector for each engine column, named by its
  position). The fold re-adds the put-aside columns where they were, a column gained since (the mask, the
  weights) after them.
- What defers: a column of the matrix interface's dense matrix, a column of a formula's matrix term where every
  column of the call is one, and a whole new matrix on a design held as columns (a coded design's layout, as `bart()`
  on a data frame builds, and the formula's "container" layout). A call that mixes a plain column with a term's
  writes at once, and drops any value pending for the columns it writes. A whole matrix on the matrix interface and
  a sparse matrix's column write at once.
- A column handed while a whole matrix is pending folds it first (the column then writes at once into the
  restored frame), and so does a partial update, which reads the folded data. A second whole dense matrix does not
  fold (a sparse-bearing design's pending whole is a container: `pendingStandIn` returns NULL and the call folds):
  a structure-only stand-in (`pendingStandIn`) serves the setter's checks, and `deferWhole` replaces the pending
  whole. The setter reads the sampler's `dataHeld` once into a local, writes from it, and `dropPending`
  keeps a pending whole when no column is left.
- Accessors. The `data` field of the sampler is `currentData`: it folds, and keeps the folded data. `heldData`
  (the field `dataHeld`, no fold) is read by the setters of a response, offset, weights, mask, forest basis and
  weights, category offset and counts, by the setPredictor path's reads of names, weights and mask, by `storeState`,
  and by the three recorders (`recordMissingSeen`, `recordDerived`, `recordResponseRange`). Every other read, the
  `$` method's test for a sampler saved by 0.9-x excepted (it reads `dataHeld`, `data` in an old one, so a
  method call folds nothing), goes through `data`. `dataPredictors` and `engineData` fold a pending whole matrix
  into a copy where they are handed one.
- The held sites are those a grep of `heldData(` and of `dataHeld` reads lists; every other read is a `data` read
  and folds.
- Timing, 20,000 rows, 75 trees, one thread, minimum of 4 alternating rounds on a loaded laptop (1-minute load 7
  to 10), microseconds a call. A whole matrix on a 15-column formula sampler, two calls alternated: 0.9-34
  10,600; main 6,850; slice 3's tip 7,400; this tip 7,050 (with a run between each call: 6,900, main 7,000). The
  matrix interface's column setter, forced, at 15 columns: 0.9-34 2,025; main 2,500; this tip 1,975. A first
  build folded a second whole matrix first and took 7,500 to 7,600; the record does not give back what it saves,
  and the stand-in, which spares that fold, is what brings the call back to main's speed.
- Tests: `test-sampler-deferral.R` pins the trace counts (including two whole matrices in a row and the setters
  that fold nothing), both interleavings, the put-aside columns, the copy, a reload drawn before its data are
  read, saved trees, a partial update and a mixed call after a pending term column, the response's place after
  the mask, `setData(s$data)` and the tree readers against a twin that reads the data after each setter, and the
  `$` method's test for a sampler saved by 0.9-x with its data in the field `data`.

### Gates

Slice 2's.

## Slice 5: the consumers

Tier: R surface, in stan4bart's repository, prepared against slice 4's library. An unpatched stan4bart fails at a
`keepTrees` fit, not only at a rebuild: its bundle's cut `@x[integer(0L), , drop = FALSE]` runs at fit time (in
`R/stan4bart_fit.R`) and stops on the stand-in. Its patch also runs on main's dbarts (`model.frame()` of a
sampler's data answers there, decoded from the block, and `dbartsSpec()` exists), so it must land on stan4bart's
main before dbarts' merge, and the revdep-smoke workflow checks the pairing (call C9). From the examination in the
note's 2.5 and dec-B687:

- `install_bart_range` reads the response and weights with `model.response()` and `model.weights()` of
  `model.frame(sampler$data)`; `restoreBartSampler`'s offset check with `model.offset()`. 3 lines.
- The bundle keeps no sampler data: the fit keeps what its `dbartsSpec()` call needs by value (the call refers to
  the locals `data.bart`, `control.bart` and `bart_env` and to `bart_args` values found where the user wrote
  them), and a rebuild makes the sampler's data from `fit$bartData` with them, then restores the state as today
  (dec-B687); the fit-time cut goes. About 30 lines; the bundle loses its data (0.007 MB at 750 rows).
- `mvbart` names its split counts from the frame it built rather than `colnames(samplers[[1L]]$data@x)`. 1 to 2
  lines.
- Pins: a `keepTrees` fit saved, reloaded and rebuilt predicts `identical()` to the live one, before and after;
  a `keepTrees` fit runs against slice 2's library (it stops unpatched); a multivariate fit identical;
  stan4bart's suite against main's dbarts and against slice 4's.
- bartCause: no change. Its suite and `bartc()` and `bcf()` fits identical against slice 4's library, its
  `term.labels` reads among them. treatSens: no change; its suite.

## Cost

Lines of R (added / changed / removed), test lines (moved / new), agent hours (implementer + review + fix round):

| slice | R | tests | help, docs | hours |
|---|---|---|---|---|
| 1 accessors, lint rule, `extract()` | 90 / 450 / 40, lint rule 40 | 300 / 40 | 2 pages, pkgdown | 9 + 3 + 2 |
| 2 the frame | 430 / 170 / 90 | 330 / 300 | 4 pages, 2 vignettes, NEWS | 14 + 5 + 3 |
| 3 per-row columns, the doors' mask | 75 / 45 / 60 | 40 / 130 | 2 pages | 4 + 2.5 + 1.5 |
| 4 the deferral, the read audit | 80 / 60 / 0 | 0 / 170 | 1 sentence | 7 + 4 + 2 |
| 5 consumers | stan4bart about 35 | stan4bart about 20 | | 4 + 1.5 + 1 |
| plan, critique and fix round (spent), records | | | | 4.5 + 1.5 |

About 70 agent hours, the critique's 60 to 75: the 38 of the first draft took no account of the observed 1.5 to 2
times on plans of this size, the read audit of slice 4, the opus reviews of slices 2 and 4, the Q2 cases, the
hazard frame and the doors' mask. Slice 1 is the tightest line (450 R lines in 25 files, 300 test lines in about
70 files, a linter, in 14 hours). The bridge's 15 lines
(call 31) are not built (C1).

## Records

At the landing: ledger entries for the calls below and the builders'; this plan's Landing note and Status; the
design note's Status line, its stale call 30 and its sizes marked as corrected here; the board items
basis-references-part-2, extract-predictors-not-samples and basis-refs-saved-sizes (settled by the premises'
rerun: the data are saved once) Done; the plans and design indexes. NEWS: slice 2's extension of part 1's entry;
nothing for `extract(s)` or the mask, which no release had.

## Verification

- `R_LIBS=<lib> Rscript -e 'tinytest::test_package("dbarts", lib.loc = "<lib>")'` once in one process: 0 failed;
  each new pin fails against main's library.
- On a `--preclean` reference install: `Rscript benchmarks/R/equivalence.R compare
  benchmarks/baselines/equivalence-5ae9275e.rds --bitwise --strict-coverage` and the bcf and multinomial
  harnesses against their current files: 55, 19 and 11 "identical draws" lines, no "max |z|" line; the four
  snapshot files 0 failed.
- The exact gates of `.github/workflows/exact-gates.yaml` with `quick`; the bench-sampler compare on a quiet
  window.
- The cross-library draw battery (slices 2 to 4): every fit `identical()` to main's, D1 and D2 against their
  stated forms on main.
- Each gate of [Process by risk](README.md#process-by-risk) on its own exit status ([Gate hygiene](README.md#gate-hygiene)).

## Calls

Two kinds. The maintainer's questions changed what users see or write; both are ruled. The agent calls are made by this plan, each with its alternative, and recorded for the
close-out (dec-B629); the landing does not wait for them.

### Ruled by the maintainer

- **Q1, dec-B805's open point: whether a caller sees a switch for the deferral. Ruled (a), dec-B958, 2026-12-17: the
  two setters that would copy or split a whole matrix always defer, with no setting.** The alternatives shown were
  no deferral, `control@updateState` deciding, and a new control setting. Facts the slices rely on: without a
  deferral no setter of part 2 is slower than main, since main already copies the matrix at the matrix interface's
  column setter and splits it at the whole-matrix setter on a formula sampler; the deferral gains over main about
  0.3 ms a call at 15 columns, 1.9 ms at 100 and 4.3 ms at 500, against an iteration of about 3 ms at either width.
  With the fold at every read and re-creation, a deferred frame is never seen stale, and a save carries the
  pending values. 0.9-34's `updateState` deferred the state, never the data. Deferral is by kind, never by a size
  threshold (it was C4). Cost: slice 4, about 13 hours.
- **Q2, the matrix interface's frame. Ruled (a), dec-B957, 2026-12-17: `model.frame(s$data)` of `dbarts(x, y)` and
  `bart(x.train = )` holds `y` and a column `x` with the matrix whole.** The alternative shown was a column each, as
  main shows today. The matrix keeps its own column names or none, and a `dgCMatrix` stays sparse (main stops); a
  column's setter then defers (slice 4), and a matrix kept beside its sampler is held once, not twice (the note's
  cost "held twice in a session", 2.4 MB at 20,000 by 15, goes). An integer matrix comes back as doubles (C13;
  0.9-34 refused one), a data frame as its own columns, as on main (0.9-34 turned it into indicator columns), and
  the column is named `x`, as the response is named `y`, not by the expression the caller wrote.

### Agent calls

- C1. The bridge's whole-matrix split (call 31) is not built: the deferral absorbs the split, so `src/` is
  untouched. Alternative: the 15-line bridge entry, the split at 0.08 ms in one copy, and the whole setter writing
  at once.
- C2. dec-B805's "a save updates it from the sampler first" is met by the saved object carrying the pending values,
  folded at the first read or re-creation after reload: R calls no package code at a save, and the engine keeps
  codes, not values, so nothing can be read back from it. Alternatives: an ALTREP column whose serialized form is
  computed at the save (about 150 lines of C, an API R marks experimental); or `storeState()` folding, as 0.9-34's
  state needed it (Q1's alternative (c)).
- C3. The pending values live on the held data object as an internal slot that the `data` accessor folds away,
  so `$copy()` and a save carry them and no object a user is handed holds one. Alternative: a sampler field, as
  the mask is today, which data, model and state keep apart less cleanly.
- C4. Moved into Q1 (deferral by kind, never by a size threshold).
- C5. A count response's column holds the count matrix as glm's frame holds `cbind()`: the binomial family's
  successes and failures, as call 35 holds a multinomial one's, the trials made from it where read. Alternative:
  the trials stored beside it, a second copy.
- C6. Slice 1 moves only the test reads whose answers slice 2 keeps (predictor reads to `dbarts:::` accessors,
  response, weights and offset to `model.*()` where main's answer is slice 2's); the rest move in slice 2. Alternative: all reads to `model.frame(s$data)` in slice 1, which the first draft chose; main's frame differs
  from slice 2's for aft, hazard, the matrix interface and a sparse design, so those tests would be edited twice.
- C7. The lint rule covers `R/` only. Tests read the slots of block-holding user objects, which keep them.
  Alternative: tests too, with an exemption per user-object read.
- C8. A sparse matrix's own `@x` goes through two helpers in the accessors' file, so the rule has no exemption
  list. Alternative: a `nolint` comment at each of about 35 sites.
- C9. stan4bart's patch runs on both dbarts shapes and must land on its main before dbarts' merge, since an
  unpatched stan4bart stops at a `keepTrees` fit. Alternative: lockstep, as part 1 (dec-A406), which this patch
  does not need.
- C10. `extract()` on a sampler gets R's own "no applicable method": no release had the method, so no tombstone is
  owed. Alternative: a stop naming `model.frame(s$data)`.
- C11, a reading of dec-B805 that narrows it. The flat C API's setters still write no frame (call 42):
  `model.frame(s$data)` shows the last values given through R. dec-B805 says a read "updates it from the
  sampler"; the engine cannot give back predictors, but it does hold the response and offset, so a read could pull
  them back when a C call changed them. Its users (stan4bart, treatSens) read no frame after a C call, and
  stan4bart's bundle keeps no data (dec-B687). Alternative: a change counter in the holder and a read pulling the
  response and offset back, about 40 lines in the bridge, no header change. dec-B963 took the alternative.
- C12. Slices 2, 3 and 4 take an opus review that runs its mutants (slice 2's engine view and slice 4's fold move
  draws when wrong; slice 3 moves ruled draws); slice 1 a sonnet review. The cross-library battery runs each
  setter followed by `$copy()` and by reload. Alternative: the first draft's sonnet reviews on slices 2 and 4,
  the battery and the equivalence trio the oracle.
- C13, a reading of dec-B805. Integer and logical predictors are held as doubles in the frame, as dec-B685's list
  says; dec-B805's "lm's frame exactly" is read as not revising that list. The matrix interface's integer matrix
  likewise (pinned against the matrix turned to doubles). Alternative: the build's types kept in the frame and
  turned to doubles in the engine view, so `model.frame(s$data)` matches lm's classes, an integer column turning
  to doubles when a setter writes it.
- C14. A new file, `R/dataAccess.R`, holds the accessors alone, so the lint rule exempts one small file.
  Alternative: the accessors in `R/dataFrame.R` beside the stand-ins.
- C15. A sampler's data handed to a creation door (`dbarts()`, `bart()`, `xbart()`, `rbart_vi()`, `dbartsSpec()`,
  another sampler's `$setData()`) carry their `(active)` column, taken as the creation mask (D2). An agent call
  and not a question: dec-B688 made the mask a column of the data that `$setData(s$data)` keeps, every door reads
  one data object one way (dec-B762), and a probit, ordinal or nbinom sampler's 0/1 weights already ride
  `s$data` into every door on main; stripping the column at the doors but not at `$setData` would read one object
  two ways. It moves draws for a user's call, so it goes first on the docket. Alternative: stripped at the creation
  doors, as main does, about 5 lines, `$setData(s$data)` the only door that keeps it.
- C16. A hazard sampler's frame holds the person-period rows the sampler runs on (dec-B694, dec-B805's frame of
  the model the sampler holds), the 0/1 events in a column named by the `Surv()` call's status argument as
  written (`st`), `(event)` where it has none, and `period` last, with the binary model's terms so
  `model.response()` answers. An agent call: the rows are ruled, and the name follows the one peer that makes such
  rows (`survival::survSplit()`). Alternative: main's name, `Surv(t, st)`, for a column that holds 0/1 events,
  with the terms fixed so `model.response()` answers.
- C17. The help and the vignette working_with_saved_trees name a tree's `var` by `colnames(extract(fit,
  "varcount"))`, the public reader of the engine's column names on main; its tree walker takes the predictors from
  the data the user fit. An agent call: `colnames(fit$fit$data@x)` stopping is ruled (dec-B686's stand-ins), the
  codes are internal (dec-B692), and the reader named is help wording. For a formula fit with a factor or a matrix
  term, no public call gives the engine's coded columns, as dec-B692 ruled. Alternative: the stand-in in `x`
  answering `colnames()` with the engine's column names, which keeps the vignette's four reads, at the cost of a
  stand-in that answers names and refuses values.

## Landing note

Landed 2026-12-18 as one pull request (PR #103) from branch brp2-land, the slice branches rebased onto main af94c1210:
slices 1 to 4, the speed fix (branch brp2-speed) and extract-predictors-not-samples. Stan4bart's slice 5 landed on its
main first (08bbf56, plan C9). No `src/` or header change. bartCause and treatSens needed no patch. Slice 5 as built:
stan4bart's bundle keeps no sampler data and a rebuild runs the stored `dbartsSpec()` call, cut to `data`, `control`,
`family` and `parentEnv`, on `fit$bartData`; `install_bart_range` and the offset check read the model frame;
`mvbart` names its split counts from a throwaway `dbartsData(keep.data = FALSE)@x`, which keeps `poly(a, 2).1`.

Reviews: slice 1, READY AFTER FIXES (a committed check of the lint rule, `tools/check-lint-rule.R`), closed. Slice 2,
FIX, closed after ten fixes and one pin (the help example, the ordinal decode, the setters' names-only record, the
row names, the aft times, `dbartsSpec(o)$data`). Slice 3, READY AFTER FIXES on two blocking findings (a masked nbinom
sampler's prior draw moved; `xbart(s$data)` ignored the mask) and four surviving mutants, closed. Slice 4, READY AFTER
FIXES (eight pins; a second whole matrix replaces the pending one, dec-A597), a fix check that left the "columns" pin
(dec-A599), closed. The speed review, READY AFTER FIXES (three test gaps), LAND. Slice 5, READY AFTER FIXES (a prior
that calls a helper function failed at rebuild), fixed.

What changed from the plan:
- `extract()` on a sampler gets R's own "no applicable method" (C10). A build that stopped with a message naming
  `model.frame(s$data)` was reverted.
- Slice 2 built the environment object (step 8, dec-B683), `dbartsSpec(o)$data` in the model-frame kind, the terms of
  `y ~ x` on a frame no formula made, an aft `(time)` column and a matrix interface's given times, and the ordinal
  mark `ordinalCodes`.
- Slice 3 composes the mask into `xbart(s$data)`'s fold weights (dec-A595), and a copy or a prior draw is made from a
  sampler's own data without reading the mask (`samplerFromOwnData`).
- Slice 4 defers a second whole matrix without a fold (dec-A597); the whole-matrix setter on a formula sampler is
  main's speed, and a matrix-interface column setter 0.41 to 0.68 of main's time.
- The speed gate failed on dbarts-x86 at slices 2 and 4 (the offset step 1.07 to 1.09, `$setPredictor` accept and
  reject 1.06 to 1.11, the whole-matrix setter 1.05). The fix, in R only (reads and writes of the held data through
  the sampler's environment, `.subset2` for the frame's columns, `attr<-` in `putSlot`, a copy dropped in
  `pendingStandIn`), passed at every arm: every bench-sampler arm within 1.006 of main, the offset step 0.91,
  `$setPredictor` accept 0.90 and reject 0.93, a whole matrix on a formula sampler 0.995.
- Saved sizes, as slice 2 measured them, stay within 0.001 MB of main's (a formula sampler 0.9199 to 0.9200, a `keepTrees` fit 1.1552 to 1.1556).
  The design note's 4.55 MB and its call 30 were stale (see its Status); a saved sampler writes its data once.

Gates at the tip (scratch/brp2-land/report.md): the full suite once in one process, 48098 results, 0 failed;
equivalence 55 of 55, bcf 19 of 19 and multinomial 11 of 11 bitwise on the reference build, no "max |z|" line; the four
snapshot files 14, 3, 7 and 3, 0 failed; the exact gates of `exact-gates.yaml` in `quick`, 35 gates and 14 arms, and the
logistic and monotone arms, all exit 0; lintr 0, air, rc-codoc, win-drift, lint-rule (10 planted reads flagged, 5
allowed passed) and doc freshness; the cross-library batteries identical to main's but for D1, D2, `xbart(s$data)` of a
masked sampler, the ordinal `fromdata` scenarios and the sparse `model.frame()` reads, which are the plan's forms.
Consumers: bartCause (main 25604d5) 5254 passed, 0 failed, the same counts against main's dbarts; treatSens (cc2b99a)
571 passed, 0 failed; `bartc()` and `bcf()` fits identical to those on main; stan4bart's suite 4171 ok, 0 failed at 8829e5f on both
dbarts shapes (the fix a8102bd's five touched files pass on both), and an unpatched stan4bart stops at a `keepTrees` fit on the new dbarts.

Calls: dec-A601, besides dec-B957, dec-B958 and dec-A588 to dec-A599. Owed then and built since: a read of the
frame after a flat C call (C11, dec-B963). Owed: docs/design/data-ownership.md still says
`extract(sampler, "predictors")` stays, history from before dec-B692.
