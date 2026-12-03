# warm-start-by-name: a warm start reads its donor by name

Status: planned 2026-12-03, revised from its blind critique (BUILD AFTER EDITS) the same day; one call open
for the maintainer ([Open points](#open-points)). Builds four board items as one slice:
warm-start-by-position, warm-start-ordered-labels (dec-B664), warm-start-linear-covariates and
warm-start-bart-families. Agent calls under existing rulings, for the close-out batch
([Calls made in planning](#calls-made-in-planning)).

agent: one opus implementer; one opus reviewer who runs the mutants under Verification.
rng: SHIFTING for the warm starts listed under [What moves](#what-moves), each misread or refused today;
NEUTRAL, bit for bit, for everything else, shown by Verification step 2.
window: none; warm starts are new in 1.0-0 (0.9-34 had none), so nothing released changes.
budget: about 1,200 lines ([Size](#size)).

## Goal

A warm start from a sampler or a fit puts each donor split on the recipient's column of the same name, an
unordered factor's levels on the same labels, an ordered factor's cuts between the same labels (dec-B664)
and a linear leaf's slopes on the same covariates. What the recipient cannot hold is declined unforced and
cut back forced (dec-B295), and the verbose line names the donor columns the recipient lacks.
`bart(warm.start = , n.grow.sweeps = )` works for nbinom, ordinal and hurdle.lognormal fits, and
`n.grow.sweeps` for multinomial ones.

## Context

- Today: [`installDonorTrees`](../../R/dbarts.R) hands the donor's state, from
  [`warmStartState`](../../R/dbarts.R), to [`readWarmStartState`](../../src/R_interface_bartcore.cpp), which
  matches columns by position. The decisions run of 2026-12-03 (taken from its report, not rerun): columns
  reversed with names kept start at correlation 0.10 with the donor's fit; reversed factor levels are taken
  unforced at -0.96; a linear donor on c("x2", "x3") into c("x3", "x2") at -0.25. Run for this plan on main
  (shipped): a donor level the recipient lacks (`droplevels`) is an error in both forms; a recipient level
  appended last is taken unforced and sent left.
- The state holds flat pre-order trees with no names (dec-B195; payload in
  [`FlatNode`](../../src/bartcore/tree.hpp)); a donor sampler's data object holds `colnames(x)`, the
  `factor.levels` attribute and the model's `linear(columns = )` indices.
- Precedent: dec-B647 as built matches a basis factor's levels in R ([`stateLevelOrder`](../../R/dbarts.R))
  and passes the bridge an integer map as an argument (`levelOrderExpr` of
  [`bartcore_setState`](../../src/R_interface_bartcore.cpp)).
- Rulings: dec-B647, dec-B454, dec-B478, dec-B653, dec-B664, dec-B295, dec-B325, dec-B457, dec-B418,
  dec-B324, dec-B440 (draw the side a donor never saw), dec-B398 (merged leaf weighted by rows), dec-B195.
- [The rule](warm-start-salvage.md#the-rule), [Altered](warm-start-salvage.md#altered) and
  [The line](warm-start-salvage.md#the-line) of the salvage plan; this plan adds rows, it changes none.
- Families: [`checkFamilyUnsupportedArgs`](../../R/bart.R) refuses `warm.start` and `n.grow.sweeps` for
  four families. [`bart2Ordinal`](../../R/bart.R), [`bart2Negbin`](../../R/bart.R),
  [`bart2Multinomial`](../../R/bart.R) and [`bart2MultinomialCounts`](../../R/bart.R) build a sampler and
  call `run()` with no initialization; [`bart2Hurdle`](../../R/bart.R) fits each part by a `bart()` call.

## Where the remap lives

R matches; C++ applies. No R code reads or writes tree bytes, and nothing new rides in the state.

- R, one function `warmStartMaps(sampler, donor)` called from `installDonorTrees`: it matches names and
  labels and returns NULL or a list of integer maps: per donor column, the recipient column or NA; per
  unordered factor, per donor code the recipient code or NA, and the recipient codes the donor lacks (the
  categories whose side is drawn); per ordered column, per donor cut the recipient cut or NA (dec-B664's
  test below); per recipient linear covariate, the donor covariate or NA, and the donor covariates dropped.
  It also returns the names of the donor columns the recipient lacks, for the line.
- NULL is today's path: the maps are one new optional argument of `C_dbarts_bartcore_installForests`, and
  a NULL argument runs today's code but for the cut back, which both paths share (below). R returns NULL for a raw `bartcoreState` donor, when either side has no
  column names or a duplicated or empty one, and when nothing differs: the same names in order, the same
  labels in order on every labelled factor, the same covariates in order where both sides have linear
  leaves (a constant or gp side counts as nothing differing, so the salvage rule's cross-kind starts stay
  on today's path), and no numeric donor column against an ordered recipient column.
- The bridge applies the maps in `readWarmStartState`, to every draw (live and kept, mean and variance
  forests): node variables, inline and pooled masks (converted between the two kinds by count), ordered cut
  values, slopes, `missing.columns`, the donor grids, and DART weights (permuted when the column sets match,
  dropped otherwise so the recipient's start fresh). Cost is linear in the donor's nodes, at C++ speed.
- The engine, three pieces, all taking arguments, none reading the state:
  1. Cut back by the caller: the bridge hands the positions of splits the recipient cannot hold (a lacked
     column; an ordered split with no single place); the engine replaces each topmost one with a leaf at the
     mean of the leaves beneath, weighted by the recipient's rows routed through the other splits and halved
     at each split it cannot hold (per coordinate for slopes, geometric in a variance forest, plain where no
     row reaches). This is dec-B398's rule with a fair split where no rule can route. The tree carries an
     in-memory flag that the unforced verdict and [`countDonorTrees`](../../src/bartcore/chain.hpp) read,
     so it declines unforced and counts once as "cut back to fit".
  2. An unordered split whose relabeled mask leaves one side with no reachable category is judged by the
     engine's own gauge in `buildFromFlatBelow`, allowed by the caller to cut it back as in 1 instead of
     failing the build.
  3. Categories the donor lacks: the dec-B440 pass (`drawMissingDirections`) takes them as an argument and
     draws each one's side at every rule on its column where it is reachable, one half each, from the
     receiving chain's generator, the missing side first and then the categories in code order, pre-order;
     reachability is tracked per category, and a decline puts the generators back. Not counted, not judged.
- Stored states, `$setState`, copies and reloads never see the maps or the flag, so they need no refusal
  rule; setData's and setState's own dec-B440 draws pass no categories.

## Behavior by case

Unforced is `$installTrees(forceUpdate = FALSE)`; forced is `bart(warm.start = )` and `forceUpdate = TRUE`.

| Donor against recipient (both named) | Unforced | Forced | Line |
|---|---|---|---|
| same columns, levels, covariates, any order | TRUE | taken | as an in-order donor |
| a donor column the recipient lacks | FALSE | each topmost split on it cut back | "N cut back to fit; donor columns not in this fit: z" |
| a recipient column the donor lacks | TRUE | taken | nothing |
| no donor column name among the recipient's | open ([Open points](#open-points)) | open | open |
| unordered, a donor level the recipient lacks | TRUE where the gauge holds; FALSE otherwise | such a split cut back | "cut back to fit" |
| unordered, a recipient level the donor lacks | TRUE, its side drawn | the same | nothing (dec-B440) |
| ordered, one recipient cut between the same shared labels (dec-B664) | TRUE | moved there | nothing |
| ordered, none or several, shared labels in another order, or a numeric donor column | FALSE | cut back | "cut back to fit" |
| ordered donor column, numeric recipient column | FALSE | moved across grids, as today | as today |
| unordered against numeric or ordered | error | error | as today (design note's (d), settled) |
| linear: a recipient covariate the donor lacks | TRUE, slope 0 | the same | "slopes started at 0" |
| linear: a donor covariate the recipient lacks | FALSE | its slopes dropped, the rest kept | "slopes left behind" |
| DART on both sides, other column sets | weights started fresh | the same | "DART weights started fresh" |

- dec-B664's test: an ordered split on shared labels L | R goes to recipient cut k when every L label has
  code at most k and every R label more, and exactly one k does; L or R empty of shared labels, or shared
  labels in another order, is no single place. A level appended at an end follows its end's side.
- Levels are matched by position when either side has no labels (a code matrix, dec-B672); then nothing is
  drawn, an extra recipient code goes left and an extra donor code errors, as today, and the skip treats
  unlabelled levels as matching.
- Several linear clauses can show together; the report's `slopes` becomes a vector of the clauses that hold.
  The "donor columns not in this fit" clause is new text, written by [`warmStartLine`](../../R/bart.R).
- A raw `bartcoreState` stays positional with no message (dec-B195).

Families:

- nbinom, ordinal: the arc takes both arguments and initializes between creation and `run()`, through one
  helper shared with `bart()`'s own path; with neither it calls nothing new (it never drew from the prior
  explicitly, and must not start to).
- hurdle.lognormal: a `bartHurdle` donor gives `$zero` to the zero part and `$positive` to the positive part;
  any other donor seeds both; each part's `bart()` reads its donor bound once by name, and its stored `$call`
  then names the user's own expression (`donor$zero` or `donor$positive` for a hurdle donor), so `update()`
  of a part refits it.
  `n.grow.sweeps` is forwarded to both parts.
- multinomial: `warm.start` is refused before the sampler is built (K comes from the response), in the text
  every multi-forest fit gets, built by one R function from the forest count ("'warm.start' does not support
  a multi-forest sampler: this one carries 3 forests, which have no tested warm start from a donor; draw
  from the prior, or grow from the root, instead"). `n.grow.sweeps` is taken: the donor install's reason
  (amplitude coupling and the K-forest softmax untested for a donor) does not reach grow-from-root, which
  [`refuseMultiForestWarmStart`](../../R/bartcore.R)'s own comment carves out; bart.Rd already says
  `n.grow.sweeps` "is available on a multi-forest fit"; and tests/cpp covers the multinomial combiner's grow
  sweep (`testMultinomialGrowForestFromRoot`, `testMultinomialCountGrowForestFromRoot`).
- `n.grow.sweeps` is constant-leaf only on every family, by `$growFromRoot`'s own refusal.
- Donors: `warmStartState` takes a sampler, a raw state, or any fit whose `$fit` is a sampler (`bart`,
  `bartOrdinal`, `bartNegbin`; `bartMultinomial` reaches the bridge's forest-count error). A `bartHurdle`
  outside a hurdle fit is refused: "'warm.start' is a hurdle fit, which holds two samplers; give its $zero
  or $positive part". The class error says "a fit made with keepSampler = TRUE" for "a bart fit made with".

## What moves

Moves (SHIFTING), each misread or an error today: a warm start from a named sampler or fit whose column
names, factor labels or linear covariates differ from the recipient's in order or in set, including a
recipient factor with an extra labelled level (its side now drawn, where today it goes left); a numeric
donor column against an ordered factor; warm starts and grow-from-root starts in the four families; an
in-order or raw-state donor whose factor split separates only the missing values, into a recipient whose
column never held one, an error today and now declined unforced and cut back forced, as the same donor
with its columns reordered is (dec-B295, dec-B305: one cut-back rule on both paths, so a donor reads the
same in any order).

Bit for bit (NEUTRAL), each a fixture of Verification step 2: every fit of every family with neither
argument; every warm start whose maps are NULL, cross-kind donors (constant into linear and back, gp into
gp), DART or a variance forest on one side, another tree count, code matrices, several chains with kept
draws and `n.threads` above 1 included; every raw-state donor; setData giving a column its first missing
value (dec-B321, dec-B400) and setState of a state stored before it (dec-B435), which share the generalized
draw; copies and reloads of a sampler with missing values and a factor of more than 63 levels (pooled),
which share the flat-tree reader. No snapshot file, equivalence scenario or exact gate calls `installTrees`
or `warm.start` (the salvage plan searched; the builder searches again).

## Constraints

- Tier "Changes draws" of [Process by risk](README.md#process-by-risk): the engine install path changes.
- The engine stays R-agnostic: it sees integer positions and codes, never a name.
- Out of scope: names in a state; `$setState` across reordered columns; warm starts at two or more forests;
  a gp donor into another kind; `xbart`.

## Steps

1. Engine: the caller's cut back with the halved row weights and its in-memory tree flag, read by the
   verdict and `countDonorTrees`; the gauge-judged unordered cut back; the category draw as an argument of
   the dec-B440 pass. tests/cpp for each: values against a hand computation, one count per tree, decline
   unforced, draw frequency near one half over seeds, the same draws from one seed, nothing drawn where a
   category is unreachable, generators restored after a decline.
2. Bridge: the maps argument of `C_dbarts_bartcore_installForests`, applied in `readWarmStartState`; NULL
   runs today's code. The mutation-battery P7 anchor in `readWarmStartState` moves with it.
3. R: `warmStartMaps`, `installDonorTrees` passing them, `warmStartLine`'s two changes.
4. Families: the shared initializer, the four arcs, `checkFamilyUnsupportedArgs` without the two arguments,
   the multinomial refusal, `warmStartState`'s donors and messages.
5. Records the change breaks: the four "grow-from-root <family> bart" checks in
   benchmarks/R/composition-matrix.R and their anchor sentence in docs/design/feature-matrix.md ("Warm start
   and grow-from-root are refused ... for the four alternate-family `bart` arcs"); in
   [test-warm-start-forms.R](../../inst/tinytest/test-warm-start-forms.R), the "errors stay errors" list (a
   donor of 3 predictors into 4, now matched by name) and the ordered-factor block (levels4 against levels6,
   whose labels "1" to "4" now match by label across two binnings); the refusals in
   [test-bart2-grow-from-root.R](../../inst/tinytest/test-bart2-grow-from-root.R). Each restated, not deleted.
6. Help and NEWS: bart.Rd's `warm.start` item ("matched by name" for "must share this fit's predictors"),
   the nbinom, ordinal and hurdle paragraphs, and the multinomial paragraph's list of refusals; the
   `installTrees` method text and ?dbartsSampler's Warm starts; the "Starting points" NEWS item.

## Verification

1. New test file test-warm-start-by-name.R, one fixture per table row and family bullet: the start against
   the donor's fit (all.equal on a relabel), unforced TRUE or FALSE with the sampler's state identical after
   FALSE, the forced line by `capture.output`, the drawn side reproducible under `seed`, warnings counted
   with `withCallingHandlers`. Per family for `n.grow.sweeps`: seeded reproducibility, the start surviving
   into `run()`, early RMSE below a cold start as test-bart2-grow-from-root.R has for gaussian, and the
   count-matrix multinomial path; the builder checks that `categoricalExhaustiveCap` reaches the K-forest
   grow sweep.
2. A/B script (scratch, not shipped), every NEUTRAL fixture of [What moves](#what-moves), run against main's
   library and the branch's, `identical()` on draws and states; and the same-order warm-start fixtures run
   again on the branch with the NULL return of `warmStartMaps` forced off (identity maps through the
   bridge), also identical to main. Any difference is a stop.
3. Commands, each logged with the tip's sha, the library and its own exit status:
   `make -C tests/cpp OPT="-O2 -g -fsanitize=address,undefined"` then
   `ASAN_OPTIONS=detect_container_overflow=0 tests/cpp/test_bartcore`;
   `R CMD INSTALL --preclean -l <lib> .` and `dbarts:::buildInfo()$mode` on it;
   `Rscript -e 'tinytest::test_package("dbarts", lib.loc = "<lib>")'` (default ncpu, one process);
   on a `--configure-args=--enable-reference-build` install, `tinytest::run_test_file()` on each
   test-reproducibility-*.R and the three bitwise compares of cpp-tests.yaml
   (`Rscript benchmarks/R/equivalence.R compare <baseline> --bitwise --strict-coverage`, and its bcf and
   multinomial siblings, baselines as benchmarks/baselines/MANIFEST names them), expected unchanged (a
   change is a stop, not a re-record);
   `Rscript benchmarks/R/composition-matrix.R` for the restated checks;
   `Rscript -e 'lintr::lint_package()'`, `air format --check .`, `Rscript tools/check-rc-codoc.R .`,
   `Rscript tools/check-win-drift.R .`, `Rscript tools/check-doc-freshness.R .` and
   `Rscript benchmarks/R/mutation-battery.R verify-anchors`.
4. Mutants the reviewer runs, each failing a test of step 1: no maps (positional); the skip wrongly true,
   names compared ignoring labels, and sets compared ignoring order; ordered k off by one; DART not
   permuted; the tree flag not set (unforced TRUE where FALSE); unweighted cut-back leaf; new categories
   left at 0; hurdle parts swapped; the multinomial refusal removed.
5. The landing note records the remap's time on a 4-chain, 500-draw, 200-tree donor with one renamed column.

## Size

| Piece | Lines |
|---|---|
| engine: cut back with weights, gauge cut back, category draw | 230 |
| bridge: maps argument and its application | 120 |
| R: `warmStartMaps`, line, report | 110 |
| R: families and donors | 80 |
| tests: R about 480, tests/cpp about 160 | 640 |
| help, NEWS, composition-matrix and feature-matrix | 70 |

About 1,250 lines; the first draft's 910 left out per-category reachability and undo in the draw, the
weighted cut back, and the records step 5 restates. A stop at 1.5 times any line above.

## Calls made in planning

1. Maps built in R, applied in C++ (dec-B647's shape). The alternative was R rewriting the flat trees, which
   made R a second codec of the format and needed a flag bit and a state attribute that a hand-made state
   could carry.
2. A recipient level an unordered factor's donor lacks has its side drawn, extending dec-B440 from missing
   values to new levels; this reverses only the decisions report's sub-call ("cut back as in B664"), which no
   ruling carries. dec-B664 speaks of ordered factors alone and is kept: there a level in between makes only
   the splits at its boundary ambiguous, while an unordered new level reaches every topmost split on its
   factor, so cutting back would drop every such split and the subtrees beneath, splits on other columns
   included. Drawing for an ordered level in between would revise dec-B664 and is not taken. Sending the
   level left, as today, is the other alternative. It moves starting draws only.
3. A cut-back leaf is the row-weighted mean with each unroutable split halving its rows: dec-B398's rule
   extended where no rule can route. The plain mean (about 30 fewer lines of C++) was the alternative.
4. A dropped covariate declines unforced: its slopes are part of the leaf's function.
5. DART weights permuted when the column sets match, started fresh otherwise; renormalizing the shared
   columns is the alternative.
6. Any fit with a sampler in `$fit` is a donor; a `bartHurdle` outside a hurdle fit is refused, the
   alternative being one of its parts by default.
7. `n.grow.sweeps` lifted for multinomial on the carve-out, bart.Rd's text and the tests/cpp coverage above.
8. The line always names the donor columns the recipient lacks; without it a renamed column shows only as a
   count.
9. multinomial's `warm.start` refused before the sampler is built, in the shared text.
10. Code matrices keep positional levels and today's behavior, the skip treating them as matching.

## Open points

- For the maintainer: a donor and recipient that share no column name (`bart(y ~ X)` records X.1 to X.3,
  `bart(y ~ Xnew)` Xnew.1 to Xnew.3; today taken by position at correlation 1.0). (a) cut back every split,
  as any lacked column; (b) refuse in both forms, as setData refuses names that are not the sampler's
  (dec-B478); (c) read by position when no name matches and the widths and kinds agree. Recommended (b). The
  build waits for the ruling on this branch only.
- Whether `$setState` should take the same maps (dec-B647 did it for a basis factor's levels) is a separate
  item, not opened here.
