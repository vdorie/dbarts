# setmodel-installs-stated: $setModel installs each forest's stated number

Status: LANDED 2026-11-08 on main by fast-forward (273a8dad3 to b1e7379c7; ledger entry dec-A278; see the
Landing note). Plan calls 3, 9 and 10 are for the maintainer to mark; P1 (see the Landing note) is owed.

agent: opus
rng: neutral for every call taken today with a model that states nothing
different; draw-changing for the calls ignored or refused today
budget: ~150 lines of R, ~250 of tests, help and NEWS sentences

## Goal

`$setModel(m)` installs every number a forest's record in `m` states that
differs from the sampler's: the variance forest's power and base, and a mean
forest's own sd, power and base, each through the code `$setVarianceForest`
or `$setForest` runs, so the result is bitwise that door's. A number the
record does not state, a copy from the fitting function's level among them,
is left as it is. Structure is still refused before anything is stored, and
the later write wins between `$setModel` and the named door (dec-B652).

## Context

- dec-B652 (the rule); dec-B524, revised in part; dec-B254, dec-B518,
  dec-B523, dec-B551, dec-B554; dec-A258's calls 11, 19 and 31, numbered in
  setmodel-parameters-not-structure.md, Calls made.
- `setModel` (R/dbarts.R); `setModelOnForests`, `levelDepths`,
  `levelLeafPrior`, `refuseShareDifference` (R/fittingLevel.R);
  `keepModelRecords`, `movedStructureRefusal` (R/records.R); the variance
  record in `resolveSamplerSpec` (R/spec.R); `writeForestDoor`,
  `writeVarianceForestDoor`, `modelWithDepth`, `modelWithForestSd`
  (R/forestDoor.R).
- A variance forest exists only on a model of one forest (creation refuses
  `variance` beside several forests), so its install is on the one-forest
  route alone.

## Where each statement is recorded

- Variance forest: `dbartsVarianceRecord@stated`, today `"n.trees"` only.
  Creation adds `"power"` and `"base"` where `varianceForest()` states them;
  an unstated one holds the mean depth copied at creation and is not stated.
  `$setVarianceForest` adds the depth names it writes.
- Mean forest on a model of several: `dbartsForestRecord@stated` names a
  stated power or base (creation and `$setForest` already write it); an sd
  is stated where the record's `sd` is not NA. Forest 1's depth is read from
  the tree prior (call 32), its record holding the same.
- A model of one forest and a multinomial model: the forest's own depth and
  size are the fitting function's (the tree prior and leaf prior), which
  `$setModel` installs today; nothing new is recorded.

## What $setModel installs, by sampler kind

- One forest: as today, plus the variance forest's stated power and base
  where they differ from the sampler's, by `$setVarianceForest`'s
  validation, record write and engine call (`setForestTreePrior` on the
  variance forest).
- Several forests, BCF included: per depth name, the level first, as today:
  it reaches the candidates that state none of their own on the sampler, and
  the one candidate whatever it states (dec-B523); its value is read from the
  reached forests the given model does not state. Then each forest whose
  given record states the name at a value other than the one it holds once
  the level is written takes it as `$setForest` writes it: the record, its
  `stated`, forest 1's tree prior, and the engine's per-forest depth. Then
  the leaf prior as today, and each forest whose given record states an sd
  takes it as `$setForest(f, sd = )` writes it (`modelWithForestSd`,
  `setForestSd`), unless the sampler's record states that sd or, where the
  level's leaf prior does not size the forest, it is the sd in force. A
  number the given record does not state is left, so a basis forest's copied
  depth and a forest stating its own on the sampler no longer refuse the
  call.
- Multinomial: the forests take one statement, read from the tree prior,
  which `$setModel` installs today; an sd is refused at creation. No change.
- Heteroscedastic: one forest; see the first item.

## Order

Every check, then every engine write. The checks: structure, the leaf scale,
split probabilities, coefficients (still refused, naming `$setForest`), the
parts of a shared total compared with those the sampler holds after the own
installs, and the variance numbers validated as the door validates them. An
sd install's own refusal, a response with no spread, is not reached (call 9).
The writes: the route's engine call (the
level, depths, residual prior, move settings), then the mean forests' sd
installs, then the variance forest's depth; each of the later two can no
longer refuse once checked. The model is stored last.

## Copy, reload, older models

A copy and a reload re-create from the model, whose records then hold the
installed numbers and statements, so they run what the sampler runs. A model
saved by this development build carries no variance depth statement: it
reads as not stated and is left, as today. 0.9-34 had no variance forest and
no per-forest settings, so nothing shipped is owed a migration.

## Constraints

- No draw moves for a call taken today with a model stating nothing
  different: the trio bitwise against benchmarks/baselines/MANIFEST, and
  the inert pins on every sampler kind.
- No engine or bridge change; no change to `$setForest`'s or
  `$setVarianceForest`'s draws.
- Out of scope: the coefficient's prior through `$setModel`, the
  multinomial per-category settings.

## Steps

1. The variance record's statement at creation and at its door.
2. The variance install in `setModel`.
3. The mean forests' own depth and sd installs in `setModelOnForests`.
4. Tests in test-setmodel-forests.R: the pins below; the hand-edit pins
   rewritten on models built through doors (dec-B554).
5. Help on setModel, setForest, setVarianceForest; the NEWS item on the
   forest door.

## Verification

- B built with `varianceForest(power = 4)` (and `base = 0.8`):
  `A$setModel(B$model)` draws bitwise as `A$setVarianceForest(power = 4)`.
- A mean forest's stated sd, power and base: `$setModel` of a model built
  with them equals `$setForest(f, ...)` bitwise on several forests.
- `dbartsSpec(data, power = 2.5, variance = varianceForest())$model` moves
  the mean depth and leaves the variance forest.
- A sampler's own model is inert on every kind.
- Another variance tree count is refused and the sampler is unchanged.
- A copy and a reload run what the sampler runs.
- A later `$setVarianceForest` after `$setModel` wins.
- The gates in the prompt: both libraries, tests/cpp, the suite, the trio
  `--bitwise --strict-coverage`, the four snapshots, the exact gates in
  quick, lint, air, codoc, win drift and doc freshness.

## Calls made

1. A variance depth statement lives in the existing `stated` slot, as a mean
   forest's does. Alternative: a slot of its own.
2. A stated depth is installed where it differs from the forest's value once
   the level is written, as `$setTreePrior` then `$setForest` would leave it,
   so a forest the model states at the sampler's own value keeps it where the
   level moves the others, as a new sampler from the model runs. A stated sd
   is compared as the door compares, with the sd in force, where the level's
   leaf prior leaves the forest's size alone; where it writes that size, a
   statement the sampler's record does not make is installed. A stated sd the
   sampler's record already makes is not, so the one candidate stating an sd,
   handed its own model with another leaf prior by hand (a model creation
   refuses), takes the leaf prior as today. Alternative: compare every
   number with the sampler's value before the call, which loses a stated
   depth equal to it when the level moves that forest (the review's F1),
   or every sd with the sd in force before the call, which loses one the
   level would resize.
3. A number the given record does not state is left, so the own-difference
   refusals on unstated numbers and the refusal of a withdrawn statement
   (dec-A258's call 35, for `$setModel`) go: dec-B652's "a number the record
   does not state is left as it is". This revises call 35 as well as the
   calls dec-B652 names (11, 19 and 31). Alternative: keep refusing a
   withdrawal, naming a new sampler.
4. The level first, the own installs after, as `$setTreePrior` then
   `$setForest` would; the level's value read from the reached forests the
   given model does not state. Alternative: own installs first, when a
   forest the given model states at the sampler's value would then follow
   the level.
5. The one candidate keeps dec-B523's rule, the level reaching it whatever
   it states; a number the given record states there is an own install,
   which records the statement. Alternative: the level's write alone, the
   flags kept (call 28).
6. A coefficient difference stays refused naming `$setForest`: dec-B652
   names sd, power and base. Alternative: install it through
   `setForestCoefficient`.
7. The parts of a shared total are compared after the own sd installs, so a
   model from a sampler whose forest stated an sd live is taken, and one
   created with that forest stating it, whose sharers took other parts, is
   refused as today. Alternative: none that keeps the parts set once.
8. A hand edit that changes a value and its statement together is read as a
   statement (dec-B554: a record slot is not a door, and the record cannot
   tell the two apart); one that changes a value alone is left. On a model
   of one plain forest, whose own numbers are the fitting function's tree and
   leaf priors, a hand edit of those is installed as the level is, and the
   record's copy of them is not read.
9. The R-side refusal of an sd stated against a response with no spread is
   dropped: the unit is fixed at creation and carried by a copy and a
   reload, a constant response gets a unit of 0.25, and probit and logistic
   fix it, so no call was found to reach it; the bridge's refusal in
   `setForestSd` stays as the backstop. Alternative: keep it as an R-side
   check no test can reach.
10. A model whose forests follow a level of 2.5, handed to a sampler whose
    every candidate states its own depth, is taken and changes no depth,
    where `$setTreePrior(power = 2.5)` refuses a level that reaches no
    forest. A new sampler from that model runs its forests at 2.5, so this
    differs from creation, as any statement the sampler makes and the model
    does not: the model's numbers are copies of its level, which dec-B652
    leaves. Alternative: refuse a model whose level differs and reaches no
    forest, naming `$setForest`, as `$setTreePrior` does.

## Landing note

Landed 2026-11-08 by fast-forward from 73705f36c to b1e7379c7: the plan (273a8dad3), the code (9ff0c6ab2), the
tests (c41464362) and two fixes from the review (be661417f, which compares a forest's stated number with the
sampler's before the call so the one candidate's own sd beside another leaf prior takes the leaf prior as
before, and b1e7379c7, which compares a stated depth once the level is written and a stated sd where the level
leaves its size, and drops the unreachable no-spread check, call 9). Built as planned, with calls 2 and 9
as the review settled them. R only; no engine or bridge change. Gates: the suite 43114 results, 0 failed; the
trio bitwise with strict coverage (55 identical, 0 skipped; bcf and multinomial every channel identical); the
four snapshot files 27 of 27; the exact gates in quick 49 of 49; lint, air, codoc, win-drift and
doc-freshness clean; all ten CI workflows green on 1650904ba; the rebase onto main differed only in docs.
Owed, found in review and not this slice's (P1): a probit sampler of several forests whose candidate states
an sd at creation refuses its own model, against the help's "always accepted"; the root TODO carries it as
setmodel-probit-stated-sd.
