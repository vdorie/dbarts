# at(): test rows that are other rows with some variables changed

Status: BUILT 2026-12-28, the whole surface, computed by building the rows, and
the test offset of a sampler, which follows its training offset; and 2027-01-01,
predictions whose settings go down a tree together ([Cost](#cost)).
Plan: [test-mutations.md](../plans/test-mutations.md), whose last slice is the
test rows of a run. It changes how a result is computed and not what it is. Rulings: dec-B906 to
dec-B909, dec-B941 to dec-B944, dec-B975, dec-B976. User help:
[man/at.Rd](../../man/at.Rd).

## The rule

`at(z = list(0, 1), x = x + 1)` is an ordered list of named expressions, and
perhaps rows (`data =`). It holds no result: a function that takes rows works
it out. Its rows are the base rows at the first setting, then at the second,
and so on, and the result is that function's result for those stacked rows with
the settings made a dimension of their own, the last, kept at length 1. That
settles offsets, weights, bases, factors, missing values, groups and predictive
draws without a rule for each. The tests compare each result with the one for
the rows built by hand
(["held to the one for the rows built by hand"](../../inst/tinytest/test-at.R)).

A computed column (`log(x)`, `poly(x, 2)`) that reads no variable set is the
training one, not computed again, so there the two can differ in the last bits.

## Working it out

[`atBaseOfData`](../../R/at.R) gives the base rows of a fit's or a sampler's
own data: the variables as the user gave them, the columns that hold them, and
what each computed column, offset, weight, basis or group reads.
[`atBaseOfRows`](../../R/at.R) gives those of `data =`.

[`evaluateAt`](../../R/at.R) evaluates the expressions in order, each in the
rows as changed so far. A list is settings; anything else is one setting. An
expression that reads no variable set before it is evaluated once, so a 20 x 20
grid holds 20 + 20 values and a table that says which setting uses which.
[`stackAtRows`](../../R/at.R) makes the rows and
[`atSettingsMargin`](../../R/at.R) gives the result its dimension.

What an expression may read, in this order: a column of the rows; then the value
its name had when `at()` was written
([`keepOutsideNames`](../../R/at.R)), with no environment kept. There is no way to
say which, as `transform()` has none: a user renames the variable. A function of
the user's is one of these values, and is kept with the test rows.

A variable that a formula reads only in something computed, `x` in `log(x)`, an
offset or a basis, has no column of its own. The data object keeps its values at
the fit's rows, in the slot `read.values`
([`withReadValues`](../../R/at.R), dec-B1112), and nothing is read from the data
of the call. That costs a formula of such terms 8 bytes a row for each of those
variables, and a formula of plain columns nothing. Weights that are a variable
are kept so too, since `$setWeights` changes them and not the variable. A column that the formula did not read is
in no fit, and an expression that reads one stops and asks for `data =`, rather
than take a variable of the caller's with its name.

`pdbart` and `pd2bart` average over the same rows, those that a formula fit holds
([`pdbart.base`](../../R/partialDependence.R)), and set each grid value in them as
`at()` does.

With `data =` a name the fit reads is a column of those rows or an error, and
never the caller's variable; so are an `rbart_vi` fit's groups (dec-B1060).

## Offsets, weights and trials

An offset that reads a variable set is evaluated again at each setting. One that
does not is the base row's own, a plain vector included, since the base rows are
the training rows ([`atOwnOffset`](../../R/at.R)). What the settings do to it is
held as a change, a number to add at each stacked row
([`atOffsetChange`](../../R/at.R)): an offset set later has no expression to
evaluate again, and keeps the change, until `$setOffset(NULL)` clears the
expression, the formula's offset terms and the change
([`putTrainingOffset`](../../R/atTest.R)). Added so, an offset that reads a variable
set equals the one worked out for the rows built by hand to rounding, and one that
does not equals it exactly. With `data =` they are other rows, and a plain vector
stops as it does for any new rows. Weights, a count response's trials and forest
bases follow the same rule.

A value given beside `at()` is one number, one for each base row, or one for
each row and setting ([`atPerRow`](../../R/at.R)). The offset of a multinomial
model is a matrix with a column for each category, and so has a row for each
base row or each stacked one.

A hurdle fit's two parts may have offsets that read different variables. Each
part keeps its own list of what reads what, and its offset is worked out from
that one alone ([`atBaseOfFit`](../../R/at.R),
[`atFitOffsets`](../../R/at.R)).

What a data object, a sampler, its `$predict`, its `$samplePriorPredictive` and a
hurdle's zero part need of an object is made in one place,
[`atTestSet`](../../R/atTest.R): the settings, the rows, their offset, their
weights and the record. `predict` of a fit adds its own arguments around the
same parts ([`predictAt`](../../R/at.R)).

## Where it is taken

| Function | Kept there | Settings are |
|---|---|---|
| `predict` of every fit class | no | the last dimension |
| `test =` of `bart` and `rbart_vi` | yes | the last dimension of each test element, and of `extract` and `fitted` with `sample = "test"` |
| `test =` of `dbartsData` and `dbarts`, `$setTestPredictor`, `$setTestPredictorAndOffset` | yes | the dimension after the rows, in `$run()` |
| a sampler's `$predict` | no | the dimension after the rows |
| `$samplePriorPredictive` | no | the last dimension |

A sampler's result has its settings second, before the samples and chains, since
that is the order the engine writes: a `dim` is set and no value moves. A
compiled caller sees the test rows as one flat count. The R callback of
`rbart_vi` sees a matrix, rows by settings.

It is refused, by name, as data to fit, inside another `at()`, at `bartBT` and
`xbart`, and at `$predictForests`, `$getTrees` and the `newdata` of `pdbart`,
which take rows and could take it later.

## What is stored

A data object and a sampler keep a record beside the test rows
([`dataAt`](../../R/atTest.R)): the object as written, the settings and their
labels, the variables it reads and sets, whether its rows are the training rows,
whether its offset is theirs or one that was given, and the change that the
settings make to it. Test rows are read
through one accessor, [`dataTestRows`](../../R/dataAccess.R), and nothing else
reads the slot. Both hold the rows themselves; the plan's third slice brings a
form that holds only what differs from the training rows.

A fit keeps its test elements with the settings' dimension, and in `at.test` how
they are laid out ([`atLayout`](../../R/atTest.R)). Its class is what it is without
`at()`. Where `extract` or `fitted` is asked for the test rows, each method hands
over to [`atTestRead`](../../R/atTest.R), which undoes the dimension, calls the
method again and puts the dimension back. The two parts of a hurdle fit hold the
stacked rows.

## A sampler's test rows follow its training rows

After `$setPredictor` and the per-observation update, the test rows are the changed
training rows under the same settings ([`followedSet`](../../R/atTest.R)). An
expression is evaluated again only where a variable it reads has changed, so one
that draws random numbers does not move the user's stream. The rows keep the
weights they had, or, where the number of settings has changed, take the training
rows' again; a hazard fit's rows, one for each subject and period, cannot, and keep
them.

- `$setPredictor` makes the test rows of the proposed predictors first, so where
  an expression fails nothing has changed. An update that the trees then refuse
  changes nothing either, but its expressions have run, and one that draws random
  numbers has moved the stream.
- Where the trees decide row by row what is taken (`forceUpdate = "partial"`, the
  per-observation update) the rows can only be made afterwards. An expression
  that fails there leaves the predictors changed and the sampler with no test
  rows, and the error says both.
- New data given with `$setData` bring their own test rows or none, as they do for
  test rows given as rows.
- The forests' bases at the rows wait, as those of the training rows do, for
  `$setForestBasis()`. With another number of settings a basis that reads a
  variable `at()` sets is made again at once, from the code in force; any other
  goes on waiting. Values given for one stay while there are as many settings,
  and with another number the call stops and changes nothing, except a change made
  row by row, which leaves the sampler with no test rows.
- A kept variable goes when a column computed of it changes, since the new column
  does not say what the variable is, and when a data frame of new predictors has
  other values of it, though its column stays, as that of `I(x > 2)` may
  ([`changedReads`](../../R/at.R)). Which of the engine's columns a formula
  computes, and from which variables, is worked out once, when the design is made
  ([`computedColumns`](../../R/at.R)). So settings that read `x` in `log(x)`
  stand while `z` changes, and a change of `log(x)` stops and changes nothing, the
  per-row updates included, which are tried before they are made with the column as
  it would be if every row took its value
  ([`refuseLostColumn`](../../R/atTest.R)).
- What a setter writes is made before the engine takes the predictors, so an error
  leaves the sampler and its data as they were
  ([`newPredictors`](../../R/at.R)).
- `$setTestPredictor` with a `column` is refused: the rows have no column of
  their own to replace.

### Their offset

The test rows take every change of the training offset, from R, the C API or a
sweep hook (dec-B942), until `$setTestOffset` or `dbarts_sampler_setTestOffset`
gives them one of their own. This is of `at()` rows of the training rows alone;
any other test offset stays as it was set (dec-B975).

The engine does the following. [`Sampler::linkTestOffset`](../../src/bartcore/sampler.hpp)
marks the test rows as the training rows some number of times over and holds the
change, and each chain, as it records a draw, adds its own training offset in
force and the change
([`ColumnStore::addFollowedTestOffset`](../../src/bartcore/data.hpp)). So the offsets that a
sweep hook gives each chain, and a level shift, need no step of their own. In R,
[`linkTestRows`](../../R/atTest.R) is called wherever an engine comes to hold test
rows, and `offset.test` of the data shows the sum
([`withFollowedOffset`](../../R/atTest.R)).

- After `$setPredictor` the change is worked out at the new rows, and the
  training offset is what it was: the sampler does not evaluate it again. The two
  agree again once the caller sets the offset of the new rows. An offset that
  needs a variable the change of predictors loses stops it, as a row does.
- New predictors can change the number of settings, as with
  `at(z = as.list(unique(z)))`. An offset that follows is made for the new rows
  with them. One of the test rows' own is used for the new settings where it is
  the same in every setting, as one number or one for each base row is. Where it
  differs between them there is none for a new setting, and the change stops
  before anything is written ([`keptAtOffset`](../../R/atTest.R)).
- The category offsets of a multinomial sampler are set by R alone, so R copies
  the training rows' to the test rows there and the engine has no link
  (`bartcoreSamplerSetCategoryOffset` in [bartcore.R](../../R/bartcore.R)).
- Not followed: rows of `data =`, an `offset.test` given beside `at()`, and a
  hazard sampler's rows, which are subjects at every period where its training
  rows are those at risk. `$setOffset` warns once of an offset left behind.
- While `rbart_vi` runs, its test rows keep the offset without the groups'
  intercepts, which it adds to the draws itself. In the sampler that it returns
  that offset is theirs, and stays behind as any other does.

## A hazard fit

The settings are of subjects, one row each. The stacked subjects are expanded to
a row for each period afterwards, periods slowest
([`atPeriodRows`](../../R/atTest.R)), so `yhat.test` has a row for each subject
at each period and `type = "survival"` one for each subject. `period`, the time
and the status cannot be set.

## Cost

A result has draws x rows x settings numbers, and the stacked rows are built
before it is computed. There is no limit on size; the help says what it costs.

A prediction does not cost settings times one setting's. R passes the number of
settings with the rows ([`stackAtRows`](../../R/at.R)), where no row was left
out ([`preparePredictRows`](../../R/data.R)), and for a hazard fit's survival
that number times the periods ([`hazardPredictRows`](../../R/bart.R)), since its
rows are the same subjects at each. The engine reads from the cells what the
settings change ([`RowSettings`](../../src/bartcore/row_settings.hpp)), so a
wrong number costs time and never a value. A tree that splits on nothing they
change is gone down once ([`routeSettingsBelow`](../../src/bartcore/tree.hpp)),
and its leaves are added once to a total that the settings share
([`Chain::replaySettings`](../../src/bartcore/chain.hpp)). Where a split is on a
changed column the settings part and the rows stay together, if each setting has
one value there; settings that differ by row go down once for each distinct
set of values. So the order of a sum is not that of the rows built by hand, and
the two agree to rounding.

A linear leaf whose covariate a setting changes has another fit in each setting,
and the settings go down a tree together all the same. Its fit is a part that
they share, the intercept and the slopes of the covariates that none changes,
and a slope times the covariate's value for each that one does. A slope is the
same in every setting, so the slopes of a row's leaves have a total too, and each
setting multiplies it by its own values
([`SettingCovariates`](../../src/bartcore/row_settings.hpp)) once a block of
rows, not once a tree. That keeps, for each such covariate, one number a row of a
block for each distinct setting of it. Where two settings differ by row in
all five columns that the signal is in there is little to share, and linear
leaves take 1.1 to 1.3 times as long as for rows of no relation.

On a 4-core x86 machine with 200 trees and 10,000 rows, 11 values of a number
take a sixth of the time they took as rows of no relation at one thread and a
fifth at four, and two settings half to two thirds
([at-settings-timing.R](../../benchmarks/R/at-settings-timing.R)). `pdbart` and
`pd2bart` predict a grid in the same way. With 75 trees and one thread, `pdbart`
of the variable that linear leaves fit their line in takes a third of the time it
took as rows of no relation at 11 values, and a quarter where it is one of three;
at 100 values it takes a quarter and a sixth. A run's test rows do not go down
together: each setting's rows are routed after every tree.
