# at(): test rows that are other rows with some variables changed

Status: BUILT 2026-12-28, the whole surface, computed by building the rows.
Plan: [test-mutations.md](../plans/test-mutations.md), whose later slices link a
sampler's test offset to its training offset and route fewer trees. They
change how a result is computed and not what it is. Rulings: dec-B906 to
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
([`keepOutsideNames`](../../R/at.R)), with no environment kept. `.data$x` and
`.env$x` say which. A function that keeps its test rows, which is all but the
`predict` ones, refuses a function from no package
([`refuseAtFunctions`](../../R/at.R)), as a formula does.

A variable that a fit holds only as computed (`log(x)`) can be set with no raw
data. To read it, the data of the fit's call are looked up again and checked
against the columns the fit holds ([`atRecover`](../../R/at.R)); failing that,
the message asks for `data =`.

## Offsets, weights and trials

An offset that reads a variable set is evaluated again at each setting. One that
does not is the base row's own, a plain vector included, since the base rows are
the training rows ([`atOwnOffset`](../../R/at.R)). With `data =` they are other
rows, and a plain vector stops as it does for any new rows. Weights, a count
response's trials and forest bases follow the same rule.

A value given beside `at()` is one number, one for each base row, or one for
each row and setting ([`atPerRow`](../../R/at.R)). The offset of a multinomial
model is a matrix with a column for each category, and so has a row for each
base row or each stacked one.

## Where it is taken

| Function | Kept there | Settings are |
|---|---|---|
| `predict` of every fit class | no | the last dimension |
| `test =` of `bart` and `rbart_vi` | yes | the last dimension of each test element, and of `extract` and `fitted` with `sample = "test"` |
| `test =` of `dbartsData` and `dbarts`, `$setTestPredictor`, `$setTestPredictorAndOffset` | yes | the dimension after the rows, in `$run()` |
| a sampler's `$predict` | no | the dimension after the rows |

A sampler's result has its settings second, before the samples and chains, since
that is the order the engine writes: a `dim` is set and no value moves. A
compiled caller sees the test rows as one flat count. The R callback of
`rbart_vi` sees a matrix, rows by settings.

It is refused, by name, as data to fit, inside another `at()`, at `bartBT` and
`xbart`, and at `$predictForests`, `$samplePriorPredictive` and `$getTrees`,
which take rows and could take it later.

## What is stored

A data object and a sampler keep a record beside the test rows
([`atRecord`](../../R/atTest.R)): the object as written, the settings and their
labels, the variables it reads and sets, whether its rows are the training rows,
and whether its offset is theirs or one that was given. Test rows are read
through one accessor, [`dataTestRows`](../../R/dataAccess.R), and nothing else
reads the slot. A data object holds the rows themselves. A sampler whose test
rows are its training rows under settings holds, in place of them, what differs
([`atOverlay`](../../R/atTest.R)), and the rows are made when they are read.

A fit keeps its test elements with the settings' dimension, and in `at.test` how
they are laid out ([`atLayout`](../../R/atTest.R)). `extract` and `fitted` undo
it, do what they do for any test rows, and put it back
([`atTestRead`](../../R/atTest.R)), so no method has a second path. The two parts
of a hurdle fit hold the stacked rows.

## A sampler's test rows follow its training rows

After `$setPredictor`, the per-observation update and `$setData`, the test rows
are the changed training rows under the same settings
([`withFollowedRows`](../../R/atTest.R)). An expression is evaluated again only
where a variable it reads has changed, so one that draws random numbers does not
move the user's stream. A refused update changes neither.

- An expression that fails after the predictors were changed leaves them changed
  and the sampler with no test rows, and the error says both. Evaluating first is
  not possible where the trees decide row by row what is taken.
- New data given with `$setData` bring their own test rows if they have any;
  otherwise the settings are evaluated in them before anything is installed.
- A sampler can follow only what it holds. `dbarts()` and the setters refuse
  settings that read a variable held only as computed
  ([`refuseUnheldAt`](../../R/atTest.R)). A fit takes them, and its sampler then
  refuses a change of predictors until the test rows are replaced.
- `$setTestPredictor` with a `column` is refused: the rows have no column of
  their own to replace.

The test offset is the training rows' own when the rows are made. It is installed
as a plain test offset, and `$setOffset` warns once that it stays behind. The
next slice of the plan makes it follow.

## A hazard fit

The settings are of subjects, one row each. The stacked subjects are expanded to
a row for each period afterwards, periods slowest
([`atPeriodRows`](../../R/atTest.R)), so `yhat.test` has a row for each subject
at each period and `type = "survival"` one for each subject. `period`, the time
and the status cannot be set.

## Cost

A result has draws x rows x settings numbers, and the stacked rows are built
before it is computed. There is no limit on size; the help says what it costs.
