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
([`keepOutsideNames`](../../R/at.R)), with no environment kept. There is no way to
say which, as `transform()` has none: a user renames the variable. A function that keeps its test rows, which is all but the
`predict` ones, refuses a function from no package
([`refuseAtFunctions`](../../R/at.R)), as a formula does.

A variable that a fit holds only as computed (`log(x)`) can be set with no raw
data. To read it, the data of the fit's call are looked up again, and what the
fit made of the variable is made again: the computed columns, the offset, the
weights, the bases, the trials and the groups, those of them that read it. Where
one differs from the fit's by more than its last digits, the message says which
and asks for `data =` ([`atFitReader`](../../R/at.R)). All of them are held to the
fit's for a variable that the fit never used, or that only a term with random
numbers uses. Two things cannot be seen: a change of such a variable itself, and
one that does not show in what the fit holds, such as one of `x` in `I(x * z)`
where `z` is 0.

`pdbart` and `pd2bart` average over the same rows, those that a formula fit holds
([`pdbart.base`](../../R/partialDependence.R)), and set each grid value in them as
`at()` does.

With `data =` a name the fit reads is a column of those rows or an error, and
never the caller's variable; so are an `rbart_vi` fit's groups (dec-B1060).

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
and whether its offset is theirs or one that was given. Test rows are read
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

After `$setPredictor`, the per-observation update and `$setData`, the test rows
are the changed training rows under the same settings
([`withFollowedRows`](../../R/atTest.R)). An expression is evaluated again only
where a variable it reads has changed, so one that draws random numbers does not
move the user's stream. The rows keep the offset and the weights they had.

- `$setPredictor` makes the test rows of the proposed predictors first
  ([`followedSet`](../../R/atTest.R)), so where an expression fails nothing has
  changed. An update that the trees then refuse changes nothing either, but its
  expressions have run, and one that draws random numbers has moved the stream.
- Where the trees decide row by row what is taken (`forceUpdate = "partial"`, the
  per-observation update) the rows can only be made afterwards. An expression
  that fails there leaves the predictors changed and the sampler with no test
  rows, and the error says both.
- New data given with `$setData` bring their own test rows if they have any;
  otherwise the settings are evaluated in them before anything is installed.
- A sampler can follow only what it holds. Settings that read a variable held
  only as computed, `x` in `log(x)`, are taken where the values are at hand, and
  the values are kept in the record. They stand while every column made of the
  variable stays as it was. A change of one of those stops and changes nothing,
  the per-row updates included, which are tried before they are made with the
  column as it would be if every row took its value
  ([`refuseLostColumn`](../../R/atTest.R)).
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
