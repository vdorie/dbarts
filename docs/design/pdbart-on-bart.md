# pdbart and pd2bart fit through bart

Status: LANDED 2026-10-05 (d0dd9b63 to 4ecaf2aa).
Plan: [pdbart-on-bart.md](../plans/pdbart-on-bart.md). Grown slice by slice;
this text covers all three slices.

## The fit route

A call that passes data is rewritten into a `bart` call and evaluated in the
caller's frame, so an argument written unevaluated, such as `k = chi(df,
scale)`, resolves in `bart`'s prior vocabulary rather than the caller's
([`pdbart.fitData`](../../R/partialDependence.R)). The rewrite removes
pdbart's own arguments, refuses the ones pdbart sets itself (`samplerOnly`,
`test`, `offset.test`, `keepTrees = FALSE`, under either spelling), and adds
`keepTrees = TRUE, keepSampler = TRUE`. The fit is then read exactly as a fit
passed in is: each grid value is predicted from the saved trees. So a data
call, `pdbart(bart(..., keepTrees = TRUE))` and the refit of a fit kept
without its trees are one model at one seed.

A fit kept without its trees or its sampler is refit from its stored call
through the door its argument names show it came from, `bart` or `bartBT`,
with both kept ([`pdbart.refit`](../../R/partialDependence.R)). A sampler
passed with saved trees predicts from them; one without is run over every
setting's rows stacked, the one place the old `samplerOnly` route survives
([`pdbart.drawsAt`](../../R/partialDependence.R)).

Families are refused by name before anything is fit
([`pdbart.refuseFamily`](../../R/partialDependence.R)): from an explicit
`family`, from the response under `"auto"` (a `Surv` response is aft, a
count matrix or a factor of three or more levels multinomial, an ordered one
ordinal), and from a fit or sampler passed in, a hazard sampler known by its
period grid. Multinomial and ordinal stay refused; negative binomial,
hurdle, aft and hazard are refused until their slices.

## The averaged rows

The rows averaged over are the fit's own, less those it gives a weight of 0
or masks out through its active rows, each carrying its stored offset into
its prediction ([`pdbart.averagedRows`](../../R/partialDependence.R)). A
value is therefore the row mean of `predict(fit, newdata, type = "bart")`
with the variable set. pd2bart predicts each grid point as one row only when
every averaged row is that row: two predictor columns, both varied, and one
offset for every row.

Draws come back merged, each chain's in turn. When the fit keeps its chains
apart, as its `varcount` shows, `fd` gains a leading chain margin, so the
argument means the same on `fd` as on the fit's own components; the plot
methods merge it before taking quantiles.

## The translation

Every name `bartBT` takes and `bart` does not is translated, less `x.test`
and `sampleronly`, which are refused
([`pdbartBayesTreeNames`](../../R/tombstones.R),
[`translatePdbartCall`](../../R/tombstones.R)). Each warns once per session
per name and function, package callers included. `power` and `base` are
`bart`'s own names and pass through with no warning; `splitprobs` becomes `split.probs`; `proposalprobs` is set on a
copy of the caller's control or on a fresh one; `sigdf` and `sigquant` reach
`bart` under their own names, since the residual prior rides a family that
cannot be built before the response is known. A setting under both
spellings is refused. `bart`'s defaults message and its `sigdf` and
`sigquant` warnings are held back inside pdbart, their keys restored as they
were found
([`holdingBartNotices`](../../R/tombstones.R)); pdbart shows its own
defaults message instead ([`notePdbartDefaults`](../../R/tombstones.R)).

## The scale and the rows

On a fit, each grid value's rows are predicted through the fit's own
`predict` method at the resolved `type` and averaged per draw, transformed
first and averaged last ([`pdbart.fitDrawsAt`](../../R/partialDependence.R)).
`"auto"` resolves to the link scale, except the mean response on a hurdle
fit ([`pdbart.resolveType`](../../R/partialDependence.R)). Every value of a
variable, or every pair of pd2bart's, is asked for in one prediction, which
costs far less than one each (at.md, [Cost](at.md#cost)), in pieces that hold at
most five million predictions or predictors at once
([`pdbart.averagePieces`](../../R/partialDependence.R)). A piece has as many rows
as grid values where there are enough of both, which is the fastest shape, and
memory grows with neither. The noise of `type = "ppd"` is drawn for each row at
each value by itself, piece after piece, an order that the help does not promise.
Where the rows have no weights, the warning that predictive draws assume weight 1 is given
once, not by each piece. The trials of a binomial fit's predictive draws are worked out on all the rows at once
([`pdbart.withTrials`](../../R/partialDependence.R)), since draws are of one trial only where no row has its own. An offset that reads the
variable beside values of the training rows keeps one prediction a value
([`pdbart.offsetReads`](../../R/partialDependence.R)). A sampler passed
in has no fit to transform through and keeps the slice-1 route on the link
scale, with the offset it holds at every grid value. The result records the
type and the family, and the plot labels read both
([`pdScaleLabel`](../../R/plot.R)).

In a formula fit the rows are those the fit holds, as [`at()`](at.md) has them
([`pdbart.base`](../../R/partialDependence.R)): a varied variable is set in them,
the terms built from it are computed again, and every other term stays as the fit
has it. A variable that a formula reads only in such a term is kept by the fit. A
matrix fit's rows are its coded predictors.

The averaged rows are `newdata`, or the fit's own less those it weights 0,
optionally a sample of `n.average.rows` of them drawn once, kept in the
fit's order, before the grid loop
([`pdbart.frame`](../../R/partialDependence.R)).
`average.weights` weight the average, renormalized over a sample. Each row's
offset is applied once. A formula fit's own rows have it as `at()` gives it
([`pdbart.ownRowsAt`](../../R/partialDependence.R)). For other rows, where the
fit's offset argument can be evaluated on the rows, `predict` evaluates it there; where it cannot, it belongs to the
training rows, and each row averaged over takes its own share of the offset the fit holds
([`pdbart.offsetAt`](../../R/partialDependence.R)). If it reads a variable
that is set, it is evaluated instead on every row the fit kept, with the grid
value set and what it reads from outside the data cut to those rows
([`pdbart.offsetSet`](../../R/partialDependence.R)). One that does not give the
fit's own offset on the rows as they are
([`givesOffset`](../../R/data.R)), such as `a * rates$v` in a fit that
dropped rows, is refused, as `at()` refuses it. The same is asked where a fit
records its offset: one that the predictors it kept do not give, since its values
were of something else or an `na.action` changed them, is held for the training
rows ([`offsetNeeds`](../../R/data.R)). pd2bart's
single-row shortcut applies only on two predictors with one offset for
every row and outside `type = "ppd"`; `newdata` still gives the grid
there, and `n.average.rows` and `average.weights` are ignored with a
warning.

## Survival on aft and hazard fits

On an aft or hazard fit `type` defaults to survival, with the event
probability and the cumulative hazard beside it, each computed per subject
at the chosen times and averaged last. The default time is the training
data's Kaplan-Meier median survival time, or the median of the observed
event times where the curve does not reach one half
([`pdbart.medianTime`](../../R/partialDependence.R)); a hazard fit's times
are read on its period grid. A survival result's `fd` is draws x times x
grid values, the times margin kept and named, chains leading when split.

An aft fit's survival comes from `predict(type = "survival")` as any other
average does. A hazard fit's subjects are, in a formula fit, its own
period-1 rows without the period, or `newdata`; otherwise its coded period-1 rows. In the same pieces as any other fit's
rows, each grid value is set in them, they are coded with their offset, expanded to
the periods up to the largest time only and replayed through the sampler, and
their hazards are cumulated into survival per subject
([`pdbart.hazardDrawsAt`](../../R/partialDependence.R)). A hazard fit of several forests has its survival from
`predict(type = "survival")`, as an aft fit has, which gives each forest its subjects' bases.
Survival changes at the periods alone, so it is worked out at one time of those between two periods ([`pdbart.draws`](../../R/partialDependence.R)). A column `period` of `newdata`
that the fit does not read is dropped under `predict`'s warning, once.
The period is the
time axis, never a predictor, and a hazard sampler, whose rows are
person-period rows, is refused.

The plot methods draw the partial dependence plot by default, the variable
on the axis with one line or image per time, and adjusted curves under
`plot.type = "curves"`, time on the axis with one curve per grid value.
