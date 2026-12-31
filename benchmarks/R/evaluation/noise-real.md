# The real sets of the noise list

How the 13 real outcomes of `noise-accuracy-1` were chosen, and how each is prepared.
`noise-real.csv` has all 47 that were judged, with the verdicts; `noise-real.R` has
the recipe of each that is in.

The 47 are the numeric outcomes of two published collections, TabArena v0.1 and
OpenML-CTR23 (OpenML collection 353). The rule below was applied to what the sources
say of a set and to the file itself, never to a fit or a score. Nobody looked at
whether the noise of an outcome varies: choosing sets where it does would favor
versions that find much of it.

Two people agree on all 47, but each knew the other's list. A third, who saw no one's
verdicts, agrees on 46. They would leave out `airfoil` by clause 1: its level is the
measured one less a formula in speed, thickness, span and distance (NASA RP-1218, eq.
19), the thickness being read off fitted curves. It stays: speed and thickness are among
its predictors, so given them the outcome is the measured level moved by a known amount,
and its noise is the measurement's. They read clause 1 before it said that the
arithmetic may use the row's predictors; we added that because of this set.

## The rule

An outcome is out if any clause fails.

1. **Nothing about it is made up.** Out where what a row describes, its outcome or a
   predictor was made up or simulated, or the outcome was worked out by a formula or a
   program, by the source's words or as the file itself shows. Plain arithmetic on
   recorded values of the outcome passes (a change of unit or scale, a sum, a median),
   and it may use the row's predictors too, as a rate over a population or a level
   scaled by a known speed does. So does a predictor calculated from what is known of a
   real thing (a distance on a map, a property of a molecule).
2. **It is a quantity**, not a count, a grade, or a code or place.
3. **Its rows are not readings of one machine or place one after another.** Separate runs
   or jobs pass.
4. **At most one row in ten holds the same value.**
5. **Listed once**: of a set in both collections, TabArena's copy stays.

In are 13, seven of them of money and four of those of homes; 34 are out. The clauses, the
one in ten and joining the two collections are ours.

## How each is prepared

| Set | Recorded to | Kept on one side of a split | Left out |
|---|---|---|---|
| fish toxicity, 907 rows | .001 | rows alike in all predictors, 774 | |
| concrete, 1,030 | .01 | mixes, alike in all but age, 428 | |
| airfoil, 1,503 | .001 | runs, alike in all but frequency, 106 | |
| Fiat 500, 1,538 | 1 | rows alike in all predictors, 1,515 | |
| county votes, 3,107 | one vote, before the log of votes over population | | |
| Brazilian rents, 10,692 | 1 | rows alike in the whole file, 10,334 | the four parts of the total |
| Miami homes, 13,776 | 100 | | |
| California homes, 20,640 | 100 dollars, before the log | | |
| superconductors, 21,263 | .001 | rows alike in all predictors, 15,170 | |
| King County homes, 21,613 | 1 | a home, by its place, sizes and year, 21,416 | |
| wages 1988, 28,155 | .01 | | |
| diamonds, 53,940 | 1 | stones alike in carat, cut, color, clarity and price, 39,756 | |
| video transcoding, 68,784 | .001 | videos, by name, 1,099 | the name, and memory used |

- **The unit** is the largest power of ten that 99 in 100 values are multiples of,
  before any log. Concrete is the exception: 70 percent of its values are whole psi
  turned into MPa, and its unit is .01. A forecast is scored by the chance it gives to
  the recorded value and half a unit to either side, so that repeated values cannot
  earn an endless score.
- **Ends.** The file of California homes has every median of 500,000 dollars or more as
  500,000 or 500,001 (992 rows) and every one under 15,000 as 14,999 (4). There the
  score is that of the chance of 499,950 or more, and of less than 14,950.
- **What is kept together** is what names the same thing, else rows alike in all
  predictors; the persons of a survey (wages) are not.
- Columns keep the type that the file declares, so that a few that hold numbers are
  factors: the angle of `airfoil`, the year, month, day and ZIP code of King County and
  the floor in Brazil. The rest is as for the count list: a column of one value goes, and
  a test row's missing predictor is filled from the training rows.
- Two alike rows of the Brazilian rents hold a fee of 1,117,000, surely a mistake. They
  stay.

An outcome has 30 random splits below 2,500 rows and 10 above, four fifths to train; at
most 5,000 rows train and 2,500 test.
