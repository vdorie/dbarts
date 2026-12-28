# The real sets of the count list

How the real outcomes of `counts-accuracy-1` were chosen, and how each is prepared.
`counts-real.csv` has every line that was judged, with its verdict; `counts-real.R`
has the recipe of each that is in.

No published collection of count regressions was found, so a sheet was gathered by
hand: 128 lines, a line being an outcome and its predictors, 41 of them used in an
earlier study here. It is what could be found, not a sample. The rule below was
fixed first. Two people applied it apart to what the sheet says of each line,
never looking at a fit, a score, or the outcome's average, scatter or zeros. 98
lines are in, from 76 sources, and 30 are out.

## The rule

A line is out if any clause fails.

1. **Anyone can get it**, without an account. A license that is not stated is no
   bar, since the suite fetches files and copies none; stated terms that forbid
   the use are.
2. **It is a real count**: how many things, events or days there were. Not an age,
   a grade, made-up data, or a count to be added up from a list of single events.
   A table the publisher added up passes, each cell a row; so does a number that
   one multiplication turns back into the count.
3. **Every recorded value is the count itself**, not a code for a range. Where rows
   are there, or missing, because of the count ("under 10 withheld", "only if
   someone died") the line is in and marked. A mark still open counts as yes.
4. **Repeats can be told**: the file names what is in several rows. If it does not,
   but each thing is once in each of a few periods, the first period is used.
5. **It is not one long series.**
6. **At least two predictors**, without columns made from the outcome or counting
   the same things, and without names of a group that is kept together.
7. **Listed once**: of lines with one file and one outcome, the one with most
   predictors.

For each line that is in: its **source**, the lowest number among the lines that
share rows; the group **kept** on one side of a split, the first named one with ten
or more names; the **offset**, the exposure if it varies; the columns **dropped**;
the **mark**.

## The preparation, the same for all

- Rows without the outcome, or without a positive exposure, go.
- Dates become days. Text becomes a factor if values recur, else it goes, and so
  does a column of one value. Factor levels are those of the whole file.
- Missing predictors stay missing. Where a column has none in a split's training
  rows, a missing one in its test rows gets the training median or commonest level,
  for every version. The familiar models get that for all missing values and for
  levels their training rows lack.

A set so prepared is checked against the rows, predictors and checksum in
`counts-real.csv`. What an outcome's average, scatter or zeros are is written
nowhere.

## Where the files are kept

`sources.csv` has each file's address and the sha256 of the copy of 2026-12-28.
Most addresses are of a fixed version. Those of `cms`, `msha`, `nyc-bicycles`,
`nys-inspections`, `openalex`, `collisions`, `airbnb` and `countyhealth` may give
another file later, and `openalex`, whose answers carry the time they took, always
does. The suite then stops and says so: the dated copy has to be put under
`data/<set>/`.

## In the list and not run

Line 29, birds counted at Christmas in one region: with the species' name, the hours
and the columns made from the count out, one predictor is left (clause 6).
