# The real sets of the count list

How the real outcomes of `counts-accuracy-1` were chosen, and how each is prepared.
`counts-real.csv` has every line that was judged, with its verdict; `counts-real.R`
has the recipe of each that is in.

No published collection of count regressions was found, so a sheet was gathered by
hand: 128 lines, a line being an outcome and its predictors, 41 of them used in an
earlier study here. It is what could be found, not a sample. The rule below was
fixed first, but for one clause, changed later as said below. Two people applied it
apart to what the sheet says of each line, never looking at a fit, a score, or the
outcome's average, scatter or zeros. Once
the files were read, three more lines failed a clause that the sheet could not show
(29, 75, 84). 95 lines are in, from 73 sources, and 33 are out.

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
   the same things, and without names of a group that is kept together or of a
   single row.
7. **Listed once**: of lines with one file and one outcome, the one with most
   predictors.

**Clause 6 was changed after it was fixed.** It said that columns known only after
the outcome stay, since "we compare descriptions of the data, not forecasts". But the
report speaks of predicting rows that a version has not seen, and a column that the
count itself brought about would do that work for it. The clause was changed once the
files had been read, and before any fit of the list's first study, of
[twelve priors on the shape](../../../docs/design/negative-binomial.md#2c-the-prior).
Those priors were written down by then; the people who made the change were not to
know of that study. An earlier study, not of this list, had fitted 38 of the 95
outcomes. The clause now reads: a predictor goes if it is settled only after the count
is complete, or is brought about by it; one settled together with the count, or that
measures its exposure, stays. Out went by the change alone:

- brought about by the count: the host's rank (3), a team's wins, playoffs and ranks
  (16), the publisher's mark on the count (18), the yearly fee that only visitors pay
  (74), the dead of the events counted (83);
- settled later: salary and league of the next year (15), the day the permit expires
  (54), the highest point and the oxygen (68), whether the patient came back (72), the
  loan as it was given (76), whether an article is free to read (88), the final grade
  (105).

A birth weight (21), a death that ends a stay (11) and where a patient is discharged to
(72) are settled as the count is, and stay, as do a patient's tests and a player's hits.
So does a standing condition that was only read later, as the staff of a nursing home
(86) or the unemployment of a county (35 to 40).

A column made from the outcome, holding it or part of it, was out before too: a player's
career runs hold this season's, and the value of the homes sold over their price gives
the number sold. Each column's meaning was read in its source's own words. Then a
program looked for any column, or sum, difference, product or ratio of two, that gives
the count or its log to within a few percent, or bounds it.

**Other rows can give the count away as well.** What names the same thing stays on one
side of a split. That is the group **kept**: the first named one with ten or more
names. For six lines it had to be found in the rows:

| Line | Kept together |
|---|---|
| 30 | the pads of one board, told by opening, solder and mask |
| 44 | the same message sent again: rows alike in all but the time and the count |
| 54 | the permits of one address, which one inspection may cover |
| 73 | bookings alike in the whole record, where no agent is named |
| 83 | each confrontation is in the file twice, once from either side: the row with the lower state code first is kept, which is the one that has the build-up of arms where the two differ |
| 93 | the four classes of damage of one trial, which add up to the potatoes tried, told by energy, weight, genotype and rod |

The RAND files (94 to 96) name no family; persons of one plan, site, income and family
size are kept together, whatever numbers lie between them. A program compared the share
of test rows with a twin in training, and looked for small groups of rows with one
total, both against the counts shuffled.

For each line that is in there are also its **source**, the lowest number among the
lines that share rows; the **offset**, the exposure if it varies; the columns
**dropped**; and the **mark**.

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

The county lines (35, 36, 38 to 40) have more rows than the sheet, which counted only
counties with no value missing. Here a county with a missing value is kept, as the
preparation has it for every line.

Line 6 counts among the sources with 500 training rows, which are told by four
fifths of all rows; since its units stay together, its splits have 455 to 500.

## Where the files are kept

`sources.csv` has each file's address and the sha256 of the copy of 2026-12-28.
Most addresses are of a fixed version. Seven sets may give another file later, and
14 outcomes from 10 sources need their dated copies:

| Set | Lines |
|---|---|
| `cms` | 42, 69, 70, 86 |
| `countyhealth` | 35, 36, 38, 39, 40 |
| `nyc-bicycles` | 18 |
| `nys-inspections` | 54 |
| `openalex`, whose answers carry the time they took, so never the same file twice | 88 |
| `collisions` | 57 |
| `airbnb` | 3 |

The dated copies are not published. If they are, their address goes here and into
`datedCopies` in `counts-real.R`, and `fetch` takes them from there. Until then a
copy that someone was given goes under `data/<set>/`. A study without them leaves
those outcomes out, and its report says so.
