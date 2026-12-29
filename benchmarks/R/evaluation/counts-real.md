# The real sets of the count list

How the real outcomes of `counts-accuracy-1` were chosen, and how each is prepared.
`counts-real.csv` has every line that was judged, with its verdict; `counts-real.R`
has the recipe of each that is in.

No published collection of count regressions was found, so a sheet was gathered by
hand: 128 lines, a line being an outcome and its predictors, 41 of them used in an
earlier study here. It is what could be found, not a sample. The rule below was
fixed first. Two people applied it apart to what the sheet says of each line,
never looking at a fit, a score, or the outcome's average, scatter or zeros. Once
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

What clause 6 puts out was judged from the meaning of each column in its source's
own words, and then by machine: any column, or any sum, difference, product or
ratio of two, that gives the count or its log to within a few percent, or bounds
it. Out went

- a column made from the outcome, holding it, or part of it: a player's career runs
  hold this season's, and the value of the homes sold over their price gives the
  number sold;
- a column fixed only once the count was complete, or that the count brought about:
  the final grade after a year's absences, a team's wins after its runs, the terms
  of a loan given on the credit file that has the count.

Another quantity of the same time stays: a patient's lab tests beside the drugs, a
player's hits beside his runs.

For each line that is in: its **source**, the lowest number among the lines that
share rows; the group **kept** on one side of a split, the first named one with ten
or more names; the **offset**, the exposure if it varies; the columns **dropped**;
the **mark**. The RAND files (94 to 96) name no family; persons of one plan, site,
income and family size are kept together, whatever numbers lie between them.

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

The address of the dated copies: none yet. Once they are published, it goes here
and into `datedCopies` in `counts-real.R`, and `fetch` takes them from there. Until
then a copy that someone was given goes under `data/<set>/`. A study without them
leaves those outcomes out, and its report says so.
