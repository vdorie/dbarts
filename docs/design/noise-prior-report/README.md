# The study of a variance forest's default prior: the report

[report.pdf](report.pdf) is the report of the study whose protocol is `docs/plans/noise-prior-study.md`: today's prior, `chisq(3, 0.9)`, against 29 others. The default stays (dec-B1157).

| File | What it is |
|:--|:--|
| `report.tex` | the report's source |
| `cut.R` | cuts the run's file of fits to the one kept here |
| `lib.R` | the fits, the names and every comparison, by code of its own and not the evaluation suite's |
| `tables.R`, `figures.R` | the tables and the figures |
| `numbers.R` | the numbers in the text that no table shows |
| `between.R` | what a prior expects between the rows of one data set, from draws of it |
| `check.R` | holds the averages against those of the reading, `benchmarks/R/evaluation/noise-prior-reading.R`, which was written before a score was seen |

## The fits

`benchmarks/R/evaluation/results/noise-accuracy-1/full.csv.bz2` has one line per fit, all 59,630, and is a cut of the file that the run wrote (13.9 MB), with 38 of its 81 columns. The whole file is not in the repository; the protocol's commands make it again. Left out or shortened:

- The coverage and width of 90 percent intervals; the bias of f; the noise sd's bias and the forecasts by tenths of the rows, but for the quietest and the noisiest; R-hat and effective draws, of which the share of rows that miss the bar is kept.
- The widths of intervals, the noise sd's bias and the coverage of forecasts in the simulated settings, but for the three priors that the report shows them of.
- The simulation's part of the errors on the real sets.
- Digits: errors have 5 to 7 significant ones left, the log score 5 decimals (7 on the real outcomes), the simulation's part of the errors 3 digits, and seconds 2 decimals or 2 digits.

The report's tables come out the same from either file, number by number. In the reading 26 of 22,686 numbers differ, by one in the last printed digit, and no word does. Two things need the whole file: the bias of f in the report's notes, and the evaluation suite's own report, `run.R report size=noise-accuracy-1/full question=noise-prior`.

The run took 22 hours and 45 minutes with four fits at a time on `dbarts-x86`: 91 core-hours held, of which fits and scores used 87. Its rows name commit ca9c6ecba97b, on a branch that was brought here in fewer commits; the suite's files at the commit that added the protocol are the same.

## Building it again

The scripts need R alone, `between.R` and `check.R` dbarts too, and write beside themselves; what they write is not tracked. From this directory:

    Rscript tables.R
    Rscript figures.R
    Rscript numbers.R
    Rscript between.R
    Rscript check.R
    pdflatex report.tex    # three times
