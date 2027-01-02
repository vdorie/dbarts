# The evaluation suite

One list of problems, one program that runs them and one table of metrics, for
questions about a default, a prior or a sampler change. The metrics and
stopping rules are those of
[docs/plans/README.md, Studies](../../../docs/plans/README.md#metrics-and-stopping-rules);
this folder computes them and does not restate them. The count list and the noise
list have rules of their own besides, under [The count problems](#the-count-problems)
and [The noise problems](#the-noise-problems).

| File | Holds |
|---|---|
| `problems.R` | downloads, generators, the list of problems with each size's repetitions |
| `arms.R` | what is compared, and the functions that call each package |
| `scoring.R` | the metrics and their Monte Carlo errors |
| `protocols.R` | for each question of the full size: its arms, the problems of each, and the readings that count |
| `run.R` | the runner, the results table, the log |
| `report.R` | the reports |
| `analyses.R` | a protocol's own analyses: the spread alone, the extension, the key readings, the differences by size, the plots |
| `counts-problems.R`, `counts-scoring.R`, `counts-report.R` | the list of count problems: its generators, its metrics, its comparisons and their words |
| `counts-real.R`, `counts-real.csv`, `counts-report-real.R` | its real sets: how each is read and prepared, every line judged with its verdict, and their part of the report; [counts-real.md](counts-real.md) has the rule that chose them |
| `noise-problems.R`, `noise-scoring.R`, `noise-report.R` | the list of problems whose noise differs between rows, in the same parts |
| `noise-real.R`, `noise-real.csv` | its real sets: how each is read, and all 47 outcomes judged with their verdicts; [noise-real.md](noise-real.md) has the rule |
| `noise-prior-reading.R`, `test-noise-prior-reading.R` | the tables and figures of one study, of a variance forest's default prior ([its report](../../../docs/design/noise-prior-report/README.md)), and their tests |
| `timing.R` | the seconds and memory of `bart()` by number of trees, apart from the fits |
| `test.R` | metrics, rules, truths, the runner and the reports, against answers known by hand or in closed form; `test-counts.R` and `test-counts-real.R` have those of the count list, `test-noise.R` those of the noise list |
| `overlap.R` | how many of the real sets a held-out list may name, as a count; with `counts`, of those of the count list |
| `sources.csv`, `tabarena.csv` | every download with its address, sha256 and stated license; the real sets |
| `published.csv` | published BART results the suite is checked against |
| `results/`, `log.csv` | one row per fit; one row per question run. A `.csv.bz2` is the cut of a file too large to keep here, for the scripts that name it |

It needs dbarts, bartCause and stan4bart installed, and a Unix-alike, since
each fit is a forked process. The count list needs jsonlite besides, for one real
outcome, and MASS and mgcv for its yardsticks; the noise list needs mgcv for one.

## The two sizes

| | Quick | Full |
|---|---|---|
| For | Is it broken? Is there a large loss? Is it worth a study? | Changing a default or prior; a claim in NEWS or a paper |
| May | stop an idea, or call for the full size | recommend; the maintainer decides |
| May not | change a default, or show that two settings are equal | speak for sizes or outcomes it did not run; be rerun until it agrees |

A question moves from quick to full on a written protocol
([the number of trees](../../../docs/plans/n-trees-study.md) is the first): the
main comparison, the problems, the repetitions, the precision wanted, and what
each outcome would lead to. `protocols.R` holds what the program needs of it, and the full
size runs nothing else. The full size has its own seeds and does not count quick
runs.

`Rscript run.R list` prints the problems, and marks those that are one study's
own and leave with it. Real data are in the full size alone.

## Running it

Downloads and fits go under `DBARTS_EVALUATION_DIR`, or, when it is not set, the
directory `tools::R_user_dir("dbarts-evaluation", "cache")` gives. Nothing
downloaded is copied into the repository; [Licenses](#licenses-of-the-data) has
what each source allows.

    Rscript test.R
    Rscript run.R fetch
    Rscript run.R run size=quick question=<name> arms=default,again,trees200
    Rscript run.R report size=quick question=<name>

The full size, the precision wanted being a half-width: `ratio` of a mean log
ratio, `coverage` of a difference in coverage. The report writes "not resolved"
where an interval is wider. A question keeps the precision of its first run: a
later run need not repeat it, and one that names another is refused unless it
is given `force=<reason>`.

    Rscript run.R run size=full question=<name> arms=default,trees200 \
        ratio=0.03 coverage=0.05 processes=8
    Rscript run.R run size=full question=<name> arms=default.long,trees200.long
    Rscript run.R spread question=<name> hours=<core-hours it may take>
    Rscript run.R run size=full question=<name> arms=default,trees200 \
        extend=<problem>:<sets>,... hours=<the same>
    Rscript run.R fetch real=yes
    Rscript run.R run size=full question=<name> arms=<all with real data> real=yes
    Rscript run.R report size=full question=<name>

- **Nothing is compared before every fit is in.** `report` refuses while one fit
  of the protocol is missing, the real data's among them. A fit that failed is
  in.
- **The real data are run once**, whole, by one command for all their arms, after
  the simulated fits. A second time is refused unless it is given
  `force=<reason>`, which the log keeps.
- `spread` prints the half-widths stated and reached, and no estimate, sign or
  arm. With `hours` it also prints the extension the rule gives: for a problem
  whose half-width on the error is above `ratio`, the data sets that would reach
  it, at most twice the usual count, as long as the hours last. It waits until
  both arms have finished every simulated problem.
- Fix the hours before reading the spread. `extend` takes the whole line that
  `spread` printed, with its `hours`, and nothing else. It is allowed once, for
  the main two arms, before the real data. The log and the report show both.
- The report ends with how many comparisons it printed, every arm's with its
  reference's, and how many of their intervals exclude zero; beside it the same
  of the readings the recommendation rests on.
- A run stops before any fit when a package that a fit goes through is missing.
- `dry=yes` prints the problems, data sets, seeds and fits a run would do.
- A long arm runs each length, 1, 2, 4, 8 and 16 times the shipped one, as fits of
  their own, on the first 10 data sets of its problems.
- An arm is refused on a problem it is not for: `chains10` and `chains25` have 2.5
  times the shipped chains of `bart()` and of `bartc()`, to take about the time of
  200 trees.
- A fit is one problem, repetition and arm. One that is in the results table or
  under `fits/` is not run again, so a stopped run is resumed by the same
  command, and a later arm is compared without rerunning the others. A failed
  fit (an error, a process that ended, a score that is not finite) is a row and is
  not run again. The report counts them by arm, and flags a comparison where
  either arm failed on more than 5 percent of a problem's data sets.
- The report counts the fits that warned. Look at one of them: a setting that
  does not reach the fit is dropped with a warning. The grouped problem's fits
  always warn, its published formula having treatment in both parts.
- `block=2` is the same problems on new seeds, for a new question that should
  not reuse the old data. The real sets have no blocks.
- Rows in `results/` hold the metrics, the versions, the builds and the commit.
  Each scored row's posterior mean and interval ends (95 and 90 percent) are in
  `fits/`, outside git; attach them to a release when a study is published.
- Arms run by different builds of dbarts, bartCause or stan4bart are compared
  under a warning. Rows of an old build are reused like any other: to run the
  default anew, drop its rows from `results/` and use an empty directory. The
  same after a change to a problem. The same command is then taken for the first
  one resumed and adds no line to `log.csv`: add one by hand, with the commit.
- Commit `log.csv` and `results/` after each run, quick ones included. Of a file too
  large to keep here commit a cut and say what it lacks, as of
  `noise-accuracy-1/full.csv.gz`; `report` needs the whole one.
- Seconds are of processor time on one thread. Compare them within one run on
  one machine only.

## The count problems

`counts-accuracy-1` is a list of its own, for one purpose: choosing among versions
of the count model by how well they estimate and forecast at the shipped run
length. How well the sampler mixes, and speed, are not questions for it. f is the
log of the expected count at exposure 1; (0.2, 0.3) is an average count of 0.2
with a shape of 0.3, the variance being m + m^2 / shape.

| Problem | What it is | Data sets, full |
|---|---|---|
| `grid-*`, 9 settings | Friedman's function, 1,000 rows, 10 predictors; averages 0.2, 8, 100 by shapes 0.3, 2, 20 | 100 each |
| `few-*`, 3 settings | the same with 200 rows, at (0.2, 0.3), (8, 2), (100, 20) | 100 each |
| `poisson` | the same, average 100, Poisson counts | 100 |
| `wide` | the same at (8, 2), 100 predictors | 100 |
| `motor` | 10,000 rows of Wuethrich and Buser's made-up car policies, claims drawn anew (Gatti 2026) | 100 |
| `visits` | hospital visits with a ZIP code's population as exposure (Englert 2024), without its effect of place; average about 50, from 40 to 60 by set | 100 |
| `scatter`, `zeros` | the shape differs by row; with extra zeros too (Klein 2015) | 100 each |
| `contest-*`, 3 shapes | the 2016 contest's predictors, treatment and surfaces with counts for an outcome | 77 each |
| `rates` | an effect on a rate (Yadlowsky 2021, setting 1) | 200 |

In `contest` the step from the contest's responses to log counts and its limit of
3 standard deviations are ours, and every report says so.

**The real sets.** 95 outcomes from 73 sources, chosen by a written rule
([counts-real.md](counts-real.md)) before any was fitted here for this list, show
whether forecasts agree with the simulated part. An outcome has 30 random splits
below 2,500 rows and 10 above, four fifths to train; rows of one unit stay on one
side (Roberts 2017); at most 10,000 rows train and 2,500 test, the same for every
version. The one measure is the log score of the test rows, averaged over splits
and then over the outcomes that share rows, which are one source (ours; Erickson
2025, B.1, keeps one of them). The mean over the 54 sources of 500 training rows
or more leads. Erickson leaves out smaller ones; to give them a mean of their own
is ours. Nothing is pooled with the simulated part.

**Its rules.** They hold for every study that chooses among versions of the count
model by estimates or forecasts, whatever it is called, and with them those of
docs/plans/README.md that they do not replace. A change to them is reviewed as a
change to that file is.

- **Comparisons.** In each of the 22 settings the error of f, its coverage and the
  log score of new counts; in the four with a treatment also the average rate
  ratio's error and coverage; and the mean over the nine settings of the grid of
  the log ratio of errors of f, which is the only mean over settings. That is 75 a
  pair. A protocol names pairs and leaves out no comparison.
- **Intervals** are held together (Bonferroni) in three families, each at 95
  percent over all pairs: those 75; the mean over the larger real sources; the
  single real outcomes. So where nothing differs, up to about 15 percent of studies
  still have a wrong word somewhere. Correcting over pairs follows Demsar (2006,
  3.2.2). Over measures and settings it is ours, and makes an interval about 1.8
  times as wide as a plain one.
- **Words.** Say which version did better or worse, on which measure, in which
  setting, by how much, with the interval (Siepe 2024). No word is given to a study
  or a version as a whole (ours). The two words are for an interval that leaves out
  zero. One that holds zero is "no difference detected", with what it allows; one
  without a bound, "not resolved". Every setting is shown, and one that did worse
  stands in the same paragraph as the mean.
- **Coverage.** The coverage farther from 95, on either side, did worse. The word
  is given only where two intervals leave out zero: that of the difference, and
  that of the mean over sets of own + other - 190, the two distances from 95 added
  with their signs (ours). Where only the first does, "coverage differs, not told
  which is farther from 95". Both coverages are given. Small faults are seldom
  told, and those of the rate ratio, one yes or no a set, hardly ever: in made-up
  studies 85 against 95 was "worse" in 1 setting of 20.
- **Real outcomes.** The words come only from the mean over the larger sources and
  from single outcomes (ours). Beside that mean stand the signed ranks, the
  interval from resampling the sources, the mean without the files whose rows
  depend on the count and the mean of the smaller sources; each that would have
  earned another word is named, and so is every outcome that did better or worse
  (losses: Murray 2017, 5.1).
- **Failed fits.** A fit fails by an error, a process that ended, a score that is
  not finite or a forecast that gives a count a probability of 0. It is not run
  again. But for the last kind, it gets the scores of a constant rate, a negative
  binomial with one mean and one shape (Gijsbers 2024, 5.1.3). That may make a
  version worse, never better (ours; in `rates`, where the true effect is close to
  none, a constant rate scores well): a word in favor of a version that failed there
  is given only if the comparison where both finished has it too. Where the two
  differ in their word the text says so.
- **A probability of 0** has a log score of minus infinity, and the constant rate's
  would improve it. Such a fit keeps its own scores, that count's log score being
  set to -708, about the log of the smallest number a computer holds in full, or to
  the lowest of the fit's others if that is less (ours). The text says in how many
  data sets each version did this. Kowal and Canale (2020, 5) leave such counts
  out, and note that the model is then worse than it looks.
- **Versions.** Any number, named before the first full fit. Each is compared with
  the default, and with each other only if the study is also to choose among them
  (Demsar 2006, 3.2.2). The report gives the number tried on the list, quick runs
  included. A question left open is not run again; the page of a later study of the
  same version names the earlier one.
- **Run length** is the shipped one for every fit. R-hat and effective draws
  (Vehtari 2021) are a caution and no pass mark. The tables give the share that
  misses the advice for the shape, f at the new rows and each average effect; the
  text, for the first two and the rate ratio. Do not write that a longer run would
  help (Tan 2024, L.3). A quantity that never moves misses. One that a version
  holds fixed by its definition is named in its arm (`fixed = "shape"`) before any
  fit, printed as fixed and not counted.
- **Numbers of data sets.** None is added to a study (ours). Between studies they
  change by Morris's formula (2019, 5.3); the spreads for it are the tables' Monte
  Carlo errors times the root of the number of sets. The contest has 77 a setting,
  one for each of its surfaces, an exception to the least numbers asked elsewhere,
  100 and 200 (ours). Its spread is that over surfaces, which can only be too wide.

The list has three sizes, each with its own seeds:

    Rscript run.R run size=counts-accuracy-1/quick question=<name> \
        arms=default,again,<candidate>
    Rscript run.R run size=counts-accuracy-1/timing question=<name>
    Rscript run.R run size=counts-accuracy-1/full question=<name> processes=8
    Rscript run.R report size=<the same> question=<name>

- **Quick**: `few-0.2-0.3`, `grid-8-2`, `grid-100-20` and every third surface of the
  contest, 25 data sets each. It may stop an idea, no more.
- **Timing**: one default fit of each setting and real outcome. Its report prints
  seconds and hours, of the real outcomes by training rows, and no score.
- **Full**: runs what the question's protocol names and nothing else, and starts
  only when the protocol is committed. The simulated fits start first, then the
  real sets.
- `problems=real` and `problems=simulated` stand for all of a part. The files of
  the real sets are about 650 MB: `Rscript run.R fetch real=yes` gets them.
- `fetch` goes on past a file that is not the suite's copy and lists all of those
  at the end. Where such a file has changed at its address, `run` leaves its
  outcomes out and names them, and `report` gives the rest under a heading that
  says which are missing and why. Any other missing fit stops the report, which
  names the problem.
- Every split is drawn before the first fit. One whose training counts are all 0
  stops the run, which then leaves no trace.
- Each question has new seeds: its block is its number among those of the size
  in `log.csv`, so commit the log. There is no `block`, `ratio`, `coverage`,
  `extend` or `hours` to give. The same command resumes a run that stopped.
- `report` refuses while a fit is missing.
- A list that changes takes the next number, and a problem that changes another
  name.

**What anyone else can rerun.** The whole simulated part, and 81 of the 95 real
outcomes, whose files are at fixed addresses. The other 14, from 10 sources, all
with 500 training rows or more, come from files that their publishers replace;
OpenAlex never gives the same one twice. They need the suite's copies of 2026-12-28.
[counts-real.md](counts-real.md#where-the-files-are-kept) has the list; the
copies are not published. Without them a full study has 81 real outcomes from 63
sources and says so.

Only versions with a negative binomial's shape can be scored: the log score, the
coverage of new counts and the true scores are worked out from the mean and the
shape of each draw. A version with another distribution of counts would be read as
failed.

**What it costs.** Processor hours of one version at the full size, from one default
fit of each setting and of each real outcome:

| | `dbarts-x86`, fitting | scoring | `dbarts-bench`, fitting | scoring |
|---|---|---|---|---|
| Simulated, 2,231 fits | 4.3 | 2.2 | 5.9 | 3.3 |
| Real, 1,950 fits | 24.3 | 1.1 | 34.5 | 1.9 |

The real sets were timed before some of their predictors were taken out. On
`dbarts-bench` 17 are whole fits, the others reckoned from `dbarts-x86` by runs of a
tenth of the length on both. Scoring a simulated fit takes
3.5 seconds on `dbarts-x86` and 5.3 on `dbarts-bench`. There a simulated fit takes 1
to 4 seconds for 500 rows at averages up to 8, 5 at (8, 20), 6 to 14 at an average of
100 and 29 for `poisson`; `motor`'s 10,000 rows take 14 in all. A quick study of one
candidate is about 1.2 hours. The real outcomes differ more, since time grows with
the counts: half of their hours are in 3 of the 95, and one fit can take 45 minutes.
At most 5,000 rows to train saves about 8 of the 25 hours on `dbarts-x86`.

**A protocol.** Candidates are arms in `arms.R`, `kinds = "counts"` if they are for
counts alone. After a quick run, write one page in docs/plans and an entry in
`protocols.R`, and commit both before the first full fit. The page says, in this
order:

1. the candidates, and what each changes;
2. the pairs;
3. the hours expected, from a `timing` run;
4. any cut for the cost: the real sets' training rows to 5,000 first, then `motor`
   to 5,000, and nothing else;
5. what would be recommended if a candidate did better, worse, better in some
   settings and worse in others, or if no difference is detected; with several
   candidates, also which of those that did better.

The entry says the same to the program:

    `<question>` = countProtocol(
      c("<arm>", "<arm>"),
      hours = 70,
      would = c(better = "...", worse = "...", mixed = "...", none = "...",
        several = "..."),
      page = "docs/plans/<page>.md"
    )

`yardsticks = TRUE` adds the constant rate, a linear negative binomial (MASS) and
an additive one (mgcv), once a release. They are shown and never compared. They
forecast from their estimates, with normal intervals from the standard errors
(delta method for effects). Where a class has no claims in `motor` the linear
model has no finite estimate, and its error of f depends on where the fitting
stopped.

## The noise problems

`noise-accuracy-1` is a list of its own, for one purpose: choosing among versions of
the model y = f(x) + s(x) e, whose noise sd s differs between rows, by how well they
estimate f and s and forecast at the shipped run length. Mixing and speed are not
questions for it, nor are survival outcomes. It runs as the count list does, and its
rules are those of [the count problems](#the-count-problems) but where this section
says otherwise.

F is Friedman's function, 0 to 30, and F* = F / 10 - 1.5. "Share" is the part of the
variance of y that f makes; "loss", what the best constant sd loses in log score.

| Problem | Rows, predictors | f | s | Share, loss |
|---|---|---|---|---|
| `flat-strong` | 500, 10 | F | 1 | .96, 0 |
| `flat-weak`, `flat-200` | 500; 200, 15 | F* | 1 | .19, 0 |
| `nothing` | 500, 15 | 0 | 1 | 0, 0 |
| `both`, `both-200`, `both-5000` | 500; 200; 5,000, 15 | F* | exp F* of five other predictors | .14, .23 |
| `both-wide` | 500, 60 | the same | the same | .14, .23 |
| `mild` | 500, 15 | the same | the root of that | .18, .06 |
| `tied` | 500, 15 | F | exp F* of the same five | .94, .23 |
| `linked` | 1,000, 10, correlated | 2 exp(-abs(x1) - abs(x2)) + x1 x2 | variance 1/2 + abs(f) / (2 E abs(f)) | .50, .025 |
| `falling` | 1,000, 10 | g(x1) g(x2), g(x) = 2 / (1 + exp(-12 (x - .5))) | the root of -log x1 | .64, .29 |
| `steps` | 250, 7 | 1 if x1 > .5 | 1, or 2 if x2 > .5 | .09, .11 |
| `one` | 500, 1 | 4 x^2 | .2 exp(2x) | .73, .30 |

From Hothorn and Zeileis (2021, 7: `flat-weak`, `nothing`, `both`, `both-wide`,
`steps`), Alakus (2022, 3.1: the sizes 200 and 5,000), Zhang (2020, 5: `linked`), Lei
and Candes (2021, 3.6: `falling`) and Pratola (2020, 4.1: `one`). `tied`, `mild` and
`flat-200` are ours, as is the choice of the 14. A full study has 100 data sets of
each and 200 of `flat-strong`, all with 1,000 new rows.

**The real sets** are 13 outcomes of two published collections, chosen by a written rule
([noise-real.md](noise-real.md)): 30 splits below 2,500 rows and 10 above, at most 5,000
rows to train and 2,500 to test. They say whether forecasts agree with the simulated
part, nothing of f or s, and are never pooled with it.

**What is measured.** A draw gives f_d and s_d of a new row, and the forecast G is the
average over draws of the normal distributions with that mean and sd.

- Simulated: the error of f (RMSE of the mean of f_d) and its coverage; the same of
  log s; and the log score, the log of G's density at one new y less that of the true
  one, y being the same for all versions. The two errors are compared by log ratio, the
  rest by difference.
- Real: the log score is the log of the chance G gives to the recorded value and half
  its unit to either side, or beyond its ceiling or floor.
- Beside: G's interval, from its 2.5 to its 97.5 percent point, solved for and not
  drawn, with the exact chance that it holds a new y, overall and by tenths of the true
  s; widths; the bias of f, and that of log s by the same tenths. On real sets the RMSE
  of y, the CRPS over the training sd, and the interval's coverage and width, by tenths of
  the forecast's sd too.
- Each fit's row holds the part of its squared error of f and of log s that comes from
  the length of the run (`f.chain.var`, `sd.chain.var`): the variance of the chains'
  means over their number, averaged over the new rows. The squared error less that is,
  on average, what endlessly many chains of the shipped length would leave. An error that
  all chains share stays in.

**Where its rules differ.**

- **Comparisons.** The five measures in each of the 14 settings, and the means of the
  error of f, the error of log s and the log score over two families of like settings,
  the four flat ones and the four called `both`: 76 a pair, held together. There is no
  mean over all settings, and none of coverage. Where the noise is constant a large ratio
  can be two small errors: read the log score beside it.
- **Chains.** R-hat and effective draws of f and of log s are read at no more than 250 of the
  new rows, drawn by the data set's own seed and so the same for every version. All else is
  of every new row.
- **Real outcomes.** The mean difference in log score over all 13 leads, the signed
  ranks beside it; the 13 single outcomes are a family of their own.
- **A failed fit** is scored as one normal: the training mean and sd for f and s, with
  their usual t and chi-squared intervals. The guard is the count list's: a word in favor
  of a version that failed is given only if the comparison where both finished has it too.
- **The size of a difference.** No published size matters, so there is no pass mark. The
  report says what a difference in log score is worth, and how many more rows a lower
  error is worth, from the default's own errors at 200, 500 and 5,000 rows.
- **Numbers of data sets.** Before the first full study the pilot is run once, the
  default against itself on another seed. It prints how wide a study's intervals would
  be, and no score. A setting where 100 data sets would leave a half-width over .01 in
  the log score or 5 percent in an error is named in `moreSets` in `noise-problems.R`,
  and gets 200; commit that before the first full study, since it sets the data sets of
  each question. The pilot of 2026-12-30 named `flat-strong`, whose half-width in the error
  of log s would have been 5.1 percent; the next widest was 1.9. The pilot shows only the sampler's own chance, a floor, so it never
  lowers a number.

Its four sizes, each with its own seeds:

    Rscript run.R run size=noise-accuracy-1/pilot question=<name>
    Rscript run.R run size=noise-accuracy-1/quick question=<name> \
        arms=default,again,<candidate>
    Rscript run.R run size=noise-accuracy-1/timing question=<name>
    Rscript run.R run size=noise-accuracy-1/full question=<name> processes=4
    Rscript run.R report size=<the same> question=<name>

Quick is `flat-weak`, `both`, `tied` and `falling`, 25 data sets each. A question goes:
an arm (below), quick and its report, the page and the entry, a commit of all three, the
full size and its report.

- The simulated settings need no download, and a full run fetches the files it lacks.
- `dry=yes` prints what a run would do. `reps=1:2` and `problems=both,tied` run a part, to
  see that a version works. `report` waits for all of a size.
- A run says how many fits it has at its start and how many failed at its end, nothing
  between, and puts its fits in `results/` at its end. Of one that was stopped, `report`
  counts every fit as missing until the same command is given again and ends.

**A version** is an arm in `arms.R`, `kinds = "noise"`, whose `args` are any arguments of
`bart()`. What the call must read unevaluated, a forest or a prior, goes in `quote()`:

    `few-noise-trees` = arm(
      args = list(variance = quote(varianceForest(n.trees = 10L))),
      kinds = "noise"
    ),
    `looser` = arm(
      args = list(
        k = quote(chi(3, 1)),
        formula = quote(outcome. ~ forest(., n.perturb.cuts = 5L))
      ),
      kinds = "noise"
    )

Without a `variance` it is `TRUE`, the shipped forest, and `variance = FALSE` is one sd
for every row. The outcome is called `outcome.`. A version of another build has
`library =`.

**Its protocol** is written and committed as the count list's is, with
`noiseProtocol()`:

    `<question>` = noiseProtocol(
      c("<arm>", "<arm>"),
      hours = 10,
      would = c(better = "...", worse = "...", mixed = "...", none = "...",
        several = "..."),
      page = "docs/plans/<page>.md"
    )

`cut` is `"real"`, the real sets' training rows to 2,500, or `c("real", "both-5000")`,
that one's to 2,500 as well, and nothing else. `yardsticks = TRUE` adds, once a release,
one normal, BART with one sd, an additive model of f and of log s (mgcv; not on the
superconductors, below) and, on the simulated settings, the truth. They are shown and
never compared.

**What it costs.** Processor hours of one version at the full size on `dbarts-x86`, from
one default fit of each setting and real set (one thread, 4 chains):

| | Fitting | Scoring |
|---|---|---|
| Simulated, 1,500 fits | 0.7 | 1.1 |
| Real, 210 fits | 0.2 | 0.5 |

So a study of one candidate is about 5 hours, 1.2 on four cores; the pilot 0.8, and a quick
study 0.1 a version. With four fits at a time each takes about a tenth longer. A default fit takes 1.1 seconds at 500 rows, 1.8 at 1,000 and 7.5 to
8 at 5,000, and as long on a real set of so many rows. Scoring takes 2 to 3 seconds in
a simulated setting and 15 to 20 for 2,500 test rows, there mostly the CRPS and the ends of
the intervals. So the two cuts save little while a fit is this fast.
Of the yardsticks only the additive model takes longer than a default fit: up to 14
seconds in a simulated setting and 70 on a real set, 1.4 hours in all. It is not run
on the superconductors, whose 81 predictors take it 35 minutes a split, 5.8 hours for
the ten.
The files of the 13 real sets are 91 MB: `Rscript run.R fetch real=yes` gets them with
those of the other parts.

## Licenses of the data

No copy of a downloaded data set is in the repository: `run.R fetch` gets each
from the address in `sources.csv` and checks its sha256. The license is what the
place it is fetched from states (read 2026-12-26), and is not checked against the
original's. The other problems are generated and have no data of anyone's.

Read this before keeping a copy. `ihdp`, `motor`, `englert2024` and the four sets
marked "Public" name no license, so nothing stated allows one. `miami_housing` allows no commercial use,
and it and `hazelnut-spread-contaminant-detection` ask that what is made from them
carry the same license. The real sets of the count list and of the noise list that no
other part uses are at the end of the table.
Most name no license for the data themselves: a package's is the package's.

Three of the older sets from TabArena are not, or not surely, measured outcomes: the
charges of `healthcare_insurance_expenses` are made up, the outcome of
`physiochemical_protein` is calculated by a program, and the places that the times of
`Food_Delivery_Time` are predicted from are made up. A result on them says less of
real data than one on the others.

| Set | Source | License as stated there | Kept or fetched |
|---|---|---|---|
| `acic2016`: predictors and settings of the 2016 contest | The R package `aciccomp2016` (github.com/vdorie/aciccomp, `2016/`); the predictors are from the Collaborative Perinatal Project | GPL (>= 2), of the package; none is stated for the predictors themselves | Fetched |
| `ihdp`: the infant health study's children | github.com/vdorie/stan4bart, `ihdp/sim.data.gz` | None stated for the file; the package there is GPL (>= 3) | Fetched |
| `motor`: 500,000 made-up car policies | Wuethrich and Buser, people.math.ethz.ch/~wueth/Lecture/MTPL_data.csv | None stated | Fetched |
| `englert2024`: populations of 128 ZIP codes and a correlation matrix | github.com/jacobenglert/softbart-mixtures-paper, `sim-study/Params` | None stated | Fetched |
| `blood-transfusion-service-center` | OpenML 46913; from <https://doi.org/10.24432/C5GS39> | CC BY 4.0 | Fetched |
| `diabetes` | OpenML 46921; the original at UCI is lost, OpenML 37 and Kaggle have copies | CC0: Public Domain | Fetched |
| `credit-g` | OpenML 46918; from <https://doi.org/10.24432/C5NC77> | CC BY 4.0 | Fetched |
| `qsar-biodeg` | OpenML 46952; from <https://doi.org/10.24432/C5H60M> | CC BY 4.0 | Fetched |
| `Fitness_Club` | OpenML 46927; from <https://www.kaggle.com/datasets/ddosad/datacamps-data-science-associate-certification> | Public Domain | Fetched |
| `Is-this-a-good-customer` | OpenML 46938; from <https://www.kaggle.com/datasets/podsyp/is-this-a-good-customer> | CC0: Public Domain | Fetched |
| `Marketing_Campaign` | OpenML 46940; from <https://www.kaggle.com/datasets/rodsaldanha/arketing-campaign> | "Public", which names no license | Fetched |
| `hazelnut-spread-contaminant-detection` | OpenML 46930; from <https://www.openml.org/search?type=data&status=active&id=45538> | CC BY-SA | Fetched |
| `seismic-bumps` | OpenML 46956; from <https://doi.org/10.24432/C5W902> | CC BY 4.0 | Fetched |
| `churn` | OpenML 46915; the original is lost, PMLB and OpenML 40701 have copies | MIT License | Fetched |
| `polish_companies_bankruptcy` | OpenML 46950; from <https://doi.org/10.24432/C5F600> | CC BY 4.0 | Fetched |
| `taiwanese_bankruptcy_prediction` | OpenML 46962; from <https://doi.org/10.24432/C5004D> | CC BY 4.0 | Fetched |
| `NATICUSdroid` | OpenML 46969; from <https://doi.org/10.24432/C5FS64> | CC BY 4.0 | Fetched |
| `coil2000_insurance_policies` | OpenML 46916; from <https://doi.org/10.24432/C5630S> | CC BY 4.0 | Fetched |
| `Bank_Customer_Churn` | OpenML 46911; from <https://www.kaggle.com/datasets/gauravtopre/bank-customer-churn-dataset> | "Public", which names no license | Fetched |
| `heloc` | OpenML 46932; from <https://www.kaggle.com/datasets/averkiyoliabev/home-equity-line-of-creditheloc> | "Public", which names no license | Fetched |
| `jm1` | OpenML 46979; from <https://www.openml.org/d/1053> | Public Domain | Fetched |
| `E-CommereShippingData` | OpenML 46924; from <https://www.kaggle.com/datasets/prachi13/customer-analytics> | Public Domain | Fetched |
| `online_shoppers_intention` | OpenML 46947; from <https://doi.org/10.24432/C5F88Q> | CC BY 4.0 | Fetched |
| `in_vehicle_coupon_recommendation` | OpenML 46937; from <https://doi.org/10.24432/C5GS4P> | CC BY 4.0 | Fetched |
| `HR_Analytics_Job_Change_of_Data_Scientists` | OpenML 46935; from <https://www.kaggle.com/datasets/arashnic/hr-analytics-job-change-of-data-scientists> | CC0: Public Domain | Fetched |
| `QSAR_fish_toxicity` | OpenML 46954; from <https://doi.org/10.24432/C5JG7B> | CC BY 4.0 | Fetched |
| `concrete_compressive_strength` | OpenML 46917; from <https://doi.org/10.24432/C5PK67> | CC BY 4.0 | Fetched |
| `healthcare_insurance_expenses` | OpenML 46931; from <https://www.kaggle.com/datasets/arunjangir245/healthcare-insurance-expenses/> | Database Contents License (DbCL) v1.0 | Fetched |
| `airfoil_self_noise` | OpenML 46904; from <https://doi.org/10.24432/C5VW2C> | CC BY 4.0 | Fetched |
| `Another-Dataset-on-used-Fiat-500` | OpenML 46907; from <https://www.kaggle.com/datasets/paolocons/another-fiat-500-dataset-1538-rows> | CC0: Public Domain | Fetched |
| `wine_quality` | OpenML 46964; from <https://doi.org/10.24432/C56S3T> | CC BY 4.0 | Fetched |
| `miami_housing` | OpenML 46942; from <https://www.openml.org/search?type=data&id=43093&sort=runs&status=active> | CC BY-NC-SA | Fetched |
| `houses` | OpenML 46934; from <https://lib.stat.cmu.edu/datasets/> | "Public", which names no license | Fetched |
| `superconductivity` | OpenML 46961; from <https://doi.org/10.24432/C53P47> | CC BY 4.0 | Fetched |
| `Food_Delivery_Time` | OpenML 46928; from <https://www.kaggle.com/datasets/rajatkumar30/food-delivery-time> | Database Contents License (DbCL) v1.0 | Fetched |
| `physiochemical_protein` | OpenML 46949; from <https://doi.org/10.24432/C5QW3H> | CC BY 4.0 | Fetched |
| `diamonds` | OpenML 46923; from <https://github.com/tidyverse/ggplot2/blob/main/data-raw/diamonds.csv> | MIT License | Fetched |
| `rdatasets`: 48 tables of R packages | github.com/vincentarelbundock/Rdatasets, one commit | Those of the packages, file by file in `sources.csv` | Fetched |
| `cran`: 8 tables of R packages | github.com/cran, one commit a package | Those of the packages, in `sources.csv` | Fetched |
| `casdatasets`: 3 insurance files | github.com/dutangc/CASdatasets | GPL (>= 2), of the package | Fetched |
| `tidytuesday`: board games, expeditions, hotels | github.com/rfordatascience/tidytuesday | None stated for the files | Fetched |
| `openml-41021`: baseball seasons | OpenML 41021 | "Public", which names no license | Fetched |
| `uci`: communities, posts, diabetes, news, students | archive.ics.uci.edu, sets 211, 368, 296, 332, 320 | CC BY 4.0 | Fetched |
| `geoda`: homicides by county | geodacenter.github.io/data-and-lab | None stated | Fetched |
| `cms`: dialysis, infections, readmissions, nursing homes, hospitals | data.cms.gov | US government work | Fetched |
| `meps`: the 2022 medical expenditure panel | meps.ahrq.gov, HC-243 | US government work; its terms allow statistics only and forbid finding out who a person is | Fetched |
| `countyhealth`: 2024 | countyhealthrankings.org | None found | Fetched |
| `collisions`: Great Britain, 2023 | data.dft.gov.uk | Open Government Licence 3.0 | Fetched |
| `nyc-bicycles`: counters | data.cityofnewyork.us, `uczf-rk3c`, `smn3-rzf9` | None stated | Fetched |
| `nys-inspections`: food places | health.data.ny.gov, `cnih-y5dw` | None stated | Fetched |
| `airbnb`: Chicago | insideairbnb.com | CC BY 4.0 | Fetched |
| `openalex`: 1,000 articles of 2018, a sample we drew | api.openalex.org | CC0 | Fetched |
| `openml-44974`: `video_transcoding` | OpenML 44974; from the UCI repository | CC BY 4.0 | Fetched |
| `openml-44984`: `cps88wages` | OpenML 44984 | "Public", which names no license | Fetched |
| `openml-44989`: `kings_county` | OpenML 44989; from <https://www.kaggle.com/datasets/harlfoxem/housesalesprediction> | CC0: Public Domain | Fetched |
| `openml-44990`: `brazilian_houses` | OpenML 44990; from <https://www.kaggle.com/datasets/rubenssjr/brasilian-houses-to-rent> | CC0: Public Domain | Fetched |
| `openml-45402`: `space_ga` | OpenML 45402, from 507 | "Public", which names no license | Fetched |

## Seeds

A seed is a hash of the problem, the size and the repetition, and never of an
arm, so every arm sees the same data and an arm can be added later. The random
number generator's version is set at every draw. An arm may ask for a second
stream of the sampler's seed (`stream = 2`): `again` is the default run a second
time on the same data, and shows how large a difference chance makes. The
report refuses arms whose data checksums differ. The yes/no contest problems
also have outcome surfaces of their own in each size. The contest's data sets are
number 1 of each setting in the published check and numbers 2 to 4 at the full
size.

## The intervals at few data sets

- The ratio of two arms' average-effect errors has Fieller's interval. On paired
  normal errors it covered .96 to .99 at 5 and 10 data sets, .95 to .96 at 25 and
  .95 at 100; on heavier-tailed ones, .96 to 1.00. It can have no upper end at few
  data sets, and the report then says "not resolved: no bound". Resampling the
  data sets covered .81, .88, .92 and .94.
- The interval across real data sets is the t interval of their means. The one from
  resampling them stands beside: on normal values it covered .85 at 5 sets, .89 at
  10 and .96 at 32.
- The contest's 77 settings count equally, and its variances are those within
  settings, from three data sets each.
- A share of data sets has Wilson's interval. "All alike" stands where the data
  sets agree and no error can be given.

## Adding a problem

Write `make(seed, rep)` in `problems.R`, returning what the head of that file
lists for its kind, and add it to `problems` with its repetitions in each size.
Draw inside `withSeed(seed, ...)`. A download needs a row in `sources.csv`. A new
kind also needs its readings in `report.R`. The list stays fixed until a major
release; until then a study may add a problem of its own with `ownProblem()`, which
marks it wherever problems are listed.

## Adding an arm

Add an entry to `arms` in `arms.R`: arguments of `bart()`, which reach
`bartc()` and `stan4bart(bart_args = )` as well. For another build, name its
library; its fits run in an R session of their own:

    candidate = arm(library = "/path/to/lib", args = list(n.trees = 100L))

Another package needs a function that returns draws as `[chain, draw,
quantity]` arrays. `BART` and `stochtree` have theirs, for predictions only;
they are run at their defaults once per major release and are not needed
otherwise.

At the full size an arm also needs a line in the question's protocol.

## Clean timings

    Rscript timing.R run [sizes=500,1000] [arms=...] [rounds=5] [dry=yes]
    Rscript timing.R report

Friedman's function at 500, 1,000, 10,000 and 100,000 rows; each number of trees,
and 75 trees with 10 chains; one thread and the default number; `bart()` as
shipped with its trees kept. Each fit is an R process of its own, in a new order
each round, after a small fit that is not timed. The report gives the median and range of the fit's seconds, those of
predicting 10,000 new rows, and the peak memory, which is read on Linux alone.
It does not start, or go on, while a run of the suite is live on the machine, nor
under a power-saving profile. At 100,000 rows the shipped 4 chains peaked
at 3.6 GB and 10 chains at 8.9 with as few as 5 trees, and 4 chains of 200 trees
at 4.4: run those on a machine that has it.

## The check against published numbers

    Rscript run.R run size=published question=published reps=1:100 \
        problems=chipman arms=chipman
    Rscript run.R report size=published question=published

`published.csv` names the problem and arm behind each number and what a
difference was found to come from: the paper, a setting of ours, or open. The
report gives ours beside theirs with both errors. Two errors apart is
agreement, which 29 of the 100 readings meet (2026-12-22, and 2026-12-26 for He
and Hahn at their script's settings: 100 repetitions for Chipman and for He and
Hahn, 200 for each of Hahn's eight designs, the contest's 7,700 sets); 30 are
within two errors, one of them by accident. The
errors are Monte Carlo errors alone and take no account of the digits a paper
prints. No fit failed or warned. Where the table names a cause, a run showed it
unless it says likely. The suite does not reproduce these papers as a whole.

| Published | Ours | Reading |
|---|---|---|
| 2016 contest: coverage .81 and .82 | .814 (.004) | Agrees. Both are percentile intervals from one chain. The contest's own stored intervals cover .81 on the same sets. The normal interval, which the suite reports elsewhere, covers .857 (.004) |
| The same: length .040, error of individual effects .36 | .0389 (.0002), .350 (.002) | Open: 3 percent lower. Ours is the normal interval's length; the percentile one's was 1 percent shorter still on 77 sets. The contest's BART saw factors as indicators, and its effects are scored against y1 - y0, in sds of y |
| He and Hahn 2023, Table 4: RMSE 1.27 and 2.08; coverage .74 and .73; width 2.89 and 4.62 | 1.25 (.009), 2.02 (.008); .92, .92; 4.20, 7.05 | Mostly our settings: 200 trees, and normal predictors as the paper has them (`trig10k`, `index10k`). The RMSE of 1.25 is near 1.27 by accident. The authors' script of January 2020 (XBART repository, `tests/test_BART_init.R` at 7c72084) has 30 trees of the `BART` package and predictors uniform on -2 to 2: the next row |
| The same, at the settings of that script (`trig10kUniform`, `index10kUniform`, arm `heHahn30`) | 1.22 (.006), 2.07 (.009); .775 (.003), .747 (.003); 3.05 (.014), 4.80 (.023) | The RMSE of 2.07 agrees. The other five are open: nearer than at our settings but for the RMSE of 1.22, and 3.6 to 8 errors off |
| Chipman 2010, Table 4: RMSE .89, .94 | 1.73, 1.80 at new rows; .87, .92 at the training rows | The paper's gap: the text says new rows. Random forests too have the table's 1.25 at the training rows (1.23) and not at new ones (2.70); the `BART` package has 1.77 at new rows |
| Hahn 2020, Tables 2 and 3, eight designs, 80 readings | 25 within two errors | Average effect's RMSE 7 of 16, its coverage 7, its length 2; individual effects' RMSE 4, coverage 5. See below |

Hahn's designs, theirs and then ours (200 sets; the error of ours is .01 to .03 for
the average effect's RMSE and .02 to .03 for its coverage). The last column has
the same three readings with a propensity score among the predictors:

| Design, rows | Average effect's RMSE | Its coverage | Individual effects' RMSE | The same with the score |
|---|---|---|---|---|
| Linear, constant effect, 250 | .34, .37 | .73, .81 | .54, .52 | .22, .30; .94, .93; .44, .45 |
| Linear, constant, 500 | .27, .24 | .61, .86 | .42, .41 | .18, .19; .86, .95; .35, .37 |
| Linear, varying, 250 | .45, .39 | .65, .74 | 1.36, .95 | .31, .29; .90, .91; 1.30, .97 |
| Linear, varying, 500 | .25, .20 | .76, .86 | .88, .62 | .16, .16; .90, .95; .86, .64 |
| Nonlinear, constant, 250 | .84, .43 | .43, .95 | 1.20, .73 | .54, .47; .78, .95; 1.00, .75 |
| Nonlinear, constant, 500 | .31, .32 | .79, .90 | .63, .59 | .24, .32; .91, .94; .62, .61 |
| Nonlinear, varying, 250 | .84, .47 | .43, .85 | 1.8, 1.18 | .56, .44; .81, .95; 1.7, 1.24 |
| Nonlinear, varying, 500 | .33, .30 | .76, .89 | 1.1, .87 | .26, .32; .89, .95; 1.1, .94 |

- **What the paper leaves out.** It prints no noise sd, no levels of its
  two-level predictor x4, no way the score was made, and neither the program nor
  the chains behind its BART. The suite's noise sd, sd(E[y])/3, and its x4 of 0 and
  1 are from the authors' code for stochtree. Code of theirs for a later paper
  (JingyuHe/bcf2, `tests/aistats_sim1_test.R`) has the same design with x4 of 1 and
  2, x5 at .3, .4 and .3, a score from a small neural net, and sd(E[y])/2.
- **Individual effects that vary, explained at 500 rows without the score:** the
  coding. With that x4 and x5 their RMSE is .89 and 1.11, for .88 and 1.1, and the
  average effect's length .69 and 1.02, for .67 and 1.00 (50 sets, one chain). At
  250 rows it is 1.21 and 1.51, for 1.36 and 1.8: part of the gap.
- **The score, likely explained in the linear design at 250 rows:** ours is the
  BART fit of `bartc()`. In 100 sets with one chain, a score from the neural net
  gave .25 where BART's gave .32, and the true score .25. In the nonlinear
  constant design neither was shown to lower the error, so .24 stays open; .26, in
  the varying one, does too: the net's score was run there (.28), not BART's
  beside it.
- **Open:** .84 at 250 rows, checked in the constant design. The design seems
  right, since a causal forest on it gives .76, and .43 at 500 rows, for the
  paper's .81 and .39. For BART, 40 sets each of the `BART` package, another
  offset, another coding and a shorter chain gave .45 to .53, and noise of
  sd(E[y])/2 gave .64, with .53 for .31 at 500 rows.
- **Open:** the paper's lower coverage of the average effect without the score.
  Equal-tailed intervals, which the later code uses, change ours by .01 at most.

Mixing. The contest ran one chain of 1,000 draws a set, and so do these fits. In
7,656 of the 7,700 R-hat is over 1.1, and the worst quantity's 1,000 draws are
worth about one independent draw: one such fit does not give the posterior, and
another seed would move its interval. The rows still answer what they are for,
whether the same settings give the contest's numbers. They do not say how well
the model covers, or how `bart()` as shipped does. The contest's own runs with
several chains cover .86 on the same sets, and .90 with normal intervals, so part
of the shortfall from .95 is the single chain. All 400 fits of He and Hahn's
designs, one chain as in the paper, are over 1.1 too. Hahn's have the 10 chains of
`bartc()`: over 1.1 are 195 and 197 of 200 (without and with the score) in the
linear varying design at 500 rows, 133 and 138 in the nonlinear varying one, 57 or
fewer in the other six. This report does not print R-hat; the columns `rhat` and
`essBulk` of `results/published.csv.gz` have it.

The report does not warn of mixed builds or machines: the columns `platform`,
`build` and `commit` of `results/published.csv.gz` say where a row came from.
897 rows are from an arm64 Mac and 10,603 from an x86_64 Linux machine, where
they took 33 processor hours, under 5 hours of clock at 8 processes.

## What it costs

Processor seconds for one fit, measured on a laptop with other work running. The
quick size's are means of 25 fits; those marked + are of a single fit, or taken
from a problem of the same size.

| Problem | default | trees200 | Full size, both arms, hours |
|---|---|---|---|
| `friedman` | 1.8 | 4.4 | 0.2 |
| `friedmanLow` | 1.8 | 4.2 | 0.2 |
| `friedman100` + | 1.8 | 4.5 | 0.2 |
| `index500`, `trig500` + | 1.8 | 4.4 | 0.3 |
| `index1k`, `trig1k` + | 2.2 | 5.4 | 0.4 |
| `index10k`, `trig10k`, `friedman10k`, `local10k` + | 6.4 | 16 | 2.5 |
| `index100k`, `trig100k`, `friedman100k`, `local100k` + | 51 | 131 | 2.0 |
| `hahn250` + | 3.3 | 8.2 | 0.6 |
| `hahn500` | 5.8 | 15 | 1.1 |
| `acic1k` + | 11 | 26 | 2.4 |
| `acic` + | 41 | 92 | 8.5 |
| `acicYesNo30` | 12 | 28 | 2.2 |
| `acicYesNo05` + | 12 | 28 | 2.2 |
| `ihdpGrouped` | 7.1 | 14 | 1.2 |

- Quick: the default twice and `trees200` are 0.85 processor hours, 32 minutes
  at 2 processes.
- Full, simulated problems: 24 processor hours for two arms.
- Full, long runs of two arms: 6 hours.
- Full, real data: about 8 hours for two arms. This is an estimate from one
  split of a set that is not on the list (12,772 rows, 27 seconds); no listed set
  has been timed.
- Memory of one process: 2.5 GB for `acic`; at 16 times the length, 7 GB for
  `acicYesNo30` and 5.5 GB for `hahn500`; 1.3 GB or less for the others measured,
  the 100,000 rows among them, whose fits keep no training draws. Set `processes`
  by the memory of the machine, not by its cores: all the fits running at once
  must fit. In a container too small for two, the system ended a neighbor that had
  done nothing, recorded as a failed fit, and in another run the whole run.
