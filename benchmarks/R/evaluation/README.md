# The evaluation suite

One list of problems, one program that runs them and one table of metrics, for
questions about a default, a prior or a sampler change. The metrics and
stopping rules are those of
[docs/plans/README.md, Studies](../../../docs/plans/README.md#metrics-and-stopping-rules);
this folder computes them and does not restate them.

| File | Holds |
|---|---|
| `problems.R` | downloads, generators, the list of problems with each size's repetitions |
| `arms.R` | what is compared, and the functions that call each package |
| `scoring.R` | the metrics and their Monte Carlo errors |
| `run.R` | the runner, the results table, the log |
| `report.R` | the reports |
| `test.R` | metrics, rules, truths, the runner and the reports, against answers known by hand or in closed form |
| `overlap.R` | how many of the real sets a held-out list may name, as a count |
| `sources.csv`, `tabarena.csv` | every download with its address, sha256 and stated license; the real sets |
| `published.csv` | published BART results the suite is checked against |
| `results/`, `log.csv` | one row per fit; one row per question run |

It needs dbarts, bartCause and stan4bart installed, and a Unix-alike, since
each fit is a forked process.

## The two sizes

| | Quick | Full |
|---|---|---|
| For | Is it broken? Is there a large loss? Is it worth a study? | Changing a default or prior; a claim in NEWS or a paper |
| May | stop an idea, or call for the full size | recommend; the maintainer decides |
| May not | change a default, or show that two settings are equal | speak for sizes or outcomes it did not run; be rerun until it agrees |

A question moves from quick to full on one written page: the two arms compared,
the problems, the repetitions, the precision wanted, and what each outcome
would lead to. The full size has its own seeds and does not count quick runs.

`Rscript run.R list` prints the problems. Real data are in the full size alone.

## Running it

Downloads and fits go under `DBARTS_EVALUATION_DIR`, or, when it is not set, the
directory `tools::R_user_dir("dbarts-evaluation", "cache")` gives. Nothing
downloaded is copied into the repository. The licenses in `sources.csv` are what
each source states, and were not reviewed. The infant health data (`ihdp`)
states none. Four real sets say only "Public", which names no license:
Bank_Customer_Churn, heloc, houses and Marketing_Campaign.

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
        ratio=0.02 coverage=0.04 processes=8
    Rscript run.R run size=full question=<name> \
        arms=default.long,trees200.long processes=8
    Rscript run.R report size=full question=<name>

Then, last, the real data, for the default and the one arm named beforehand:

    Rscript run.R fetch real=yes
    Rscript run.R run size=full question=<name> arms=default,trees200 real=yes

- A fit is one problem, repetition and arm. One that is in the results table or
  under `fits/` is not run again, so a stopped run is resumed by the same
  command, and a later arm is compared without rerunning the others. A failed
  fit is a row, and the report counts it.
- The report counts the fits that warned. Look at one of them: a setting that
  does not reach the fit is dropped with a warning. The grouped problem's fits
  always warn, its published formula having treatment in both parts.
- The real data come last: they are refused until the question's simulated
  problems, all of them, have finished at the full size for both arms.
- A question reads the real data once. A second reading is refused unless it is
  given `force=<reason>`, which the log keeps.
- `block=2` is the same problems on new seeds, for a new question that should
  not reuse the old data. The real sets have no blocks.
- Rows in `results/` hold the metrics. Each scored row's posterior mean and
  interval ends (95 and 90 percent) are in `fits/`, outside git; attach them to
  a release when a study is published.
- Arms run by different builds of dbarts, bartCause or stan4bart are compared
  under a warning. Rows of an old build are reused like any other: to run the
  default anew, drop its rows from `results/` and use an empty directory. The
  same after a change to a problem. The same command is then taken for the first
  one resumed and adds no line to `log.csv`: add one by hand, with the commit.
- Commit `log.csv` and `results/` after each run, quick ones included.
- Seconds are of processor time on one thread. Compare them within one run on
  one machine only.

## Seeds

A seed is a hash of the problem, the size and the repetition, and never of an
arm, so every arm sees the same data and an arm can be added later. The random
number generator's version is set at every draw. An arm may ask for a second
stream of the sampler's seed (`stream = 2`): `again` is the default run a second
time on the same data, and shows how large a difference chance makes. The
report refuses arms whose data checksums differ. The yes/no contest problems
also have outcome surfaces of their own in each size.

## The intervals at few data sets

- The ratio of two arms' average-effect errors has Fieller's interval. On paired
  normal errors it covered .96 to .99 at 5 and 10 data sets, .95 to .96 at 25 and
  .95 at 100; on heavier-tailed ones, .96 to 1.00. It can have no upper end at few
  data sets, and the report then says "not resolved: no bound". Resampling the
  data sets covered .81, .88, .92 and .94.
- The interval across real data sets does come from resampling them. On normal
  values it covered .85 at 5 sets, .89 at 10 and .96 at 32: read the one over the
  12 continuous sets as nearer 90 than 95 percent.
- A share of data sets has Wilson's interval. "All alike" stands where the data
  sets agree and no error can be given.

## Adding a problem

Write `make(seed, rep)` in `problems.R`, returning what the head of that file
lists for its kind, and add it to `problems` with its repetitions in each size.
Draw inside `withSeed(seed, ...)`. A download needs a row in `sources.csv`. A new
kind also needs its readings in `report.R`. The list stays fixed until a major
release; until then a study may add a problem of its own, marked as its own.

## Adding an arm

Add an entry to `arms` in `arms.R`: arguments of `bart()`, which reach
`bartc()` and `stan4bart(bart_args = )` as well. For another build, name its
library; its fits run in an R session of their own:

    candidate = arm(library = "/path/to/lib", args = list(n.trees = 100L))

Another package needs a function that returns draws as `[chain, draw,
quantity]` arrays. `BART` and `stochtree` have theirs, for predictions only;
they are run at their defaults once per major release and are not needed
otherwise.

## The check against published numbers

    Rscript run.R run size=published question=published reps=1:100 \
        problems=chipman arms=chipman
    Rscript run.R report size=published question=published

`published.csv` names the problem and arm behind each number and what a
difference was found to come from: the paper, a setting of ours, or open. The
report gives ours beside theirs with both errors. Two errors apart is
agreement, which 9 of the 34 readings meet (2026-12-22, 10 to 100
repetitions); a tenth, the contest's length, meets it by one bad fit. The suite
is close to these papers where the table says so, and does not reproduce them.

| Published | Ours | Reading |
|---|---|---|
| 2016 contest: coverage .81 and .82, length .040, error of individual effects .36 | .83 (.04), .74 (.05), .041 (.004), .35 (.02) | Agrees, but for the length. The contest's BART saw factors as indicators, and its effects are scored against y1 - y0, in sds of y |
| The same: length | .0366 (.0015) without set 76 | Open: 2.3 errors short. Set 76 has .352, where the contest's own BART has .045: a chain that did not mix (R-hat 2.12, 1.3 effective draws). It stays in the table as run. None of the 77 chains mixed, one short chain a set as in the contest (R-hat 1.4 to 2.1). This report does not print R-hat; the columns `rhat` and `essBulk` of `results/published.csv.gz` have it |
| He and Hahn 2023, Table 4: RMSE 1.27 and 2.08 | 1.24 (.01), 2.04 (.03) | Agrees |
| The same: coverage .74 and .73 | .92, .92 | Open. Their number of trees is not printed; 35 to 50 bring the coverage and not the RMSE |
| Chipman 2010, Table 4: RMSE .89, .94 | 1.73, 1.80 at new rows; .87, .92 at the training rows | The paper's gap: the text says new rows. On 20 sets the `BART` package has 1.77 there, and random forests 2.90 where the table has 1.25 |
| Hahn 2020, Table 3, 500 rows: average effect's RMSE .33, and .26 with a propensity score | .29 (.03), .30 (.02) | Agrees. Coverage is higher, .91 and .96 for .76 and .89, and the individual effects' RMSE lower, .87 and .93 for 1.1 |

Hahn's design prints no noise sd. The suite takes sd(E[y])/3 from the authors'
later code (stochtree), not from the paper; in 50 sets of each of the eight
designs, the average effect's interval lengths then came within a fifth of the
paper's; the individual effects' ran up to 26 percent short. At 250 rows
this is a problem with a known truth and not a published check: its average
effect does not reproduce, .47 (.04) for .84. At that noise, 40 sets each of the
`BART` package, another offset, another coding and a shorter chain gave .45 to
.53. Noise of sd(E[y])/2 gave .64, with .53 for .31 at 500 rows. The individual
effects' RMSE also turns on a coding the paper leaves open: x4 as 1 and 2, not 0
and 1, gave 1.07 at 500 rows and 1.45 at 250, for 1.1 and 1.8. The other six
designs have not been run here at the paper's repetitions.

## What it costs

Processor seconds for one fit, measured on a laptop with other work running. The
quick size's are means of 25 fits; those marked + are of a single fit.

| Problem | default | trees200 | Full size, both arms, hours |
|---|---|---|---|
| `friedman` | 1.8 | 4.4 | 0.2 |
| `friedmanLow` | 1.8 | 4.2 | 0.2 |
| `friedman100` + | 1.8 | 4.5 | 0.2 |
| `index10k`, `trig10k` + | 6.4 | 16 | 1.3 |
| `index100k`, `trig100k` + | 51 | 131 | 1.0 |
| `hahn250` + | 3.3 | 8.2 | 0.6 |
| `hahn500` | 5.8 | 15 | 1.1 |
| `acic` + | 41 | 92 | 8.5 |
| `acicYesNo30` | 12 | 28 | 2.2 |
| `acicYesNo05` + | 12 | 28 | 2.2 |
| `ihdpGrouped` | 7.1 | 14 | 1.2 |

- Quick: the default twice and `trees200` are 0.85 processor hours, 32 minutes
  at 2 processes.
- Full, simulated problems: 19 processor hours for two arms.
- Full, long runs: at most 6 hours, if no fit settles before 16 times the length.
- Full, real data: about 8 hours for two arms. This is an estimate from one
  split of a set that is not on the list (12,772 rows, 27 seconds); no listed set
  has been timed.
- Memory of one process: 2.5 GB for `acic`; at 16 times the length, 7 GB for
  `acicYesNo30` and 5.5 GB for `hahn500`; 1.3 GB or less for the others measured
  (not `ihdpGrouped`). Set `processes` for those by the memory of the machine,
  not by its cores.
