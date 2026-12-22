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
| `test.R` | each metric and rule against an answer known by hand or in closed form |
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
downloaded is copied into the repository; the licenses in `sources.csv` are what
each source states and were not reviewed.

    Rscript test.R
    Rscript run.R fetch
    Rscript run.R run size=quick question=<name> arms=default,again,trees200
    Rscript run.R report size=quick question=<name>

The full size, the precision wanted being a half-width: `ratio` of a mean log
ratio, `coverage` of a difference in coverage. The report writes "not resolved"
where an interval is wider.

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
- A question reads the real data once. A second reading is refused unless it is
  given `force=<reason>`, which the log keeps.
- `block=2` is the same problems on new seeds, for a new question that should
  not reuse the old data. The real sets have no blocks.
- Rows in `results/` hold the metrics. Each scored row's posterior mean and
  interval ends (95 and 90 percent) are in `fits/`, outside git; attach them to
  a release when a study is published.
- Commit `log.csv` and `results/` after each run, quick ones included.
- Seconds are of processor time on one thread. Compare them within one run on
  one machine only.

## Seeds

A seed is a hash of the problem, the size and the repetition, and never of an
arm, so every arm sees the same data and an arm can be added later. The random
number generator's version is set at every draw. An arm may ask for a second
stream of the sampler's seed (`stream = 2`): `again` is the default run a second
time on the same data, and shows how large a difference chance makes. The
report refuses arms whose data checksums differ.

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

`published.csv` names the problem and arm behind each number, and the report
gives ours beside theirs with both errors. Two settings are not printed in the
papers: Hahn and others' noise sd and chain lengths, and He and Hahn's number of
trees. He and Hahn's coverage and width are quoted beside ours and are not
expected to agree.

## What it costs

Processor seconds for one fit of the quick size, from the first run
(`results/quick.csv.gz`; a laptop with other work running, 2 processes):

| Problem | default | trees200 | 25 repetitions, both |
|---|---|---|---|
| `friedman` | 1.8 | 4.4 | 155 |
| `friedmanLow` | 1.8 | 4.2 | 150 |
| `hahn500` | 6.1 | 14.4 | 512 |
| `acicYesNo30` | 12.4 | 27.7 | 1,003 |
| `ihdpGrouped` | 7.1 | 13.7 | 521 |

The default run twice took 20 minutes at 2 processes, and adding `trees200`
another 16. The cost of the full size, of the published numbers and of memory
per process is not measured yet.
