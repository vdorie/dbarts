# Benchmarks and equivalence harness

Benchmark and equivalence tooling for the bartcore engine (background:
docs/design/core-generalization.md). Nothing here ships with the package
(excluded via .Rbuildignore). All of it runs against the *installed* dbarts,
except the kernel benchmark, which links the in-tree static library; build
first with `R CMD INSTALL .` from the package root.

## R/evaluation/ - the evaluation suite

Judges a default, a prior or a sampler change on one list of problems, by the
metrics and stopping rules of docs/plans/README.md, Studies, in a quick and a
full size. [Its README](R/evaluation/README.md) has what each size may decide,
the commands and the costs.

## kernels/ - C kernel microbenchmarks

Times the misc kernel vocabulary (docs/design/kernel-vocabulary.md) across
sizes and instruction sets. This is the per-operation floor the generalized
core must hit.

    cd benchmarks/kernels && make && ./bench > baseline-kernels.csv

The instruction-set sweep covers scalar C through the host's maximum.

`make linear_leaf_factor && ./linear_leaf_factor [accuracy|timing|all]` times
one linear-leaf score call under the shipped leaf, cached and not, against a
copy of its Cholesky path, that copy with fixed-size accumulators, and the
square-root factor it takes below its switch, applied to every leaf; and
prints each one's score error on the same build. It compiles with R's own
C++20 flags and exits nonzero when a self-check fails.
`make LAYOUT_PAD=<bytes>` moves its code by that much padding, to read a
timing across code layouts; `BENCH_CELLS=g5:64,t9:512` times only those
cells.

## kernels/pg_step - the accept-or-keep Polya-Gamma step against the exact sum

Times one row's certified accept-or-keep step (src/bartcore/pgdensity.hpp) against today's exact sum of b
PG(1, psi) draws, in one process on one core, and reports b*(|psi|), the smallest whole b where the step costs at
most half the sum (docs/plans/approximate-draws.md, "The per-row rule"). c_R is the step's cost from a fixed x, the
worst of z in {-3, 0, 3}; the three-evaluation figure is c_R less one log f at x, what a cache of log f at the
current point would save; "build" is the proposal's build alone, a part of c_R.

    cd benchmarks/kernels && make pg_step && ./pg_step 1.0

S1's timing gate, read on the x86 box (Intel Core i3-14100, GCC 13.3, -O2), idle, the harness pinned to one core
with taskset, 1 second per cell, at commit a58b8c909 (the S1 tip after its referee's fixes, rebased onto
3a00499f0); the cache's materiality threshold is the plan's commit 438de939d (ac8de7b16 before the branch's
rebases). Times in microseconds per row step:

    |psi|  b      K    c_R (z)        3-eval    build  c_S       c_R / c_S
    0      0.2    1    149.01 (3)     94.12     0.61   -         -
    0      1      1    83.35 (3)      56.49     0.61   0.13      654.9
    0      2.5    1    66.03 (3)      45.58     0.61   -         -
    0      16     1    46.14 (3)      30.77     0.61   1.99      23.1
    0      64     2    42.01 (3)      32.61     0.99   7.93      5.30
    0      1e3    3    39.59 (0)      30.14     1.02   123.97    0.319
    0      1e4    4    39.15 (3)      29.29     0.98   1239.09   0.032
    0      1e5    6    91.68 (3)      80.78     0.95   12387.09  0.007
    8      0.2    1    122.40 (3)     70.22     1.05   -         -
    8      1      2    75.28 (-3)     49.10     1.09   0.16      482.5
    8      2.5    2    72.11 (-3)     38.99     1.47   -         -
    8      16     3    46.16 (-3)     34.30     1.84   2.45      18.9
    8      64     4    41.89 (-3)     29.90     1.85   9.76      4.29
    8      1e3    8    49.14 (-3)     37.84     1.05   152.43    0.322
    8      1e4    12   76.91 (3)      66.58     1.08   1523.91   0.050
    8      1e5    19   691.52 (3)     680.08    1.15   15279.94  0.045
    50     0.2    10   270.80 (-3)    89.24     1.88   -         -
    50     1      14   100.49 (-3)    84.04     1.99   0.15      659.9
    50     2.5    18   113.31 (-3)    92.81     2.04   -         -
    50     16     26   111.15 (-3)    89.42     2.17   2.38      46.7
    50     64     34   125.02 (-3)    104.67    2.31   9.52      13.1
    50     1e3    60   213.32 (0)     193.45    1.59   148.25    1.44
    50     1e4    95   1362.04 (0)    1342.52   1.89   1486.35   0.916
    50     1e5    150  53387.14 (0)   53366.99  4.35   14849.17  3.60
    150    0.2    37   292.92 (-3)    188.15    3.77   -         -
    150    1      54   264.49 (-3)    220.00    3.08   0.16      1698.1
    150    2.5    65   284.97 (-3)    241.05    4.47   -         -
    150    16     96   303.37 (-3)    260.26    3.70   2.44      124.5
    150    64     128  367.84 (-3)    323.75    4.23   9.72      37.8
    150    1e3    223  1144.88 (-3)   1102.00   3.19   151.59    7.55
    150    1e4    353  25632.82 (-3)  25590.42  8.06   1519.09   16.9
    150    1e5    560  785648.83 (-3) 785606.55 6.19   15194.97  51.7

No step in any cell was a close call. b* per |psi|, from the four- and the three-evaluation costs:

| \|psi\| | b* (four) | b* (three) | three below four | the rule's b*, max(b*, 64) |
|---|---|---|---|---|
| 0 | 645 | 497 | 22.9% | 645 |
| 8 | 628 | 465 | 26.0% | 628 |
| 50 | never | never | - | never |
| 150 | never | never | - | never |

The verdicts. The gate, b* <= 1e3 at |psi| <= 8, passes. The cache is material by the plan's threshold (at |psi| 0
or 8 the three-evaluation b* at least 10 percent below the four-evaluation one): 22.9 and 26.0 percent. The plan
put the most a cache can move b* at 25 percent, taking the four evaluations as equal; log f costs more than log q
at small K, so the saved evaluation is 23 to 33 percent of c_R in these cells. The fractional-shape cells above
70 us: b 0.2 at every |psi| (122 to 293 us) and b 2.5 at |psi| 8, 50 and 150 (72, 113 and 285 us). At |psi| 50 and
150 the step never reaches half the sum's cost: its cost grows with b there (1.4 ms at b 1e4, |psi| 50; 26 ms and
0.79 s at b 1e4 and 1e5, |psi| 150), the proposal's K + 1 terms entering every cell bound.

## kernels/pg_region - what each way to draw a row costs

Times, per cell (b, |psi|), the ways to draw a row's Polya-Gamma latent PG(b, psi): the units, the exact sum of b
PG(1, psi) draws; one rejection draw of the whole shape; the sum of rejection draws of the shape's pieces; and the
accept-or-keep step in a running chain with the row's cache. The rule's edges (kRejectionAbsPsi and kPieceSize in
src/bartcore/pgdraw.hpp, kStepShapeFloor and stepPieces in src/bartcore/pgstep.hpp) are read off these. Shapes from 1
to 1e6, at |psi| from 0 to 8 and at the |psi| that give one rejection draw a log mean tries, b log1p(e^-|psi|), of 0.01
to 3; each cell the least of 5 rounds, the ways taken in turn. With `levels` it times instead the evaluator's levels at
the mean in the order 0, 1, 2 against 2, 0, 1, on shapes 1e5 to 1e7.

    cd benchmarks/kernels && make pg_region && ./pg_region 0.05 && ./pg_region 0.3 levels

Microseconds a row on an AMD Ryzen 7 3700X, GCC 13.3, -O2, one core, 0.05 seconds a measurement, nothing else running;
an earlier run, partly beside one other job, was within 3 percent of 97 in 100 of the times:

              units at |psi|                 pieces at |psi|                        step at |psi|
    b               0     2.5     2.5    3.25     4.5       6       8       0     2.5    3.25     4.5       6       8
    1000         43    58.4    39.1    18.7    3.67   0.769   0.141    50.1    53.1    56.8      51    55.4    62.2
    2000         86     117    78.3    37.4     7.3    1.53   0.227    43.4      49    48.2    52.1    60.5    67.1
    5000        215     292     194    93.9    18.2    3.77   0.534    44.1    49.2      55    59.7    69.3    79.2
    10000       431     583     391     187    36.4    7.52    1.05    51.2    59.9    66.1    72.8    85.3     108
    50000      2157    2912    1954     937     181    37.5    5.14    80.5     133     162     216     264     392
    100000     4305    5820    3906    1868     363    75.2    10.2     137     253     325     407     601    1200
    1000000   43025   58288   39078   18793    3636     751     101    2284    5404    8207   14731   11527    8093

- The step meets the units at a shape of about 1,100 at |psi| 0, so it starts at 1,000.
- A piece costs 0.07 to 0.13 microseconds, one or two units, whatever its shape, since the test in plain doubles settles
  nearly every try at its size.
- At |psi| 2 the pieces take 1.1 to 1.2 times as long as the units at shapes over 1; at 2.25 they take 0.83 to 1 times as
  long, and past it always less.
- The pieces meet the step at about 500 of them at shapes to 5,000, 5,000 at 100,000 and 100,000 at 1e6. With the limit of
  400 + b / 20 the rule takes the faster of the two, to 5 percent, in 195 of the grid's 200 cells at shapes from 1,000 and
  |psi| from 2.25; the worst takes 1.7 times as long, at 1e6 and |psi| 4.

The size of a piece was chosen apart from this kernel, over sweeps of 5,000 rows of spread shapes and log-odds: of sizes
b e^-|psi| from 0.15 to 0.4, 0.25 was the best of five or within 6 percent of the units' time of the best, but at shapes of
2.5 and 3 just past the edge, by at most 0.04 microseconds a row. On a finer grid timed there, 306 cells of |psi| 2.3 to
10, the limit left 14 more than 5 percent slower than the faster way, the worst 2.6 times as slow, at 1e6 and |psi| 4.25.

On an Apple M1 Max, little else running, the three edges hold. Pieces of 0.25 take 0.36 to 0.84 of the units' time at
|psi| 2.25 to 2.5 at each of 11 shapes from 1.5 to 200; from 2 to 2.25 the two are within 12 percent of each other from a
shape of 2 up. No other size of piece is better by over 5 percent in most of the 33 bins past 2.5. Of 81 cells of shapes 1,000
to 1e6 and |psi| 2.3 to 9 the limit leaves 4 more than 5 percent slower than the faster way, the worst 1.9 times as slow, at
30,000 and |psi| 4.25; over both machines no other round limit tried saves 1 percent of the time in the mean. Whole fits,
seconds with the pieces and with the rule before them:

    logistic, 0/1, 2,000 rows, 600 sweeps                         0.23   0.23
    logistic, 10 to 40 trials, log-odds about -4, the same        0.52   1.32
    nbinom, counts of mean 30, the same                           1.59   2.56
    nbinom, counts of mean 300, 500 rows, 600 sweeps              0.38   3.68
    nbinom, counts of mean 10,000, 200 rows, 100 sweeps          0.017   2.30
    logistic, 20,000 trials, about -4, 200 rows, 60 sweeps        1.07   2.93

The level order, timed on an Intel Core i3-14100: level 0 first is faster at shapes to 1e5 at every K timed (to 51);
level 2 first costs about 3 to 16 ms at shapes 1e5 to 1e7 and wins from b K^2 between about 3e8 and 5e8. pgstep.hpp's
levelOrder takes level 2 first from b K^2 = 4e8, within 1.3 times of the faster order at every point timed.

## R/bench-sampler.R - end-to-end timing (the zero-regression gate)

Times sampler throughput (continuous/binary, several sizes), the
embedded-Gibbs pattern (setOffset + run(0, 1)), and single-column
setPredictor updates (accept and reject paths timed separately with
deterministic workloads, since the accept rate of random replacements
depends on the chain state).

    Rscript benchmarks/R/bench-sampler.R record baseline-sampler.csv
    # ... install candidate build ...
    Rscript benchmarks/R/bench-sampler.R compare baseline-sampler.csv

`compare` exits nonzero if any metric is more than 5% slower. Record and
compare on the same quiet machine; append `quick` only for smoke tests.
Sub-millisecond metrics drift a few percent between invocations on a
laptop; confirm a marginal flag by re-running before chasing it.

Three more grids share the same record/compare/print grammar, each behind its
own opt-in flag (or `BENCH_BIGGRID=1` / `BENCH_CALLBACK=1` /
`BENCH_RESTORE=1`) and default
baseline name, and leave the grid above untouched: `biggrid` times n in
{1e4, 1e5, 1e6} x numTrees in {75, 200} (not for routine/CI use - the full
grid at full reps can run upwards of an hour; `biggrid quick` restricts it
to the smallest cell as a smoke test), `callback` times per-draw
callback overhead (none/noop/running-mean at two sizes), recorded at
benchmarks/baselines/bench-sampler-callback-1456e999.csv, and `restore`
times `setState` of a stored state, without force and with it, beside a
sweep at n = 1000 and 1e5 with 200 trees; it has no recorded baseline and
gates nothing.

    Rscript benchmarks/R/bench-sampler.R biggrid record biggrid.csv
    Rscript benchmarks/R/bench-sampler.R callback compare \
      benchmarks/baselines/bench-sampler-callback-1456e999.csv

## R/bench-cells.R - two libraries, case by case

Times any two installed libraries against each other over the cases the
engine answers with code of their own, and judges each case against a bar. It
keeps no baseline: both libraries run on the same machine, in the same session.

Build the pair on that machine with the same compiler and the same Makevars,
which nothing in an installed package records, as shipped builds from a clean
checkout of each commit:

    R CMD INSTALL --preclean -l /abs/libA .    # at the base commit
    R CMD INSTALL --preclean -l /abs/libB .    # at the change

    Rscript benchmarks/R/bench-cells.R compare /abs/libA /abs/libB
    Rscript benchmarks/R/bench-cells.R compare /abs/libA /abs/libB \
      cells=missing5,factor10 rows=5000,100000 bar=0.98 out=times.csv

The defaults are 200, 5,000 and 100,000 rows, `trees=75`, `chains=1` (one
thread each), `bar=1.02`, and `rounds=` 5 on x86 and 9 on arm64, whose clock
moves more. The default grid takes about half an hour on an idle desktop
machine at 5 rounds. The library paths are absolute.

A cell is one entry of the script's `cells` table: how its data are made, and
what it adds to the calls to `dbarts()` and `dbartsControl()`. There are ten
predictors unless the name says otherwise.

- `numeric` is the plain case; `missing5`, `factor10`, `factor80` and
  `sparse5` change the predictors.
- `weighted`, `probit`, `logistic`, `ordinal`, `nbinom` and `multinomial`
  change the response.
- `variance1`, `variance75` and `variance200` put that many mean trees beside
  40 variance trees, whatever `trees=` says.
- `linear1` and `linear3` have linear leaves.
- `test` records the fits of as many test rows as training rows; `predict`
  times one kept draw's prediction, not a sweep.
- `single` is `storage = "single"`.

These are timed only when `cells=` names them, by the change that touches their
code: `testFactor10` and `predictFactor10`, with factor predictors;
`testThin10`, with `n.thin = 10`; `multinomial5` and `multinomial10`, 5 and 10
classes in place of 3; `multinomialTrials`, 3 classes and 50 trials a row, one
class rare; `deep`, 5 trees, whatever `trees=` says, under a prior that lets
them grow deep; `numeric100`, 100 predictors, meant for 200 rows;
`setPredictor`, one call with the values already there, which is accepted, and
`setPredictorRefused`, one that empties a leaf and is refused, each after 100
sweeps; `setPredictorLinear1`, the first on a sampler with linear leaves;
and `forests`, two forests, one with a basis.

Each round starts one process a library, on data and seeds the round alone
sets, and the library that goes first alternates. A process warms up, then
times three blocks of sweeps and keeps the median. A block is about half a
second of the round's first library, and as many sweeps of the other.

**The rule.** `low` and `high` are a 95 percent t interval on the mean of the
rounds' log(B/A), as a ratio, and `verdict` reads it against `bar=`: 1.02 for
a case that must not lose, 0.98 for one the change is meant to speed up.

- `pass`: `high` is below the bar. `fail`: `low` is at or above it, or the
  `digests` column says `ROUNDS REPEAT`.
- `rerun`: the bar lies inside the interval, or there were fewer than 3
  rounds. Run the line once more at `rounds=10` (18 on arm64); the script
  prints the arguments, all but `out=`. That run alone decides, by the same test: there is no
  third run, and never the better of two.
- `unsettled`: the second run straddles too. The line goes to the slice's
  reviewer with both runs. About one line of the default grid is expected to
  end here with an engine that did not change. The script goes by the number
  of rounds, so a first run at 10 or more (18 on arm64) that straddles is
  `unsettled` at once.
- `not timed`: a library did not create the sampler; the words are under the
  table. It is a refusal when A refuses, in round 1. Where only B fails, or
  either fails later, it is printed as an error, and the rounds timed before
  it are dropped.

The exit status is 0 only when every line passes. Any other error, and a
process that takes more than 30 minutes, stops the run with a message.

The other columns:

- `A.ms`, `B.ms`: ms a sweep, the fastest round on x86 and the median round on
  arm64. `B.over.A` is their ratio, which can lie just outside the interval,
  as it compares two single rounds. `A.numeric` and `B.numeric` are each
  library's ratio to its own `numeric` cell.
- `rounds`: the rounds behind the interval.
- `digests`: whether both libraries' next draw after the timing is the same to
  the last bit, in every round. For a change meant to leave the draws alone,
  they should agree on arm64; on x86 they are read, not gated. A library timed
  against itself must agree. `ROUNDS REPEAT` means that two rounds ran on the
  same data, a fault of the script.
- `load`: the 1-minute load average at the start and at the end. Time on an
  idle machine.

The header gives each library's path, how it was built and the md5 of its
compiled code, and warns where the two hold the same compiled code or were not
built the same way. `out=` writes each process's time as it
comes, with its library and that md5, so that a run cut short is not lost.

    R_LIBS=/abs/lib Rscript benchmarks/R/bench-cells.R run numeric 5000 75 1 1

is one such process alone: a cell, its rows, trees, chains and round, and, if
wanted, the number of sweeps a block.

## R/bench-calls.R - the calls of a user's own sampling loop

Times each call that a loop makes on a sampler run one step at a time
(`$run(0, 1)`, `$setResponse`, `$setOffset`, `$predict` of a row and the
rest), and whole steps of such loops, in two or more installed libraries. The
first is what the others are read against, and may be 0.9-34:

    Rscript benchmarks/R/bench-calls.R compare /abs/lib-0.9-34 /abs/libA /abs/libB
    Rscript benchmarks/R/bench-calls.R compare /abs/lib-0.9-34 /abs/libB \
      rows=200 rounds=5 "calls=setResponse;setTestPredictor, a column"

The defaults are 200, 2,000 and 100,000 rows and 15 rounds. The calls are
timed on a sampler of one tree, where a call's time is nearly all its own, and
the steps on 75 trees. The predictors' values are in no order, and the time
to set one that comes sorted can differ. Each round starts one process a
library, and the library that goes first alternates; a process times five
blocks of about 30 ms of each call and keeps the median. The table gives the
median microseconds a call over the rounds, a column a library, and the median
over the rounds of each library's time over the first's (`B/A`). A call a
library does not have is `NA`.

It judges nothing: time on one pinned core of an idle machine and read the
ratios. A ratio at 100,000 rows is mostly the engine's work on the values.

## R/equivalence.R - statistical equivalence

Verifies two builds target the same posterior. Data are fixed per scenario;
only the MCMC seed varies (20 seeds), so per-summary Welch z-statistics
between builds should look standard normal. |z| > 4 on any summary fails.
Identical output (same RNG stream) is reported as an exact match, so this
also detects unintended RNG shifts from refactors of the current engine.

    Rscript benchmarks/R/equivalence.R record baseline-equivalence.rds
    # ... install candidate build ...
    Rscript benchmarks/R/equivalence.R compare baseline-equivalence.rds

Without a flag, `compare` exits 0 on a moved RNG stream whose posterior
agrees, so a clean exit is not a bitwise pass. `--bitwise` makes it one: any
compared scenario whose draws are not identical fails, whatever its |z|, and
so does a baseline scenario the run did not produce.

Baselines are RNG- and build-dependent, so a *bitwise* compare is a
same-machine check. A baseline is still reusable off-host through the sibling
harnesses' `--cross-host` flag (below), which exempts the channels that cannot
reproduce across machines and gates the rest under a two-tier verdict.
Comparisons must use the same settings (seeds, iterations) as the recorded
baseline; the script enforces this.

`compare` prints a coverage line (scenarios compared / skipped) and warns -
or, with `--strict-coverage`, fails - when the installed engine offers
scenarios the baseline predates. baselines/MANIFEST records each baseline's
role (current, historical, or historical-classic), recording commit,
machine, and scenario list. .github/workflows/equivalence.yaml runs `compare`
in the statistical mode against the current baseline, nightly on main.
Bitwise exactness is not local-only:
mac.yaml runs all three compares there nightly too, on the reference
build, each with `--bitwise`, pinned to macos-latest arm64 because the
baselines are recorded there. Off that architecture bitwise remains a
same-machine check, and a pull request gets that one: the draws job of
equivalence.yaml builds the base commit and the change on one Linux machine,
records both (`record --seeds=2`) and compares the recordings, a difference
failing except in a scenario whose recorded baseline the pull request changes.
By hand, from a clean commit:

    sh=.github/compare-draws.sh
    bash $sh build <base commit> <new directory>
    EQUIVALENCE_CORES=4 bash $sh compare <new directory>

R/bcf-equivalence.R and R/multinomial-equivalence.R are sibling harnesses
for the two multi-forest samplers, with their own current baselines named
by the MANIFEST (which is authoritative; hashes rotate at every
re-record); the three together are the "equivalence trio" the plan docs
gate on. The two sibling harnesses source their draws-axis reductions and
cross-host verdict logic from R/equivalence-common.R; each keeps its own
channel taxonomy and scenario list.

Both take `--cross-host` to compare a baseline recorded on another machine.
The point-in-time snapshot channels (a forest's raw fit/amplitude/varcount
query, a transaction's accept/reject verdict) are exempt: the scenario data
run through the platform libm before any engine code does, so they can never
reproduce bitwise off-host. Every draws-axis channel stays gated. Tier 1 is
the gate - continuous channels within a tight relative bound, integer split
counts exactly - and is a stream-lock detector, not a posterior test. Tier 2
runs only when tier 1 fails, and only adjudicates: its draws axis is one
autocorrelated chain rather than the independent seeds equivalence.R reduces
over, so even with an ESS-adjusted denominator its |z| = 4 bar tolerates a
per-cell shift of over a posterior sd. A tier-2 pass says the failure is not
gross, never that the two builds agree.

Both also take `--bitwise`, same-host compare only and refuses to combine
with `--cross-host`. Without it, a `statChannels` (drawn) mismatch falls
through to the same Welch-z adjudication as equivalence.R's default mode,
which a small RNG-stream move can still pass; `--bitwise` removes that
fallback, so any such mismatch fails outright, whatever its |z|. Point-in-time
snapshot channels already gate their mismatch directly with no fallback in
either mode, and a baseline scenario the run did not produce already fails
either way, so `--bitwise` only closes the drawn channels' statistical escape
hatch - the same effect equivalence.R's `--bitwise` has (c8ff7726). This is
the mode mac.yaml uses for both siblings' compares.

## R/composition-matrix.R - what each response model takes and refuses

Attempts every claim of docs/design/feature-matrix.md on the installed build
and compares the outcome: a cell the matrix ships must run and its effect
show, a refused or missing one must stop with the words pinned for it. The
tables are parsed cell by cell and the prose rules are probes anchored to
their sentences; pins on the cell and check counts stop a row leaving or
joining unnoticed, and a refusal pinned but stated by no cell stops the run.
A refused cell with no reason written in the matrix stops it too.
About 350 checks in 5 seconds, needing a C compiler for the
flat C consumer. It exits 1 on a disagreement, naming the cell. equivalence.yaml
runs it on every pull request that changes package code; doc-freshness.yaml runs `--parse`, the pins and anchors alone,
without the package, on every one.

    Rscript benchmarks/R/composition-matrix.R              # --verbose prints every check
    Rscript benchmarks/R/composition-matrix.R --parse      # after editing the matrix
    Rscript benchmarks/R/composition-matrix.R --shift=1    # every check at another seed

After a change that moves draws, run a failing check at a few shifts: one that
passes at most of them met an unlucky draw, one that fails at every one is
broken.

## R/forests-blocks-equivalence.R - forests that share one total against blocks()

Two spellings of one model, live on one build: `y ~ forest(x1) + forest(x2) +
forest(x3)`, forests with no basis sharing one prior total, against one forest
with `blocks()` at the same trees per group. Six scenarios (three forests
under gaussian, and with k drawn under probit and under gaussian, two forests
of 38 and 37 trees, a stated count beside two that split the rest under gaussian
and under probit), compared by Welch z over 40 seeds a spelling (80 in full) on
the posterior mean of the fit at each row and of sigma or k; a z past 4 fails, a
lone one under 5 after a second set of seeds. In exact-gates.yaml's list, as a
seeded statistical check. Quick mode takes about 25 seconds, full about 70.

    Rscript benchmarks/R/forests-blocks-equivalence.R quick

## R/classic-compare.R - the 0.9-34 comparison (measurement, not a gate)

Widens the cross-release evidence past equivalence.R's nine-scenario
classic record: 27 scenarios written in the 0.9-x vocabulary, so ONE script
runs under an installed dbarts 0.9-34 and under this one. It records rather
than compares live - 0.9-34 is a released package, not a build of this tree,
so neither side can host the other - and `compare` then takes two recordings.

    R_LIBS=<lib-0.9-34> Rscript benchmarks/R/classic-compare.R record old.rds
    R_LIBS=<lib-1.0-0>  Rscript benchmarks/R/classic-compare.R record new.rds mixture=classic
    Rscript benchmarks/R/classic-compare.R compare old.rds new.rds

Every prior and control setting whose DEFAULT moved is pinned on both sides;
`mixture=classic` additionally pins 0.9-x's tree-move mixture, so the compare
isolates the engine, and `mixture=default` leaves 1.0-0 at its own new one,
which measures the kernel change instead. Same Welch-z and disjoint-range
verdict as equivalence.R, at 20 seeds and 1000 draws after 500 burn-in.
`CLASSIC_COMPARE_SCENARIOS` restricts the run, `CLASSIC_COMPARE_SEED_OFFSET`
shifts the seed block (for re-checking a marginal flag), `CLASSIC_COMPARE_CORES`
sets the worker count, and `merge` joins chunked recordings. The 0.9-34 side
is kept as baselines/classic-compare-0.9-34.rds; the 1.0-0 side is the compare
side and is not. A full recording takes under two minutes on seven cores;
re-record the 0.9-34 side only when a scenario is added. Findings:
docs/plans/classic-compare.md - 21 scenarios agree at the null's own rate,
and the five that do not are the zero-weight fit, the two crossvalidation
rows, the unequal-cut-point probe of the change move and, since the
quantile grid was spread over the whole column, the quantile row; the
usequantsdiscrete row, whose columns have no more distinct values than cuts
plus one so both releases use the same grid, measures the engine under
useQuantiles and agrees.

## R/classic-timing.R - 0.9-34 wall time (measurement, not a gate)

The timing half of the same comparison: classic-compare.R records posteriors
and times nothing, and bench-sampler.R times this tree against itself, so
neither answers "how much faster than the released package". This one fits
one design cell through the BayesTree-style door under whichever dbarts
`R_LIBS` points at and prints the fit's wall-clock seconds. It cannot run in
CI - it needs two INSTALLED releases - and it needs an idle machine.

Four cells, Friedman data at ten predictors, 200 trees, 1000 draws after
500: `a` n = 1000 one chain, `b` n = 10000 one chain, `c` n = 1000 four
chains on four threads, `d` n = 1000 probit. A fresh process per fit, so
only one dbarts ever loads; alternate which library goes first on each
repetition so drift over the run falls on both alike:

    for cell in a b c d; do
      for rep in 1 2 3 4 5; do
        if [ $((rep % 2)) -eq 1 ]; then libs="$LIB_NEW $LIB_OLD";
                                   else libs="$LIB_OLD $LIB_NEW"; fi
        for lib in $libs; do
          R_LIBS="$lib" Rscript benchmarks/R/classic-timing.R "$cell"
        done
      done
    done

Take the median over the repetitions per (cell, library) and report the
ratio. Recorded run and numbers: docs/plans/classic-compare.md, "Wall time"
- 1.7x at n = 1000, 2.6x at n = 10000, 1.7x on four chains and 1.6x on a
probit fit, on a four-core x86-64 box. Re-time on the x86 box ("The x86 leg"
below) rather than on the arm64 development machine, and check `/proc/loadavg` first.

## R/*-exact.R, *-balance.R - deterministic exact-posterior gates

The exact-posterior gates (aft-exact, aft-hetero-pit, backfit-exact,
bcf-exact[-weak, -restricted], bcf-latent-exact, blocks-exact, categorical-exact, dart-exact,
hazard-exact, heteroscedastic-exact, hurdle-exact, k-draw-exact, latent-column-exact, level-shift-exact, linear-exact,
mask-redraw-exact, multinomial-exact, negbin-exact, ordinal-exact,
outer-step-exact, probit-k-scale-exact, split-probs-exact, t-exact, logistic-reference, monotone-reference) and the detailed-balance gates (bd-balance = birth/death,
change-balance = change, swap-balance = swap, perturb-balance = perturb,
rule-gibbs-balance = rule_gibbs) each drive a long fixed-seed MCMC run and
compare the engine's draws to an analytic or brute-force-enumerated target with
a z-score / tolerance bound computed IN-SCRIPT (no recorded baseline), then
quit(status=1L) on deviation. Because the target is derived rather than a
recorded draw, they are deterministic regression detectors that are
host-portable (unlike the equivalence bitwise check). Two further gates,
hazard-reduction and hurdle-reduction, compare draws bitwise against a
hand-built reference fit instead of an analytic target, take no `quick`
argument, and otherwise run and exit like the rest. negbin-mixing is a
fixed-seed mixing gate rather than an exactness one: on three cells (r0 = 0.5
and 8 at n = 400, r0 = 10 at n = 500) with the default forest, two chains whose
shapes are set apart before the run (0.2 and 50, through the stored state: the
sampler has no setter) must leave their starts, agree by split-Rhat, cover the
true r and cover fresh counts at 90% by randomized PIT; a chain whose r never
moves fails as undefined, and `quick` runs one dataset a cell and full three,
with a further check on the 95% set over the nine runs (the header of the
script says what each catches).

bcf-exact is the gate for a forest beside a treatment forest: one tree each,
their spaces enumerated, with the coefficients held, with a drawn (both by
averages over long chains, to a tolerance), and with b0 and b1 drawn (mode 2b).
There the data fix the two arms' means and leave mu and the size of b to the
priors, and a chain forgets the mu it started from only over some 100,000 sweeps.
So 600 chains (`quick`; 1,200 in full) start at independent draws of the exact
posterior, installed through the stored state, and their draws after 2,000 sweeps
(4,000) are held to it: E[mu], E[tau], with tau's sign reversed in draws where
b1 < b0, E[(b1-b0) tau], E[mu + b0 tau], E[mu + b1 tau] and E[b0^2 + b1^2], 16
values at |z| 4.5, the standard errors the exact posterior's, a false failure
once in 8,000 fresh seeds for a correct sampler. Starts from the posterior would
hide a coefficient that is never drawn, so b0 and b1 must also have moved in
every chain. The gate fails, quick or full, if they have not, if the prior
variance of b is doubled or misses its 0.674, if the sd of tau's trees is off by
as much, or if the draw of b leaves out the prior precision or the square of its
design. A wrong prior shows in the sizes of b and tau first: these chains are too
short for it to show in E[mu]. A wrong sd of mu's trees is not seen here;
bcf-exact-weak and tests/cpp hold it.

mask-redraw-exact is the gate for a mask redrawn every sweep by a larger
sampler: a two-part mixture over ten rows and one tree, whose joint posterior
over trees and masks is enumerated, against a combined sampler that alternates
a sweep with a redraw of every row's membership and `$setActiveRows`. It
compares the long-run membership probabilities and the fitted means, on a
gaussian arm, an unordered-factor arm and a probit arm. It fails if the trees
a sampler may hold depend on the mask, and its probit arm fails if a row
switched back in keeps the latent it left with (docs/design/empty-leaf-veto.md,
"What counts as empty: membership").
Quick mode is about 45 seconds and bounds each of 44 z statistics at 4.5, a
false failure once in 1400 fresh seeds for a correct sampler; an arm can be
run alone by naming it.

    Rscript benchmarks/R/mask-redraw-exact.R quick probit

latent-column-exact is the gate for a forced change of one predictor column
inside a user's loop: 16 rows of two binary predictors, one of them unknown for
four rows and drawn for them after every sweep given the fit, and five trees,
whose joint posterior with the 16 values of the unknown rows is enumerated. It
compares the probability of each unknown value and the fit at each cell, plain
and with observation weights, at |z| 4.5 on 16 statistics, a false failure once
in 1900 fresh seeds. A change reaches the trees that split on the column, and
the forest's total is patched where they are few and summed anew where they are
many; the gate fails if either leaves the total off the sum of the fits. Quick
mode is about 45 seconds.

    Rscript benchmarks/R/latent-column-exact.R quick

outer-step-exact is the gate for where a sweep draws its augmentation variables
against an outer step that reads the fit: 32 rows in four cells of one ordinal
predictor and one tree, the tree space enumerated, an offset gamma * v with
gamma on the grid -1, -0.5, ..., 4 under a uniform prior, redrawn after every
sweep and installed with `$setOffset`, and k drawn under its chi(1.5, 2) prior
(the probit rescaling step runs), the leaves and k integrated by quadrature.
Four arms: probit with the outer step integrating z out (pnorm of the fit) and
conditioning on z, and logistic integrating omega out (plogis) and conditioning
on omega. It compares P(gamma = g) at each grid point holding at least 1e-4 of
the exact mass (eight of eleven) and the fit at each cell, at |z| 4.5 on 12
statistics an arm. An outer step that conditions on the latent is exact
whatever the placement of the draw, as long as the latent it reads is a draw
given the fit; one that integrates the latent out is exact only if the latent
is drawn before the next sweep's trees read it. The gate checks where the draw
sits and nothing else: a stale working pointer, a missed cache invalidation and
a latent split from the parameter drawn with it leave its arms exact or out of
its reach. Quick mode is 4 chains of 250,000 sweeps and about 2 minutes (35,
23, 35 and 28 seconds an arm); full mode 4 chains of 2,000,000. An arm can be
run alone by naming it.

Largest |z| in quick mode, P(gamma) over the fit, on the shipped build of main
(the draw after the trees), a build with the draw first, and a build with the
draw after the rescaling step:

| arm | draw last (main) | draw first | draw after rescaling |
|---|---|---|---|
| probit-integrated | 119.9 / 22.2 | 2.2 / 2.0 | 109.8 / 16.1 |
| probit-conditional | 1.4 / 1.5 | 1.6 / 1.9 | 1.7 / 0.8 |
| logistic-integrated | 17.8 / 8.7 | 1.4 / 1.6 | 1.4 / 1.6 |
| logistic-conditional | 18.2 / 3.8 | 1.0 / 0.9 | 1.0 / 0.9 |

Main fails three arms, the two that integrate the latent out and the logistic
one that conditions on omega (where setOffset leaves the logistic working
response at the old offset). The draw-first build passes all four; the draw
after the rescaling step fails the probit integrated arm alone, the one arm
that sees the rescaling step (logistic has none).

The arm logistic-conditional-large, which a pull request runs by name, is the
logistic conditional arm with every row drawn as one of a large total is: the
sweep makes the row normal and gives it no omega, and `$getLatents()` draws the
one that the outer step conditions on. It holds that read to its conditional: an
engine that hands back the normal's precision for it puts P(gamma) on other
points of the grid altogether (z past 40 at every point tested), the right one
reads 0.8.

    Rscript benchmarks/R/outer-step-exact.R quick probit-integrated

blocks-exact is the gate for the `blocks()` prior, each group an equal part of
its forest's prior variance whatever its tree count: one forest of three trees
in two groups of two and one, each tree a root or its one split, enumerated
over its 8 structures with the leaves integrated in closed form, at k = 2 and
under k ~ chi(1.5, 2) by an outer quadrature. It compares the split
probabilities, the fit at each cell and k at |z| 4.5; the per-tree prior,
every leaf at the forest's leaf scale, misses the fits by over 300 standard
errors. Quick mode is about 10 seconds.

    Rscript benchmarks/R/blocks-exact.R quick

k-draw-exact is the gate for k's draw. Under a chi prior it takes a forest whose leaves are all 0: a
state's k set to Inf, or so large that the sweep draws the leaves at 0, then
one sweep, whose k is a draw from the prior with the leaves counted, so
pgamma of (k / s)^2 / 2 at shape (M + nu) / 2 is uniform. Its arms cover one
forest, zero weights, probit, two forests sharing k and a scale of 1e200,
past which k^2 is not a double; each is tested by Kolmogorov-Smirnov at p
1e-4. The gate fails a draw counting two leaves too many where the sum of
squares is 0, and one that leaves k at Inf under the 1e200 scale. Four more
arms, `halfcauchy()` on k from an ordinary k, from Inf and from Inf on two
forests sharing k, and `halft(3, )` on the sd, read k's draw at the leaves the
sweep drew, whose distribution given the k before is one integral over the
draw's second variable; they fail where that variable's rate or shape is wrong.
Quick mode is about 20 seconds.

    Rscript benchmarks/R/k-draw-exact.R quick

split-probs-exact is the gate for a zero split probability: one tree over two
0/1 columns, each used up below a split on it, and a third of probability
zero that carries most of the signal, whose posterior over the nine trees left
is enumerated with no growth where no column of positive probability is left.
It compares the split-count classes and the fitted means, and fails on any
split on the third column. The `vars` arm leaves the third column out by a
column list instead and is held to the same enumeration. A sampler that
proposes the first available column where none of positive probability is
left misses by hundreds of standard errors. Quick mode is about a second an
arm and bounds each of 10 z statistics at 4.5, a false failure once in 5400
fresh seeds for a correct sampler.

    Rscript benchmarks/R/split-probs-exact.R quick vars

dart-exact is the gate for `dart()`, where a split takes its column from those
that can still split at the node, by weights drawn with the trees. It lists every
tree over two yes/no columns and a factor of three levels, with rows in 7 of their
12 cells, and works out the posterior of the trees, the weights and their
concentration alpha by quadrature. Four arms: `rule` (one tree; two; two beside
two constant columns, rho given), `constraint` (`interactions()` with a maximum
order of 2 and of 1; two blocks), `prior` (the sampler's own prior draw, five
trees) and `large` (one tree on binomial rows of large totals). Each of 1,000
short chains starts at its own exact draw, and the spread of the chains gives the
standard errors, bounded at |z| 4.5 on 150 reads. A sampler that draws the weights
as if every column could split at every node misses in all seven designs of the
first three arms, by 12 to 512 standard errors. Quick mode is about 2 minutes;
`check` also holds each exact answer to a finer quadrature and to weighted draws
of the prior, as full mode always does. fresh-latents-exact.R has a `dart()` part
too: one logistic tree against its exact posterior, with latents drawn afresh and
with latents that may be kept.

    Rscript benchmarks/R/dart-exact.R quick
    Rscript benchmarks/R/dart-exact.R quick check rule

probit-k-scale-exact is the gate for the probit rescaling step and the
logistic collapsed rescaling move: one frozen
tree under probit with k ~ chi(1.5, 2), whose posterior of k and leaf means are
exact by one quadrature a leaf, on four arms (every leaf separated, none, an
offset, a mask), and three arms of two frozen single-tree forests with no basis
sharing one drawn k, the second a stump integrated in an outer quadrature: alone,
beside a held factor stump the step reads as offset, and with a user offset;
and two where a sharer leaves by `$setForest(f, sd = )` before the run, its stump
then read as offset beside those left at their creation parts. It bounds
P(k < q) at the exact deciles and the unseparated leaves' means at |z| 4.5, and the separated arm's batch-means error of P(k < q) at
0.01 in full mode (0.014 quick), which a sampler without the step does not
meet, so a step that silently declines fails. Under logistic the same tree
runs five arms (the four and counts 1 to 3 as weights) and the first two
sharer arms, against the logistic distribution function and a leaf scale read
from the sampler, the separated arm's error bounded at 0.0034 full and 0.0068
quick, read on arm64 between the move's errors and those without it. It cannot
see k left unscaled after a correct draw; the engine's mapping tests catch
that. Under each link three more arms put a half-Cauchy on k (separated leaves
and mixed) and a half-t of 3 degrees of freedom on the sd (mixed), with that
prior in the quadrature and no bound on the batch-means error.
Quick mode is about 10 minutes for both links (6 of them logistic),
full about 25.

    Rscript benchmarks/R/probit-k-scale-exact.R quick

bd-balance takes a second arm, `zeroweight`, which the workflow runs beside
the first: the same enumeration under a weight vector that zeroes two adjacent
cells, installed on whatever tree the chain has grown, against the exact
posterior in which a leaf of only zero-weight rows is legal and scores nothing.
A third, `zerocreate`, is the same gate with the weights given at creation and
the zeroed cells' response 3 higher, so the exact posterior calibrates against
the range of the rows in the likelihood, which a sampler that read every row
misses.

    Rscript benchmarks/R/bd-balance.R quick zerocreate

negbin-exact runs seven arms: the shape drawn on counts of size 5, of size 0.4
(its posterior below 1), with rows standing for 1 to 3 rows each and on Poisson
counts (its posterior up the prior's tail); the shape held at 5 and at 0.6; and a
held shape with 4 rows in of 25 a cell and the rows out 30 higher, left out by
0/1 weights at creation. The reference takes its likelihood and its center over
the rows in, and the gate also requires the fit to miss the reference whose
center is over every row.

    Rscript benchmarks/R/change-balance.R        # full
    Rscript benchmarks/R/change-balance.R quick  # fast smoke

A row of a large total (its count plus the shape, or its trials, times its
weight) takes gamma latents, given which a sweep of the trees is one block, kept or
refused by a ratio. At the shipped settings a refusal is rare and a fault in what
it does would hide, so the arms that hold these rows to an exact posterior have
every row take the latents, whatever its total, by normals made worse until 4 to 9
blocks in 10 are refused (`dbarts:::setGammaRowTestSettings`), which leaves the
posterior what it was; an arm whose share is outside those limits fails. The arms
are `large` of six gates and one more arm of three:

- negbin-exact `large`: the seven arms above, and five on counts of a large mean, on
  a shape of 1e6, both also at the shipped normals, and with the least total amid the
  rows';
- logistic-reference `large`: one tree under every kind of move, and three trees of
  one leaf each, which a sweep in one fixed order gets wrong;
- probit-k-scale-exact `large`: k after a refusal, with an offset, a mask and counts,
  and, at the shipped normals, k where every leaf's rows are of one kind, which
  fails where more than 1 block in 10 is refused;
- level-shift-exact `logistic large`: the level move ahead of the block;
  `logistic-latent large`: a larger sampler that conditions on the draw's latents,
  drawn after the move and the block, which an engine that hands back the normals'
  precisions misses by 39 to 675 standard errors;
- multinomial-exact `large`: the arms of grouped counts, of a category offset and
  of the level move, a block a category. Sweeps that a refusal does not turn miss
  the first two by .05 and .10 in the probabilities, 4 and 8 times the tolerance;
- bcf-latent-exact `large`: two forests of one tree each on four binomial rows, their
  amplitudes held, then either's drawn, then both, a block for each forest's trees and
  one for each forest's amplitudes. A ratio taken from the fits that the rows were
  drawn at misses in every mode, by 20 or more standard errors, and one step for both
  forests' amplitudes in the last alone, by 94;
- linear-exact, monotone-reference and dart-exact: a linear leaf, a monotone tree,
  whose moves and leaves are drawn in reverse in a sweep back, and `dart()`.

    Rscript benchmarks/R/negbin-exact.R quick large

frequency-exact is the gate for frequency weights (docs/plans/frequency-weights.md,
S7). Seven arms hold a weighted fit to the fit on its rows written out, draw for
draw over 300 sweeps within 1e-12: gaussian, a linear leaf, two forests (the
second on a factor basis, within 1e-10), useQuantiles with fewer cuts than
unique values, a variance forest, nbinom at a fixed whole shape, and
multinomial; an eighth holds cbind(k, f) at a row weight to its two adjacent
logistic rows of counts within 1e-12. Three are in
distribution, at |z| 4.5 by batch means: sigma on one leaf at real weights
against its exact posterior, Student-t's nu on fixed residuals at whole, real
and zero counts against the grid's exact probabilities, and Student-t against
its expanded rows by Welch z on the fits, sigma and nu. Quick mode takes about
4 seconds, full about 20; each arm takes its name.

    Rscript benchmarks/R/frequency-exact.R quick sigma nu

.github/workflows/exact-gates.yaml runs all of them in `quick` mode, nightly
and on a pull request that changes C or C++ code or a gate (one install a job,
as many gates at once as the machine has cores, one ::error:: per failing gate); dispatch it
with mode=full for the long grid. exact-gates-weekly.yaml runs the full mode of
every gate here weekly on a longer limit, reading the gate list and every arm
list from exact-gates.yaml and running the monotone enumeration gate in full
beside it (bcf-latent-exact stays quick, with `refine`). bcf-latent-exact and
forest-prior-exact check the grids of their exact answers against ones of half
the points in `quick` mode and against finer ones in full mode or with
`quick refine`, which a change to either gate's oracle runs once. The longest gates and arms are spread
over three further jobs of exact-gates.yaml. exact-gates.yaml also carries the two `--cross-host`
compares, outside that list: the baselines are recorded at full settings and
the settings guard refuses to compare them against a `quick` run. Contrast the
STATISTICAL gates (sbc.R, equivalence.R z-mode), which can false-alarm at the
nominal level and run on no pull request.

## R/sbc.R - simulation-based calibration

sbc.R draws theta0 from the sampler's own prior, simulates data, refits and
ranks theta0 among the posterior draws; ranks are uniform for a calibrated
sampler. .github/workflows/sbc.yaml runs a matrix of arms, M = 84 functionals,
each band at alpha = 0.05 / 84, so a correct matrix is green about 95% of the
time. It is a statistical test: it runs on a schedule and by hand, never on a
push.

The probit-k arm draws k under chi(1.5, 2) and ranks it beside the other
functionals. k is flagged when its ecdf difference leaves the band or its
chi-square p (20 bins over the 100 ranks 0 to 99) is below the band's alpha,
6e-4: k is tested by two rules, while M stays 84. Detection floor, at
R = 600, L = 99, thin 700: an error of one half in the shape of the k^2
conditional (a missing Jacobian, a leaf too many, the prior's df off by one) is
flagged about 80% of the time; an error that scales with the number of leaves
(every k draw 5% high) is flagged at R = 50. Smaller errors pass.

With the probit rescaling step k mixes fast enough that at thin 700, after a
10,000-sweep burn, every dataset of the arm keeps about 50 or more effective draws of
the 99 kept (fewest 49 to 55 on the mixing census by two estimates), so the arm
is read as any other: k's end bins near 30 and its chi-square p meaningful.
Before the step a correct sampler flagged this arm about one run in three
(docs/design/probit-k-calibration.md).

By hand: `schedule` fires from main, the default branch, and a dispatch
runs from any branch the file is on. No push starts the matrix, one that changes
sbc.yaml included; run

    gh workflow run sbc.yaml

and read each job's report in the log of its "Run the SBC calibration check"
step (`gh run view <id> --log`, or the job's page). Green is the band verdict,
not the reading: for every arm look at the chisqP column. Of the 84 functionals expect about four
under 0.05 and one under 0.01 (they are not independent, so read nine or more
under 0.05, or any under 6e-4, as a finding to look at); discrete-selfcheck
must be green. The probit-k job takes
67 minutes on the laptop and up to twice that on the runner.

The frequency arm is run by dispatch, outside the matrix and its M: a gaussian
fit at real weights, Uniform(0.5, 2), whose theta0 draws sigma from the prior
tilted by the frequency likelihood's factor (sigma^2)^(-(W - n+) / 2), W the
weights' total and n+ the rows of positive weight, and y0 at sd sigma / sqrt(w)
(sbcFrequencySigmaDraw), so its ranks are uniform when the sampler reads the
weights as counts; the self-check reads the tilted draw's median. Each
functional is read at its own 5% band. At R = 200, L = 200, thin 30 it takes
about 11 minutes on the laptop.

    Rscript benchmarks/R/sbc.R frequency 200 200 30

## R/probit-k-mixing.R - k's mixing under probit (measurement, not a gate)

How fast k mixes under probit with the rescaling step: `census` gives k's and the average fit's integrated autocorrelation time over the SBC
probit-k arm's prior-drawn datasets (the arm's start, 30,000 sweeps of burn-in
and 200,000 recorded, about 25 seconds a dataset), `truth` the start-from-truth
drift of log k at R replications (2000 take about 5 minutes), `summarize` the
tables. Findings, the step-off figures included: docs/design/probit-k-scale-move.md.

    Rscript benchmarks/R/probit-k-mixing.R census 1 50 out-1.rds
    Rscript benchmarks/R/probit-k-mixing.R truth 19 2000 truth.rds
    Rscript benchmarks/R/probit-k-mixing.R summarize out-1.rds truth.rds

## R/constant-*.R - the engine-constants sweeps (measurement, not gates)

One script per fixed engine constant (docs/design/engine-constants.md), named
after the constant it measures: constant-categorical-cap,
constant-linear-leaf-covariates, constant-perturb-width,
constant-testfit-parallel-cutoff, constant-predict-parallel-cutoff,
constant-sparse-density-threshold, constant-person-period-rows and
constant-xint-caps. Each prints a table, takes `quick` for a smaller grid, and
has no baseline and no pass/fail exit.

    Rscript benchmarks/R/constant-predict-parallel-cutoff.R quick

Run the timing ones on a quiet machine, one at a time. constant-perturb-width
sets the window by `dbartsControl(n.perturb.cuts = )`, sweeping 1, 2 and 4 or
the one `width=<w>` names. The xint sweep is a probe of what each channel does
at its cap, not a timing run.

## R/move-census.R - the move census (measurement, not a gate)

Stage 0 of the tree-mixing falsifier (docs/design/tree-mixing-proposals.md
section 6.1): per-move acceptance on both denominators, the log-likelihood
difference among rejected structural proposals, change acceptance by node
depth, and the acceptance a same-variable cut move would have had at a
schedule of cut displacements. It reports; it never fails.

Unlike everything else here it needs a SPECIAL BUILD, because the records
come from scaffolding in the move kernels that compiles only under
-DBARTCORE_MOVE_CENSUS. The script's header carries the install commands and
the record format; the flag rides CPPFLAGS through R_MAKEVARS_USER and the
build goes to a private library, so the ordinary one is untouched.

    Rscript benchmarks/R/move-census.R                 # run, then summarize
    Rscript benchmarks/R/move-census.R summarize DIR   # existing files

## R/log-gamma-mixture.R - the mixtures behind the rows of large totals (a generator)

Writes src/bartcore/log_gamma_mixture.hpp, the mixtures of normals close to the
density of the log of a gamma variable, and prints how far off they are. For
each shape a it gives, under the density f, the sd of log(f / g) and the
greatest |log(f / g)| the script looks at, and the mixture's mean precision
over that of f. Rerun it only to change the table; a new one moves the draws of
the rows that use it and no posterior.

    Rscript benchmarks/R/log-gamma-mixture.R           # under a minute

## The x86 leg

The development machine is arm64 macOS, which masks Linux and x86 bugs:
a Linux-only build break, a CPUID-misdetected AVX2 kernel and an ABI
mismatch segfault each surfaced first on an x86 box and nowhere on
macOS. That is why the leg was introduced, and an engine landing used to
take one as a gate: tests/cpp plain and under ASAN, the full tinytest
suite, the equivalence trio. CI now covers each of those on Linux
(dec-B769): check-standard builds and tests on four Ubuntu R versions
(the Linux build break and the ABI mismatch, which are build and link
failures), sanitizers.yaml runs the whole suite instrumented, the
cpp-leak job in cpp-tests.yaml runs tests/cpp under ASAN and UBSAN with
the leak sanitizer, equivalence.yaml runs the z-mode compare on Ubuntu and exact-gates.yaml the bcf and multinomial cross-host compares (the
kernel dispatch, since test-simd.R is bitwise across dispatch levels on
the runner's CPU). So an engine landing takes GitHub's checks instead,
some on its pull request and the rest nightly; see docs/plans/README.md, CI.

The box is for what CI cannot give:

- timings (bench-sampler and the like), which need a quiet machine and a
  known core count;
- a new SIMD kernel, which has to run on the box's own CPU: the runners
  all have AVX2, so a kernel for another level is exercised only there;
- a statistical reading that must be taken on x86, such as a mixing
  bound read on both machines.

The x86 host itself is local to the development environment and is
described nowhere in the tree; the pattern below assumes an ssh-reachable
x86-64 Linux box with R, the compilers and valgrind installed, and a
private library per run. Check its load before any timing run, and
never assume a core count: threading benches saturate at the physical
cores and regress past them.

Working pattern: ship the source (rsync excluding .git, or `git archive`
of the exact sha when the local tree is dirty), install with
`R CMD INSTALL --preclean -l ~/rlib-<tag>` into a private library, set
`R_LIBS=~/rlib-<tag>` on every R invocation, then run the timing, kernel
tests or reading the visit is for (for a kernel, tests/cpp and the full
tinytest suite there too).

Expected verdicts when the suite is run there: tinytest FAILURES == 0 (test-simd.R is bitwise
across dispatch levels 0/2/5/7/8 within that host; gate on failures, not
the total count, which differs from arm); on the shipped build every
equivalence scenario reports "max |z|" rather than "identical draws"
against an arm64-recorded baseline and passes in statistical mode
(docs/architecture.md, "Reproducibility contract"); the reference build
is where cross-ISA bitwise reproduction is asked for. Timing runs need
the host idle (`/proc/loadavg` first). Sanitizer binaries may need
`setarch $(uname -m) -R` on hosts with high ASLR entropy.

## tests/cpp - bartcore component tests

C++-level exact tests of the new engine's math against independently coded
references, plus end-to-end smoke runs:

    cd tests/cpp && make run

`make && ./test_bartcore model` compiles and runs one suite, by the start of its
name, and several names run several; a name no suite has exits 2 and lists them. The tests compile when
test_bartcore starts, with the flags of the last make, so `make` alone does not
show that they compile, and a `timeout` around test_bartcore covers the compile
too. An edit made during the compile may be in some objects and not others; the
next run recompiles those. A source that does not compile stops it with exit
code 2. It compiles two files at a time, or as many as MAKEFLAGS says
(`MAKEFLAGS=-j8 ./test_bartcore`). test_bartcore is a script; a debugger takes
the program it built, `./suite-model` or, for every suite, `./suite-all`.

The samplers are compiled once, in engine.cpp (engine.hpp lists them). A new
suite is a file `test_<suite>.cpp` named in the Makefile, a declaration in
common.hpp, a call in main.cpp under the same name, and its name in one of the
two lists of the cpp-leak job (cpp-tests.yaml).

Three slow suites run only when named, for their cost: the freed rows' small
shapes (about 1.5 core-hours), capped K (about 1.75) and the band below the
mean draw (about 0.1), each on its own core:

    ./test_bartcore slow-pgsmall
    ./test_bartcore slow-pgcapped
    ./test_bartcore slow-pgband
