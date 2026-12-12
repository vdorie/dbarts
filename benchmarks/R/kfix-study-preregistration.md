# Pre-registration: the fixed-truth study of logistic BART's collapsed k-rescaling step

Written 2026-12-12, before any main fit. The main fits run the harness at this file's commit (kfix-study.R,
kfix-study-data.R and the three files they source); every output records that commit and the md5 of each file.
The design is the one the maintainer chose on 2026-12-11 (dec-B904; 12 cells, 200 replications a cell, equal
running time, both arms on each data set). This file fixes what the harness review asked to be named before results
exist, and restates nothing else.

## The run

- 12 cells: IHDP at Hill's 747, IHDP's randomized 985 subsampled to 747, ACIC 2016 settings 31 and 25 at 1,000 of
  4,802 rows, each under three regimes (CS: rate .30, signal 2.5; RM: .05, 1.0; CM: .30, 1.0). Replications 1 to
  200 a cell, seeds from the harness's named tags; no replication past 200.
- Two arms on every data set: the step on (500 draws a chain) and off (the cell's shippedDraws of the timing table,
  517 to 543 draws a chain), at equal outcome-fit time. The arm without the step is also read on each chain's first
  500 draws (the prefix), beside the comparison, not as it.
- Each fit is checked as it lands, and a failure stops the run: the library stamp is the arm; the draws a chain are
  the arm's; the prefix is present only in the arm without the step, at 500 draws; k's layout is the package's own;
  the data match the truths table; an independent rescoring matches every stored reading; the two arms' propensity
  scores are equal. A known-answer test of the scorer runs before any fit. A fit bartc cannot run, or whose draws
  are not finite, is stored and counted, not stopped on.

## Estimands and measures

As the design's sections 4 and 5 set them, with one change made before any main fit: ACIC's subgroups add the six
largest levels of x_21 (J, I, L, F, H, K, about 31 to 533 units of 1,000). x_21 is the factor whose largest level
is the smallest share of the 4,802 rows (53 percent, against 72 for x_24 and 98.5 for x_2). The groups of x_2, the
k study's first factor, are kept for comparability: x_2 = C holds a median of 985 units, a near copy of the sample
average, and its other levels a median of 6 to 8 units where present. Readings on x_2's groups are reported as such.
IHDP's eight subgroups are as designed.

No rule decides the result (dec-B624): the report sets out paired differences, step minus no step, with their Monte
Carlo SEs, and the maintainer decides.

## Sensitivity readings, named now

Each is computed from the stored outputs (per-unit intervals and means, p0, p1, z and y are stored for every fit).
Each is reported beside the main reading, not instead of it.

1. Without the saturated data sets: the cell readings again, dropping every data set with under half its units
   interior (both true probabilities in [.01, .99]). From the truths table this drops 4 of 2,400 cell data sets,
   all in the CS cells of ACIC: setting 31 replications 37 and 131, setting 25 replications 105 and 124. Both arms
   of a dropped data set are dropped.
2. Interior units only: individual-effect coverage (90 and 95 percent), interval width, RMSE and bias of the
   posterior mean, and the wrong-sign share, each over the fit's interior units only. Units outside [.01, .99]
   carry truths the sampler can barely score; this matters most in ACIC CS, where the interior share is lowest
   (setting 31: median .86, 10th percentile .79; setting 25: .88 and .82) and posterior k is lowest.
3. Setting 25 by its low-propensity share: the acicIncomplete cells' readings split at the median, over the 200
   data sets, of the share of units with true propensity below 0.001 (lowE, stored per fit; median 0.093, range
   0.005 to 0.52, from the truths table). Data sets at or below the median form one half, those above it the other.

## The look at 100

One look, after replications 1 to 100 of every cell, for faults and spreads only (the design's 6.3). It reads, per
cell: failed and non-finite fits; warnings; the achieved time ratio, the median over the pairs of the outcome
fit's seconds with the step over without it, over the pairs where both fits ran (amended before any main fit,
after the review), a fault if it is off 1 by more than 2 percent; the generator, through
the per-fit truths check; the paired sds of individual-effect 90 percent coverage and of the sample average's 90
percent cover, against 1.5 times the design's spreads (0.034 and 0.165), which restate the precision and are not a
stop; and posterior k per arm, which gives the ACIC premise table the design's 2.3 could not. It also counts fits
that ran near the host's 02:00 backup.

It reads no coverage, error or bias mean of either arm and no difference between the arms. Unless a fault shows,
replications 101 to 200 run unchanged. A cell with a fault is fixed and rerun on fresh seeds named before the rerun.

## Reported as stated before results

- The simultaneous 90 percent band over a fit's individual effects is reported per arm as a rate, with an exact
  binomial interval and the share of fits where it collapsed to the draws' range; it is not a comparison. The
  smoke found it held in 1 of 72 fits.
- Both arms under-cover individual effects at these truths (the smoke: .34 to .81 pointwise at 90 percent); the
  report says so, and the comparison is the paired difference.
- The report's account of what the study reaches is written from the main fits' k, not from the design's 2.3 table,
  whose ACIC figures came from covariates passed as a character matrix.
