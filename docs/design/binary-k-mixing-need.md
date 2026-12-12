# Does k have to move fast? The finding

The study asked whether the shipped sampler, which moves the leaf scale k slowly in binary fits, gets interval
coverage wrong at the default length, and whether the error is k's. Every figure below is a Monte Carlo estimate
from the study's stored fits: the coverage of a nominal 90 percent interval, or a difference in coverage, written
as estimate (standard error), with a 95 percent interval beside it. A grouping marked "chosen after the data,
descriptive" was picked with the results in view; it describes where an effect sits and tests nothing.

## 1. Summary

- **Under logistic, where the signal is strong, the shipped sampler's intervals are too narrow, while the fit
  told the true k comes close to 0.90.** In small samples with strong signal, interior probabilities cover 0.872 (0.006) against the
  told fit's 0.894 (0.004): shipped minus told is -0.022 (0.005), 95 percent interval -0.031 to -0.013. Near 0 or 1
  the same difference is -0.125 (0.014) there, -0.192 (0.028) near separation and -0.079 (0.021) for rare outcomes
  at 500 rows. The collapsed move, which rescales k and the leaves together, closes these gaps: across all 21
  logistic probability readings, no interval for move minus told lies below zero.
- **The gap sits in fits whose true k is small** (chosen after the data, descriptive). Under logistic, interior
  probabilities in replications with a true k under 1 read -0.063 (0.008) shipped minus told, against +0.007
  (0.002) at 1 or more. In the long runs, the shipped logistic sampler's k reaches below 0.05 (a cut chosen after the
  data, descriptive) in 2 of the 36 runs where the move's does; under probit, in 30 of 36. Probit has a rescaling step that moves k; logistic has none.
- **Under probit, the shipped sampler, the told fit and the move agree within about a point in the interior and on
  individual effects, and within noise on average and treated effects.** Subgroup effects are the exception for the move: move minus shipped
  reads -0.020 (0.007) at moderate prevalence and +0.019 (0.009) with propensity and weights. All three arms cover
  interior probabilities about 1 point under 0.90 pooled over rows (0.891 (0.003), 0.894 (0.002), 0.890 (0.003))
  and 1 to 2 points under per fit (0.879 (0.004), 0.884 (0.004), 0.879 (0.005)), so that shortfall is not k's; the told fit reaches 0.895 (0.005) per fit at ten
  times the length. Near 0 or 1 the told fit cannot separate k from the trees, since fixing k also turns off
  probit's rescaling step. There the move minus the shipped sampler reads at most +0.034 (0.014), 95 percent
  interval +0.007 to +0.062, near separation. That is the largest of nine such contrasts, chosen as the largest,
  so it carries selection; the other eight run from 0.000 to +0.013.
- **The largest miss is not k's.** Both samplers cover the contrasts of multiple treatments at 0.57 to 0.72 against
  0.90, on 10 replications of each design, and the move adds at most about 2 points.
- **In the bulk of use, long runs show small shortfalls.** Interior probabilities under logistic read 0.015
  (0.004), 95 percent interval 0.006 to 0.024, in moderate control over 6 passing long runs, and 0.013 (0.005),
  0.002 to 0.024, in the sampler loop over the 8 of 12 that passed; over all 12 of the sampler loop's runs, read
  after the data, 0.035 (0.013), with the move at 0.005. Bands read more: the overall band on multiple treatments'
  null design reads 0.048 (0.008) under logistic.
- **Stopping early did not bend the estimates.** Replaying the study's staged stopping on its stored replications
  moves no estimate by more than 0.6 of its own standard error, and the intervals need no widening for it.
- The finding opened the pricing of the move, a separate plan (section 12).

## 2. What was measured

**Calibration.** In each regime the truth is drawn from the model's own prior, so a sampler that reaches the
posterior covers at 0.90 on average over replications. Three fits run on each replication at the default length:
the shipped sampler; a companion *told* the true k, holding k fixed with the same tree moves and length; and the
collapsed *move*, which rescales the leaves and k together. Shipped minus told reads how much of a shortfall
getting k right would close with today's tree moves; move minus told checks the move. Coverage is pooled over the
rows of a replication and then over replications, as the study fixed in advance. Coverage per fit, each
replication counted once, is a weighting added after the data; it is given beside the pooled figure where the two
differ. Any weighting by the data keeps an exact sampler at 0.90, so neither is privileged. Rows are labeled near 0 or 1 when their probability, as the data
estimate it, falls outside 0.01 to 0.99, and interior otherwise.

**Long runs.** For simulated, designed and real data alike, a default interval is also scored against a long run:
16 or 20 chains of up to 20,000 sweeps, half from the shipped sampler and half from the move. The *shortfall* is
0.90 minus the share of the long run's draws inside the default interval. A long run passes acceptance when its
two halves agree and its precision checks hold. The study read only passing runs. The reading over every run was made
after the data: for each regime and estimand it scores every run against one half, whichever of the shipped and
move halves gives the larger mean shortfall over all of that regime's runs (the worse half).

**Errors and intervals.** Standard errors come from a bootstrap of 4,000 resamples over replications, with the
study's binomial floor for estimands that have one value a fit. Where the study stored none (the told fit and the
move against 0.90, and move minus shipped) they are computed over replications from the same per-replication
records by the delta method, and for estimands with one value a fit the same binomial floor applies to the told
fit's and the move's errors. The told fit's errors at the default length come from that one source everywhere in
this document, appendix A included. Calibration intervals are the estimate plus or minus 1.96 standard errors;
long-run intervals use Student's t on the number of runs less one. This is how published sampler comparisons
report: each sampler's coverage against nominal with its Monte Carlo standard error (Morris, White and Crowther
2019), sampler against sampler on the same replications (Hahn, Murray and Carvalho 2020; He and Hahn 2023). The
plan used 2 points of coverage as the size a user would notice; that mark is ours, has no published source, and no
reading below rests on it.

**Regimes.** Real covariates throughout: near separation; rare outcomes at 500 and at 10,000 rows; small samples
with strong signal; many predictors; moderate control; treatment effects at moderate and rare prevalence;
propensities near positivity used as weights; stan4bart with birth states (twins data) and with census regions; and
the sampler loop, where 30 percent of outcomes are imputed every sweep. Multiple treatments, a weighted effect and
real datasets have no drawn truth and read on long runs alone. Tier 1 is the bulk of use, tier 2 common in health
data and tier 3 niche, as the plan weighs them.

## 3. Logistic probabilities

Coverage of nominal 90 percent intervals at the default length, pooled over rows, every logistic probability
reading:

| regime | estimand | replications | shipped | told the true k | the move | shipped minus told | 95% interval | move minus told | 95% interval |
|---|---|---|---|---|---|---|---|---|---|
| small samples, strong signal | interior probability | 361 | 0.872 (0.006) | 0.894 (0.004) | 0.893 (0.005) | -0.022 (0.005) | -0.031 to -0.013 | -0.001 (0.004) | -0.009 to +0.007 |
| small samples, strong signal | probability near 0 or 1 | 400 | 0.764 (0.015) | 0.890 (0.005) | 0.893 (0.008) | -0.125 (0.014) | -0.152 to -0.099 | +0.003 (0.008) | -0.013 to +0.019 |
| small samples, strong signal | band on probabilities | 240 | 0.696 (0.030) | 0.833 (0.024) | 0.867 (0.022) | -0.138 (0.030) | -0.196 to -0.079 | +0.033 (0.023) | -0.011 to +0.078 |
| near separation | interior probability | 77 | 0.838 (0.014) | 0.897 (0.008) | 0.896 (0.009) | -0.059 (0.012) | -0.082 to -0.035 | -0.001 (0.006) | -0.012 to +0.011 |
| near separation | probability near 0 or 1 | 100 | 0.691 (0.030) | 0.883 (0.012) | 0.899 (0.015) | -0.192 (0.028) | -0.247 to -0.137 | +0.015 (0.011) | -0.007 to +0.038 |
| near separation | band on probabilities | 75 | 0.533 (0.058) | 0.733 (0.051) | 0.760 (0.050) | -0.200 (0.054) | -0.306 to -0.094 | +0.027 (0.062) | -0.095 to +0.149 |
| rare outcomes, 500 rows | interior probability | 91 | 0.894 (0.013) | 0.884 (0.009) | 0.908 (0.012) | +0.010 (0.016) | -0.021 to +0.041 | +0.024 (0.012) | +0.000 to +0.048 |
| rare outcomes, 500 rows | probability near 0 or 1 | 100 | 0.811 (0.022) | 0.891 (0.006) | 0.915 (0.010) | -0.079 (0.021) | -0.120 to -0.039 | +0.024 (0.011) | +0.003 to +0.046 |
| rare outcomes, 500 rows | band on probabilities | 100 | 0.740 (0.044) | 0.840 (0.037) | 0.870 (0.034) | -0.100 (0.049) | -0.196 to -0.004 | +0.030 (0.041) | -0.051 to +0.111 |
| rare outcomes, 10,000 rows | interior probability | 40 | 0.919 (0.007) | 0.906 (0.006) | 0.917 (0.007) | +0.013 (0.003) | +0.007 to +0.019 | +0.011 (0.002) | +0.006 to +0.016 |
| rare outcomes, 10,000 rows | probability near 0 or 1 | 40 | 0.849 (0.029) | 0.840 (0.030) | 0.857 (0.029) | +0.009 (0.005) | -0.001 to +0.019 | +0.016 (0.004) | +0.009 to +0.024 |
| rare outcomes, 10,000 rows | band on probabilities | 40 | 0.675 (0.074) | 0.650 (0.076) | 0.725 (0.071) | +0.025 (0.056) | -0.085 to +0.135 | +0.075 (0.055) | -0.033 to +0.183 |
| many predictors | interior probability | 46 | 0.887 (0.008) | 0.889 (0.006) | 0.902 (0.006) | -0.002 (0.006) | -0.014 to +0.010 | +0.012 (0.005) | +0.002 to +0.023 |
| many predictors | probability near 0 or 1 | 36 | 0.829 (0.037) | 0.874 (0.010) | 0.866 (0.026) | -0.045 (0.030) | -0.105 to +0.014 | -0.008 (0.020) | -0.046 to +0.031 |
| many predictors | band on probabilities | 50 | 0.700 (0.065) | 0.740 (0.063) | 0.760 (0.061) | -0.040 (0.075) | -0.188 to +0.108 | +0.020 (0.062) | -0.102 to +0.142 |
| moderate control | interior probability | 50 | 0.907 (0.006) | 0.905 (0.005) | 0.914 (0.005) | +0.002 (0.004) | -0.006 to +0.011 | +0.009 (0.004) | +0.002 to +0.016 |
| moderate control | probability near 0 or 1 | 32 | 0.862 (0.018) | 0.897 (0.010) | 0.906 (0.012) | -0.035 (0.016) | -0.066 to -0.004 | +0.009 (0.009) | -0.008 to +0.026 |
| moderate control | band on probabilities | 50 | 0.880 (0.046) | 0.840 (0.052) | 0.840 (0.052) | +0.040 (0.055) | -0.068 to +0.148 | +0.000 (0.042) | -0.083 to +0.083 |
| sampler loop | interior probability | 100 | 0.892 (0.006) | 0.903 (0.004) | 0.902 (0.005) | -0.010 (0.005) | -0.020 to -0.001 | -0.001 (0.004) | -0.010 to +0.008 |
| sampler loop | probability near 0 or 1 | 73 | 0.816 (0.039) | 0.896 (0.010) | 0.903 (0.010) | -0.079 (0.032) | -0.142 to -0.017 | +0.007 (0.014) | -0.021 to +0.035 |
| sampler loop | band on probabilities | 100 | 0.790 (0.041) | 0.870 (0.034) | 0.880 (0.033) | -0.080 (0.045) | -0.167 to +0.007 | +0.010 (0.039) | -0.067 to +0.087 |

The shipped sampler falls behind the told fit in the regimes with strong signal and near 0 or 1; the move tracks the
told fit or covers a little more everywhere. Pooled over every logistic replication, interior probabilities read 0.900 (0.004) shipped,
0.901 (0.003) told and 0.908 (0.004) the move, but per fit 0.854 (0.006), 0.891 (0.004) and 0.896 (0.004). Per fit, shipped minus told is -0.037 (0.005)
overall, whose pooled figure is -0.001 (0.002), -0.037 (0.007) in small samples, -0.116 (0.024) near separation and -0.046 (0.022) for rare outcomes at
500 rows, whose pooled figure is +0.010 (0.016).

In small samples the interior reading went on from 100 replications to 400 under the study's staged rule (95, 266 and
361 of them with interior rows in the three spans below). The first 100 replications read -0.034 (0.009) shipped minus told; replications 101 to 400 alone read -0.019 (0.006); all 400
read -0.022 (0.005). Per fit the same three read -0.040 (0.015), -0.036 (0.007) and -0.037 (0.007).

In the sampler loop, tier 1, interior probabilities read -0.010 (0.005) shipped minus told pooled, 95 percent
interval -0.020 to -0.001, and -0.019 (0.008) per fit, with the move at -0.001 (0.004). Bands on probabilities miss
under the move too (0.760 (0.050) near separation) because the told fit misses as well (0.733 (0.051)).

Near 0 or 1 at 50 or fewer replications (rare outcomes at 10,000 rows, many predictors, moderate control), the
intervals here are too short: replaying those readings on their stored replications, a 95 percent interval for
the shipped sampler's coverage contained the value of the full stored set in 0.70 to 0.91 of replays, and one for
shipped minus told in 0.88 to 0.93. The small count, not the stopping, is the cause (section 11). Read those rows
as rough.

## 4. Probit

The same readings under probit. The last two columns are the shipped sampler against the told fit and the move
against the shipped sampler:

| regime | estimand | replications | shipped | told the true k | the move | shipped minus told | 95% interval | move minus shipped | 95% interval |
|---|---|---|---|---|---|---|---|---|---|
| small samples, strong signal | interior probability | 86 | 0.890 (0.010) | 0.889 (0.008) | 0.890 (0.009) | +0.001 (0.006) | -0.010 to +0.012 | -0.000 (0.003) | -0.007 to +0.006 |
| near separation | interior probability | 76 | 0.874 (0.010) | 0.877 (0.007) | 0.876 (0.009) | -0.003 (0.005) | -0.013 to +0.007 | +0.001 (0.005) | -0.008 to +0.011 |
| rare outcomes, 500 rows | interior probability | 82 | 0.884 (0.012) | 0.895 (0.009) | 0.877 (0.013) | -0.011 (0.009) | -0.028 to +0.005 | -0.007 (0.006) | -0.018 to +0.004 |
| rare outcomes, 10,000 rows | interior probability | 20 | 0.881 (0.008) | 0.878 (0.010) | 0.890 (0.009) | +0.003 (0.003) | -0.003 to +0.010 | +0.009 (0.005) | -0.000 to +0.017 |
| many predictors | interior probability | 87 | 0.891 (0.007) | 0.898 (0.005) | 0.890 (0.007) | -0.007 (0.005) | -0.018 to +0.003 | -0.001 (0.002) | -0.005 to +0.003 |
| moderate control | interior probability | 100 | 0.895 (0.005) | 0.898 (0.004) | 0.896 (0.006) | -0.003 (0.004) | -0.011 to +0.005 | +0.000 (0.001) | -0.002 to +0.003 |
| sampler loop | interior probability | 100 | 0.888 (0.006) | 0.896 (0.004) | 0.889 (0.006) | -0.008 (0.005) | -0.018 to +0.002 | +0.001 (0.001) | -0.002 to +0.004 |
| stan4bart, twins | interior probability | 100 (move 12) | 0.897 (0.005) | 0.896 (0.004) | 0.896 (0.009) | +0.001 (0.003) | -0.004 to +0.007 | +0.002 (0.002) | -0.003 to +0.007 |
| stan4bart, census regions | interior probability | 99 | 0.885 (0.007) | 0.895 (0.005) | 0.886 (0.007) | -0.010 (0.004) | -0.018 to -0.002 | +0.000 (0.002) | -0.004 to +0.005 |
| small samples, strong signal | probability near 0 or 1 | 100 | 0.877 (0.018) | 0.876 (0.009) | 0.886 (0.017) | +0.001 (0.016) | -0.030 to +0.031 | +0.008 (0.008) | -0.008 to +0.024 |
| near separation | probability near 0 or 1 | 100 | 0.797 (0.024) | 0.741 (0.028) | 0.831 (0.023) | +0.056 (0.021) | +0.015 to +0.097 | +0.034 (0.014) | +0.007 to +0.062 |
| rare outcomes, 500 rows | probability near 0 or 1 | 100 | 0.841 (0.018) | 0.819 (0.021) | 0.853 (0.018) | +0.023 (0.016) | -0.009 to +0.054 | +0.012 (0.016) | -0.019 to +0.043 |
| rare outcomes, 10,000 rows | probability near 0 or 1 | 20 | 0.818 (0.046) | 0.794 (0.048) | 0.830 (0.047) | +0.024 (0.007) | +0.011 to +0.037 | +0.012 (0.006) | +0.001 to +0.024 |
| many predictors | probability near 0 or 1 | 67 | 0.808 (0.031) | 0.815 (0.030) | 0.812 (0.030) | -0.008 (0.017) | -0.041 to +0.026 | +0.005 (0.015) | -0.025 to +0.035 |
| moderate control | probability near 0 or 1 | 83 | 0.875 (0.013) | 0.886 (0.007) | 0.877 (0.014) | -0.010 (0.011) | -0.032 to +0.011 | +0.002 (0.005) | -0.008 to +0.011 |
| sampler loop | probability near 0 or 1 | 86 | 0.891 (0.009) | 0.891 (0.006) | 0.899 (0.008) | +0.001 (0.008) | -0.015 to +0.016 | +0.007 (0.005) | -0.002 to +0.017 |
| stan4bart, twins | probability near 0 or 1 | 90 (move 11) | 0.899 (0.006) | 0.888 (0.008) | 0.884 (0.013) | +0.010 (0.006) | -0.002 to +0.022 | -0.000 (0.012) | -0.024 to +0.024 |
| stan4bart, census regions | probability near 0 or 1 | 100 | 0.862 (0.014) | 0.848 (0.016) | 0.875 (0.014) | +0.014 (0.011) | -0.007 to +0.035 | +0.013 (0.009) | -0.005 to +0.031 |

**Interior and effects.** Across regimes, shipped minus told runs from -0.011 to +0.003 in the interior and move
minus shipped from -0.007 to +0.009. Pooled over every probit replication the three arms read 0.891 (0.003), 0.894
(0.002) and 0.890 (0.003); per fit 0.879 (0.004), 0.884 (0.004) and 0.879 (0.005), with shipped minus told -0.005
(0.002) per fit. The 1 to 2 points under 0.90 per fit are shared by all three arms, so they are the trees' or the
model's, and they are what a user sees on the default link. On the 233 fits with a long told fit, ten times the
length moves the told fit per fit from 0.876 (0.007) to 0.895 (0.005), a climb of +0.018 (0.005), and pooled over
rows from 0.882 (0.005) to 0.894 (0.004), a climb of +0.012 (0.002); either way it points to the trees' cost at the
default length. Individual effects read 0.905 (0.008), 0.906 (0.008) and 0.902 (0.008) per
fit. Subgroup effects differ for the move: move minus shipped reads -0.020 (0.007), 95 percent interval -0.034 to
-0.006, at moderate prevalence and +0.019 (0.009), +0.001 to +0.037, with propensity and weights; the band on
individual effects at rare prevalence reads -0.090 (0.043), -0.174 to -0.006. These are 3 of the 28 move-minus-shipped
contrasts on effects and groups under probit, where about 1 or 2 would fall outside by chance (appendix C).

**Near 0 or 1, the told fit's blind spot.** Fixing k also turns off probit's rescaling step, so under probit the
told fit is not "the shipped sampler with k right". Near 0 or 1 it covers well below its logistic counterpart:
0.741 (0.028) against 0.883 (0.012) near separation, 0.819 (0.021) against 0.891 (0.006) for rare outcomes at 500
rows, 0.794 (0.048) against 0.840 (0.030) at 10,000 rows, and 0.815 (0.030) against 0.874 (0.010) with many
predictors. Shipped minus told there cannot show k's harm, and reads positive where the told fit is weakest
(+0.056 (0.021) near separation).

The contrast that remains is the move against the shipped sampler, both of which keep the rescaling step. The
largest of the nine is +0.034 (0.014), 95 percent interval +0.007 to +0.062, near separation; it is named because
it is the largest, so it carries selection, and an interval for the largest of nine contrasts covers less than its
nominal share. The other eight run from 0.000 to +0.013. Against 0.90, the shipped sampler covers 0.797 (0.024)
near separation, 0.841 (0.018) and 0.818 (0.046) for rare outcomes at 500 and 10,000 rows, and 0.808 (0.031) with
many predictors; the move covers 0.831 (0.023), 0.853 (0.018), 0.830 (0.047) and 0.812 (0.030). The told fit climbs
with length there (appendix A), which points to the trees; the shipped sampler and the move were not run longer in
calibration.

## 5. Treatment effects and groups

For individual effects, the average and treated effects, subgroups, ratio effects and the group and weighting
estimands, shipped minus told is within noise in 40 of 41 readings under both links (appendix C). The exception is
the log risk ratio for rare outcomes at 500 rows under logistic, +0.060 (0.030), 95 percent interval +0.001 to
+0.119; about 2 of 41 would fall outside by chance. Bands on individual effects are noisier and differ in both
directions under probit: -0.100 (0.039) with propensity and weights and +0.080 (0.037) at rare prevalence. Individual
effects per fit read 0.885 (0.012) shipped, 0.888 (0.011)
told and 0.893 (0.011) the move under logistic. stan4bart's group intercepts read 0.914 (0.008) with twins data and
0.879 (0.015) with census regions, shipped minus told +0.004 (0.004) and +0.009 (0.014). Inverse weights read 0.935
(0.003), over 0.90 because they are clipped at a propensity of 0.025 and 0.975: an exact interval on a clipped
quantity holds more than its nominal share (appendix A).

## 6. Multiple treatments

Scored against the designed truth, on 10 replications of each design and link (95 percent intervals use t on 9
degrees of freedom):

| design | link | shipped | the move | move minus shipped | 95% interval |
|---|---|---|---|---|---|
| first arrangement, moderate signal | probit | 0.627 (0.035) | 0.635 (0.029) | +0.008 (0.012) | -0.020 to +0.037 |
| first arrangement, near separation | probit | 0.721 (0.017) | 0.718 (0.017) | -0.003 (0.005) | -0.013 to +0.007 |
| second arrangement, moderate signal | probit | 0.609 (0.027) | 0.614 (0.023) | +0.006 (0.017) | -0.033 to +0.044 |
| first arrangement, moderate signal | logistic | 0.587 (0.032) | 0.611 (0.034) | +0.023 (0.007) | +0.007 to +0.040 |
| first arrangement, near separation | logistic | 0.697 (0.018) | 0.713 (0.018) | +0.016 (0.009) | -0.003 to +0.036 |
| second arrangement, moderate signal | logistic | 0.566 (0.040) | 0.582 (0.038) | +0.016 (0.008) | -0.002 to +0.034 |

This is the study's largest miss and rests on its fewest replications. A move that mixes k far faster changes it by
at most about 2 points, so it points to the trees and the model; no told fit exists here to say which. The
near-separation rows carry single-precision probabilities. Each of these designs failed its first long run, so
none has a long-run reading.

## 7. Long runs in the bulk of use

Tier 1 readings against long runs: the shortfall over passing runs, as the study read it, and over every run, each
scored against the regime's worse half (section 2; chosen after the data, descriptive). Positive means the default
interval holds less than 90 percent of the long run:

| link | regime | estimand | long runs passed | passing runs | 95% interval | every run, worse half | 95% interval  | the move, every run |
|---|---|---|---|---|---|---|---|---|
| logistic | moderate control | interior probability | 6 of 6 | +0.015 (0.004) | +0.006 to +0.024 | +0.016 (0.004) | +0.006 to +0.026 | +0.005 |
| logistic | sampler loop | interior probability | 8 of 12 | +0.013 (0.005) | +0.002 to +0.024 | +0.035 (0.013) | +0.006 to +0.065 | +0.005 |
| logistic | effects, moderate prevalence | average effect | 5 of 6 | +0.002 (0.003) | -0.007 to +0.011 | +0.002 (0.003) | -0.005 to +0.009 | -0.001 |
| logistic | effects, moderate prevalence | effect on the treated | 5 of 6 | +0.004 (0.003) | -0.003 to +0.011 | +0.004 (0.002) | -0.003 to +0.010 | +0.001 |
| logistic | effects, moderate prevalence | subgroup effects | 5 of 6 | +0.002 (0.002) | -0.004 to +0.009 | +0.003 (0.002) | -0.003 to +0.009 | -0.000 |
| logistic | multiple treatments, null design | unit contrasts | 4 of 4 | +0.003 (0.003) | -0.006 to +0.013 | +0.003 (0.003) | -0.007 to +0.014 | -0.005 |
| logistic | multiple treatments, null design | average contrasts | 4 of 4 | +0.003 (0.003) | -0.005 to +0.012 | +0.003 (0.003) | -0.006 to +0.013 | -0.003 |
| logistic | multiple treatments, null design | unit band | 4 of 4 | +0.005 (0.005) | -0.011 to +0.020 |  |  |  |
| logistic | multiple treatments, null design | overall band | 4 of 4 | +0.048 (0.008) | +0.022 to +0.075 |  |  |  |
| probit | moderate control | interior probability | 6 of 6 | -0.003 (0.003) | -0.011 to +0.005 | -0.003 (0.003) | -0.012 to +0.006 | +0.000 |
| probit | sampler loop | interior probability | 6 of 6 | +0.004 (0.003) | -0.005 to +0.012 | +0.004 (0.004) | -0.006 to +0.013 | +0.007 |
| probit | stan4bart, twins | interior probability | 6 of 6 | +0.002 (0.002) | -0.003 to +0.008 | +0.002 (0.002) | -0.003 to +0.008 | +0.002 |
| probit | stan4bart, twins | group intercepts | 6 of 6 | +0.002 (0.001) | -0.001 to +0.006 | +0.003 (0.001) | -0.000 to +0.006 | +0.001 |
| probit | stan4bart, twins | group sd | 6 of 6 | +0.002 (0.005) | -0.010 to +0.014 | +0.002 (0.005) | -0.011 to +0.016 | +0.001 |
| probit | stan4bart, census regions | interior probability | 9 of 24 | +0.008 (0.003) | +0.001 to +0.014 | +0.010 (0.003) | +0.003 to +0.017 | +0.007 |
| probit | stan4bart, census regions | group intercepts | 9 of 24 | +0.010 (0.005) | -0.002 to +0.021 | +0.031 (0.009) | +0.012 to +0.049 | +0.022 |
| probit | stan4bart, census regions | group sd | 9 of 24 | +0.004 (0.003) | -0.003 to +0.011 | +0.029 (0.008) | +0.012 to +0.046 | +0.024 |
| probit | effects, moderate prevalence | average effect | 6 of 6 | -0.001 (0.002) | -0.006 to +0.003 | -0.000 (0.001) | -0.004 to +0.003 | -0.002 |
| probit | effects, moderate prevalence | effect on the treated | 6 of 6 | +0.000 (0.002) | -0.004 to +0.005 | +0.000 (0.002) | -0.004 to +0.005 | -0.001 |
| probit | effects, moderate prevalence | subgroup effects | 6 of 6 | -0.001 (0.002) | -0.007 to +0.005 | -0.001 (0.003) | -0.008 to +0.006 | -0.001 |
| probit | propensity and weights | average effect | 4 of 6 | +0.002 (0.002) | -0.005 to +0.009 | -0.001 (0.003) | -0.008 to +0.006 | -0.001 |
| probit | propensity and weights | effect on the treated | 4 of 6 | +0.002 (0.002) | -0.004 to +0.008 | -0.002 (0.003) | -0.009 to +0.006 | -0.000 |
| probit | propensity and weights | subgroup effects | 4 of 6 | +0.000 (0.001) | -0.003 to +0.003 | -0.002 (0.002) | -0.008 to +0.004 | -0.003 |
| probit | propensity and weights | propensity | 4 of 6 | +0.003 (0.001) | -0.001 to +0.006 | +0.029 (0.026) | -0.036 to +0.095 | +0.015 |
| probit | propensity and weights | inverse weights | 4 of 6 | -0.031 (0.005) | -0.048 to -0.015 | -0.039 (0.008) | -0.061 to -0.017 | -0.041 |
| probit | propensity and weights | inverse-weighted effect | 4 of 6 | +0.005 (0.005) | -0.009 to +0.020 | -0.002 (0.010) | -0.028 to +0.024 | -0.007 |
| probit | propensity and weights | weighted effect | 4 of 6 | +0.004 (0.002) | -0.002 to +0.010 | -0.001 (0.003) | -0.008 to +0.007 | +0.001 |
| probit | propensity and weights | weights effective size | 4 of 6 | +0.003 (0.002) | -0.004 to +0.009 | +0.011 (0.010) | -0.015 to +0.037 | +0.012 |
| probit | multiple treatments, null design | unit contrasts | 3 of 4 | -0.005 (0.006) | -0.029 to +0.019 | +0.002 (0.008) | -0.023 to +0.026 | -0.003 |
| probit | multiple treatments, null design | average contrasts | 3 of 4 | -0.004 (0.005) | -0.027 to +0.019 | +0.001 (0.006) | -0.020 to +0.021 | -0.002 |
| probit | multiple treatments, null design | unit band | 3 of 4 | -0.003 (0.008) | -0.035 to +0.029 |  |  |  |
| probit | multiple treatments, null design | overall band | 3 of 4 | +0.088 (0.030) | -0.043 to +0.219 |  |  |  |
| probit | weighted effect, base rate 0.05 | average effect | 0 of 6 |  |  | -0.002 (0.008) | -0.021 to +0.018 | +0.006 |
| probit | weighted effect, base rate 0.05 | effect on the treated | 0 of 6 |  |  | -0.006 (0.004) | -0.017 to +0.006 | -0.001 |
| probit | weighted effect, base rate 0.05 | subgroup effects | 0 of 6 |  |  | +0.005 (0.008) | -0.014 to +0.024 | +0.012 |
| probit | weighted effect, base rate 0.05 | weighted effect | 0 of 6 |  |  | -0.005 (0.005) | -0.018 to +0.009 | +0.003 |
| probit | weighted effect, base rate 0.05 | largest weight | 0 of 6 |  |  | -0.100 (0.000) | -0.100 to -0.100 | -0.100 |
| probit | weighted effect, base rate 0.30 | average effect | 1 of 6 | -0.004 |  | -0.001 (0.003) | -0.008 to +0.006 | -0.003 |
| probit | weighted effect, base rate 0.30 | effect on the treated | 1 of 6 | -0.005 |  | +0.003 (0.002) | -0.002 to +0.009 | +0.001 |
| probit | weighted effect, base rate 0.30 | subgroup effects | 1 of 6 | -0.004 |  | +0.002 (0.003) | -0.005 to +0.010 | +0.000 |
| probit | weighted effect, base rate 0.30 | weighted effect | 1 of 6 | -0.004 |  | +0.003 (0.003) | -0.004 to +0.009 | -0.003 |
| probit | weighted effect, base rate 0.30 | largest weight | 1 of 6 | -0.100 |  | -0.100 (0.000) | -0.100 to -0.100 | -0.100 |

Three readings stand out. Moderate control's interior under logistic reads 0.015 (0.004) over its 6 passing runs,
with the move at 0.005, while calibration there shows no gap between the shipped sampler and the told fit (+0.002
(0.004)). The sampler loop's interior under logistic reads 0.013 (0.005) over passing runs and 0.035 (0.013) over
all 12, with the move's own default at 0.005. stan4bart's group intercepts and
group standard deviation with census regions read 0.031 (0.009) and 0.029 (0.008) over all runs, and the move
0.022 and 0.024 on the same runs, so that gap is shared by both samplers and is not k's; with 15 of 24 runs failed
it is a question for stan4bart's group scale. The largest weight reads -0.100 because it is pinned at its bound,
and is not a reading of coverage.

A failed run is not a verified posterior: two halves can agree and both be off, most of all where the same trees hold
both. In the tails, pooled over rows, runs that failed with little disagreement (under 1 percent of quantities, a
cut chosen after the data, descriptive; section 9) cover the truth at 0.880 under
logistic and 0.863 under probit, against 0.913 and 0.900 for passing runs (no standard error was stored for these
pooled figures); counted once per run the gap goes, 0.906 (0.017) and 0.912 (0.014) against 0.891 (0.024) and 0.911
(0.015), so it sits in a few runs with many tail rows. Read the tails over every run (appendix D) with that in
mind. Every long-run reading is in appendix D.

## 8. The shortfall and small true k

Grouped by whether the true k is under 1 (chosen after the data, descriptive; calibration holds on average over k,
not at each k, so no group has a nominal guarantee). Small k means strong signal. Pooled over rows:

| link | true k | interior: replications | interior: shipped minus told | interior: move minus told | near 0 or 1: replications | near 0 or 1: shipped minus told | near 0 or 1: move minus told |
|---|---|---|---|---|---|---|---|
| logistic | under 1 | 309 | -0.063 (0.008), -0.078 to -0.048 | -0.019 (0.004), -0.028 to -0.010 | 349 | -0.124 (0.022), -0.167 to -0.081 | +0.015 (0.007), +0.002 to +0.028 |
| logistic | 1 or more | 456 | +0.007 (0.002), +0.003 to +0.012 | +0.011 (0.002), +0.007 to +0.014 | 432 | +0.009 (0.005), -0.000 to +0.018 | +0.014 (0.003), +0.008 to +0.020 |
| probit | under 1 | 230 | -0.021 (0.005), -0.032 to -0.011 | -0.023 (0.006), -0.035 to -0.012 | 279 | +0.031 (0.011), +0.009 to +0.054 | +0.061 (0.016), +0.031 to +0.092 |
| probit | 1 or more | 520 | -0.002 (0.002), -0.005 to +0.002 | -0.000 (0.002), -0.005 to +0.004 | 467 | +0.013 (0.004), +0.005 to +0.021 | +0.019 (0.005), +0.008 to +0.029 |

Some loss under 1 is expected of any sampler that does not know k: the move and probit share about -0.02 in the
interior. The excess under shipped logistic is the slow k. Counting each replication once makes it larger: -0.110
(0.010) in the interior, against -0.011 (0.007) for the move. Within regime and under a true k of 1, it is -0.136
(0.027) per fit and -0.080 (0.013) pooled over rows near separation, -0.167 (0.037) and -0.132 (0.033) for rare
outcomes at 500 rows, and -0.094 (0.012) and -0.082 (0.009) in small samples. It reaches regimes not built for
strong signal, rarely: -0.089 (0.023) per fit and -0.069 (0.013) pooled over rows, over the 27 such replications in
moderate control, the sampler loop and many predictors taken together (a grouping chosen after the data,
descriptive). Individual effects show it within noise: -0.018 (0.023)
over 21 replications at moderate prevalence and -0.013 (0.032) over 32 at rare prevalence.

The long runs show the same directly. Of the 36 logistic long runs whose move half reaches a k under 0.05 (a cut
chosen after the data, descriptive), the shipped half gets there in 2, with a median lowest k of 0.138 against
0.0015 for the move; of the 36 such probit runs, in 30.

## 9. Long runs that failed acceptance, and real data

141 of 292 long runs failed acceptance at 20,000 sweeps, 64 of 122 under logistic and 77 of 170 under probit.
Failing is mostly a demand for precision: with 16 or 20 chains, an R-hat limit of 1.01 is often missed by a chain
that is stationary but short of about 2,000 effective draws. By the share of quantities on which the two halves
disagree (cuts at 1 and 5 percent chosen after the data, descriptive), 23 disagree on 5 percent or more, 21 of them
logistic; 10 on 1 to 5 percent; and 108 on less than 1 percent. Of the 16 simulated runs disagreeing on 1 percent
or more, 15 are logistic and 13 of those have a true k under 1 (chosen after the data, descriptive); of the 13
disagreeing on 5 percent or more, all are logistic with a true k under 1; of the 16 logistic long runs with a true k under
0.5 (chosen after the data, descriptive), 1 passed.

Of the 22 real prediction datasets, 8 have long runs whose halves disagree on 20 percent or more of quantities under
logistic and 2 under probit (a cut chosen after the data, descriptive): mushroom at 93 percent and banknote at 20
percent under probit, both with k near 0.05 to 0.07. These fits have no reading, and they look like the same harm
the calibration shows.

Each real dataset has one long run and no known truth, so its default interval can at most agree with that run. The
real datasets are read one at a time, with the figures pooled over those that passed beside them. Twelve of the 22
prediction datasets failed acceptance under both links and have no reading; the other 10 passed under both, as did
the 3 effects datasets. A dataset's shortfall is the mean over 6 seeds of the default fit, each scored against the
one long run. Its standard error is the spread over those seeds (a bootstrap), with Student's t on 5 degrees of
freedom. That error leaves out the long run's own error, which all 6 seeds share and which acceptance limits but does
not measure, so a dataset's interval is narrower than its whole uncertainty. The pooled figures count each passing
dataset once, with a bootstrap over datasets and Student's t on the datasets less one. They cover only the datasets
that passed, and so leave out the fits in question, which mostly have strong signal. Positive means the default
interval holds less than 90 percent of the long run. A blank near 0 or 1 means the dataset has no rows there, so the
pooled figure near 0 or 1 covers 9 datasets under probit and 7 under logistic.

| dataset | link | long run | interior probability | 95% interval | probability near 0 or 1 | 95% interval | band on probabilities | 95% interval |
|---|---|---|---|---|---|---|---|---|
| birthwt | probit | passed | +0.001 (0.003) | -0.008 to +0.009 | +0.007 (0.004) | -0.003 to +0.017 | +0.017 (0.009) | -0.007 to +0.040 |
| birthwt | logistic | passed | +0.001 (0.005) | -0.012 to +0.015 |  |  | +0.015 (0.015) | -0.024 to +0.054 |
| cleveland | probit | passed | +0.003 (0.003) | -0.005 to +0.010 | +0.003 (0.004) | -0.007 to +0.012 | +0.054 (0.013) | +0.021 to +0.088 |
| cleveland | logistic | passed | +0.002 (0.004) | -0.008 to +0.012 | +0.005 (0.004) | -0.006 to +0.016 | +0.038 (0.011) | +0.011 to +0.065 |
| credit approval | probit | passed | +0.014 (0.004) | +0.003 to +0.024 | +0.014 (0.005) | +0.001 to +0.028 | +0.192 (0.017) | +0.147 to +0.237 |
| credit approval | logistic | passed | +0.020 (0.007) | +0.002 to +0.038 | +0.029 (0.008) | +0.008 to +0.049 | +0.163 (0.026) | +0.095 to +0.230 |
| german | probit | passed | +0.003 (0.001) | +0.002 to +0.005 | +0.004 (0.001) | +0.003 to +0.006 | +0.096 (0.007) | +0.078 to +0.114 |
| german | logistic | passed | +0.005 (0.001) | +0.003 to +0.008 | +0.005 (0.002) | +0.000 to +0.009 | +0.079 (0.007) | +0.061 to +0.096 |
| haberman | probit | passed | +0.001 (0.002) | -0.003 to +0.006 | +0.010 (0.003) | +0.001 to +0.019 | +0.024 (0.005) | +0.012 to +0.036 |
| haberman | logistic | passed | +0.005 (0.002) | +0.000 to +0.011 |  |  | +0.021 (0.004) | +0.011 to +0.031 |
| infert | probit | passed | +0.003 (0.002) | -0.001 to +0.007 |  |  | +0.039 (0.007) | +0.022 to +0.056 |
| infert | logistic | passed | +0.001 (0.003) | -0.007 to +0.010 |  |  | +0.025 (0.010) | -0.001 to +0.052 |
| kyphosis | probit | passed | -0.001 (0.001) | -0.005 to +0.002 | +0.008 (0.002) | +0.004 to +0.013 | +0.012 (0.002) | +0.005 to +0.018 |
| kyphosis | logistic | passed | +0.015 (0.005) | +0.004 to +0.027 | +0.020 (0.008) | +0.001 to +0.039 | +0.038 (0.015) | +0.000 to +0.076 |
| pbc | probit | passed | +0.002 (0.002) | -0.004 to +0.007 | +0.005 (0.004) | -0.006 to +0.015 | +0.041 (0.007) | +0.022 to +0.059 |
| pbc | logistic | passed | +0.001 (0.004) | -0.010 to +0.012 | +0.005 (0.004) | -0.006 to +0.016 | +0.037 (0.012) | +0.006 to +0.069 |
| pima | probit | passed | +0.004 (0.001) | +0.001 to +0.007 | +0.003 (0.002) | -0.002 to +0.007 | +0.088 (0.004) | +0.077 to +0.099 |
| pima | logistic | passed | +0.010 (0.008) | -0.010 to +0.031 | +0.013 (0.009) | -0.011 to +0.037 | +0.100 (0.032) | +0.018 to +0.183 |
| transfusion | probit | passed | +0.004 (0.002) | -0.001 to +0.009 | +0.005 (0.003) | -0.002 to +0.013 | +0.037 (0.007) | +0.019 to +0.054 |
| transfusion | logistic | passed | +0.008 (0.004) | -0.002 to +0.019 | +0.007 (0.005) | -0.007 to +0.020 | +0.065 (0.014) | +0.029 to +0.102 |
| pooled over the 10 that passed | probit | 10 of 22 passed | +0.003 (0.001) | +0.001 to +0.006 | +0.007 (0.001) | +0.004 to +0.009 | +0.060 (0.016) | +0.023 to +0.097 |
| pooled over the 10 that passed | logistic | 10 of 22 passed | +0.007 (0.002) | +0.003 to +0.011 | +0.012 (0.003) | +0.004 to +0.020 | +0.058 (0.014) | +0.027 to +0.089 |
| adult | both | failed |  |  |  |  |  |  |
| bank | both | failed |  |  |  |  |  |  |
| banknote | both | failed |  |  |  |  |  |  |
| biopsy | both | failed |  |  |  |  |  |  |
| climate | both | failed |  |  |  |  |  |  |
| ionosphere | both | failed |  |  |  |  |  |  |
| magic | both | failed |  |  |  |  |  |  |
| mushroom | both | failed |  |  |  |  |  |  |
| sonar | both | failed |  |  |  |  |  |  |
| spambase | both | failed |  |  |  |  |  |  |
| tic-tac-toe | both | failed |  |  |  |  |  |  |
| wdbc | both | failed |  |  |  |  |  |  |

Interior readings run from -0.001 to +0.014 under probit and from +0.001 to +0.020 under logistic; credit approval
reads the most under both links.

The effects datasets, each beside the figure pooled over all 3:

| link | estimand | lindner | 95% interval | ACTG 175 | 95% interval | lalonde | 95% interval | pooled over the 3 | 95% interval |
|---|---|---|---|---|---|---|---|---|---|
| probit | individual effects | -0.003 (0.002) | -0.008 to +0.003 | +0.003 (0.002) | -0.002 to +0.008 | -0.002 (0.003) | -0.010 to +0.006 | -0.001 (0.001) | -0.007 to +0.005 |
| probit | band on individual effects | +0.011 (0.005) | -0.001 to +0.024 | +0.015 (0.005) | +0.002 to +0.028 | +0.015 (0.009) | -0.008 to +0.037 | +0.014 (0.001) | +0.010 to +0.017 |
| probit | average effect | -0.005 (0.002) | -0.010 to -0.001 | +0.006 (0.004) | -0.004 to +0.015 | +0.005 (0.003) | -0.003 to +0.014 | +0.002 (0.003) | -0.011 to +0.014 |
| probit | effect on the treated | -0.006 (0.003) | -0.013 to +0.000 | +0.006 (0.003) | -0.003 to +0.014 | -0.001 (0.001) | -0.005 to +0.002 | -0.001 (0.003) | -0.013 to +0.011 |
| probit | subgroup effects | -0.002 (0.002) | -0.007 to +0.002 | +0.003 (0.002) | -0.001 to +0.008 | +0.003 (0.003) | -0.005 to +0.011 | +0.001 (0.001) | -0.005 to +0.008 |
| logistic | individual effects | -0.018 (0.001) | -0.021 to -0.014 | +0.001 (0.002) | -0.003 to +0.006 | +0.006 (0.003) | -0.002 to +0.014 | -0.003 (0.006) | -0.029 to +0.022 |
| logistic | band on individual effects | -0.023 (0.003) | -0.030 to -0.016 | +0.021 (0.002) | +0.014 to +0.027 | +0.037 (0.011) | +0.010 to +0.064 | +0.011 (0.014) | -0.051 to +0.074 |
| logistic | average effect | +0.002 (0.002) | -0.003 to +0.006 | +0.006 (0.001) | +0.003 to +0.009 | +0.006 (0.002) | +0.002 to +0.010 | +0.004 (0.001) | -0.000 to +0.009 |
| logistic | effect on the treated | +0.003 (0.002) | -0.002 to +0.008 | +0.007 (0.001) | +0.004 to +0.009 | +0.003 (0.003) | -0.003 to +0.010 | +0.004 (0.001) | +0.000 to +0.008 |
| logistic | subgroup effects | -0.003 (0.002) | -0.009 to +0.003 | +0.006 (0.001) | +0.002 to +0.009 | +0.008 (0.002) | +0.004 to +0.012 | +0.003 (0.003) | -0.008 to +0.015 |

## 10. A rule on the data that finds the fits that need it

Exploratory. Across every calibration replication, shipped minus told was modeled additively on rows, predictors,
outcome rate, events, a separation score (a cross-validated tree's AUC, from the data alone) and the shipped run's
own k R-hat. Under probit there is nothing to find: 2 percent of the interior's variation is explained. Under
logistic the separation score is the one steady signal; R-hat adds nothing once the score is in (11.6 percent of the
interior explained with it and without it), and only 2 of 1,040 logistic fits have a k R-hat under 1.05 (18 of 2,160 over both links), harmed or not.

A threshold of 0.8 on the score (chosen after the data, descriptive) separates these regimes under logistic:
interior shipped minus told -0.031 (0.004) on the 443 of 765 fits at or above it and +0.004 (0.002) below; near 0 or
1, -0.145 (0.015) on 507 of 781 and -0.006 (0.006) below; the move minus told -0.001 (0.003) and +0.008 (0.006)
above. The contrast is nearly one of regimes: near separation and small samples hold 438 of the 443 interior fits
at or above 0.8, and elsewhere 5 of 327 reach it. The score misses rare outcomes, whose near-0-or-1 harm sits below
0.8. And it is an ordinary range for real data: 12 of the 22 real prediction datasets score at or above 0.8, and 10
of those 12 failed acceptance, against 2 of the 10 below. A trigger on the data is therefore a candidate for
pricing, tested on its own terms; 0.8 is not carried over.

## 11. Early stopping

The study ran each regime in stages: it looked at 50 replications (20 or 40 for rare outcomes at 10,000 rows), went
on to 100 unless every deciding reading was already precise, and went on to 400 only where a shortfall was suspected
but not yet sized. Long runs were staged the same way at 6, 12 and 24. Two regimes stopped at 50 (many predictors
and moderate control under logistic), rare outcomes at 10,000 rows stopped at 20 or 40, small samples under logistic
went to 400, and the rest stopped at 100. A rule that stops on what the data show can bias the estimates it stops
on, and can make the usual intervals too short.

The stored replications size both. Rewritten from the plan, the stopping rule reproduces every one of the study's 39
stop-or-continue decisions. Replaying it 4,000 times per regime on sequences resampled from that regime's own stored
replications:

- **Bias.** At the stop each regime actually took, the deciding estimates moved by at most 0.3 points of coverage,
  and no estimate of any reading moved by more than 0.62 of its own standard error. Regimes that stopped early read
  slightly nearer 0.90 than their full sets, and regimes that went on slightly farther, as such a rule would.
- **Intervals.** For the deciding readings, a 95 percent interval for shipped minus told contained the value of the
  full stored set in 0.91 to 1.00 of replays at the stop, against 0.92 to 1.00 at a fixed count equal to the second
  look. The one regime where the stop costs visibly is rare outcomes at 10,000 rows under logistic: 0.91 at the
  stop against 0.93 at a fixed 40 replications. Otherwise no widening is owed to the stopping.
- **Small counts.** Where intervals are short, near 0 or 1 at 50 or fewer replications, they are just as short at a
  fixed count of that size: as low as 0.64 near 0 or 1 under probit for rare outcomes at 10,000 rows (20
  replications), at the stop and at a fixed 20 alike. The count is the cause, not the stop.
- **The one regime that went on.** In small samples under logistic, interior shipped minus told read -0.034 (0.009)
  at 100 replications; replications 101 to 400 alone read -0.019 (0.006), within about 1.4 standard errors of the
  first 100, and all 400 read -0.022 (0.005).

The long runs show the same pattern, sized only roughly with 2 to 20 accepted runs a regime: given the stop taken,
the shortfall moved by at most 0.57 of a standard error. The method is in appendix E.

## 12. What this leads to

The finding opened the pricing of the move, a separate plan, as a sequence with each step's rule written before any
fit:

1. The move's small-k tail is right, tested on the small-sample, near-separation and rare-outcome regimes with k
   drawn from the prior; if not, pricing stops.
2. It wins at equal time on coverage, calibration being the target and over-coverage counting as error, on those
   regimes and on fits with no strong signal; if so, the move is on for every logistic fit, with no trigger.
3. Only if that costs too much, a check on the data, its form fixed on simulated regimes and tested on real logistic
   datasets not yet looked at.
4. An opt-in if both fail.

The first step matters because the tail is barely checked. Under calibration the mean posterior share of k under a
cutoff should match the share of true k under it. At a cutoff of 0.05 (chosen after the data, descriptive), for
the logistic move over 90 long runs it is 0.84 percent under
0.05 (0.35), against 1 of 90 true values (5 of 1,040 over all replications), where the shipped sampler has 0.005
percent. Among the 36 logistic long runs whose move reaches that tail, the move spends a mean of 7.7 percent of its
draws under 0.05, and most of them on some real data. Latent values reach the hundreds there, so a log risk or odds
ratio must be computed on the log scale.

What the study found about the trees, the gaps both samplers share, the multiple-treatments miss and the long runs
that fail for reasons other than k, goes to the tree-mixing work whatever pricing finds.

## Appendix A. The told fit as a comparator

The told fit is a sound comparator only if it reaches its own posterior at the default length. It was run at ten
times the length on 25 replications of each regime with a told fit (20 for rare outcomes at 10,000 rows under
probit, 100 near separation under probit), and later on replications 26 to 100 of near separation, small samples
and rare outcomes at 500 rows under logistic. Standard errors from 0.90 are (estimate - 0.90) over the standard
error:

| regime | link | estimand | told, default length | replications | told, default, on the long run's replications | told, ten times | 95% interval | replications  | standard errors from 0.90 |
|---|---|---|---|---|---|---|---|---|---|
| near separation | logistic | interior probability | 0.897 (0.008) | 77 | 0.904 | 0.916 (0.010) | 0.895 to 0.936 | 18 | +1.5 |
| near separation | logistic | probability near 0 or 1 | 0.883 (0.012) | 100 | 0.871 | 0.906 (0.014) | 0.878 to 0.935 | 25 | +0.4 |
| near separation | probit | interior probability | 0.877 (0.007) | 76 | 0.877 | 0.888 (0.006) | 0.876 to 0.900 | 76 | -1.9 |
| near separation | probit | probability near 0 or 1 | 0.741 (0.028) | 100 | 0.741 | 0.854 (0.012) | 0.830 to 0.878 | 100 | -3.7 |
| rare outcomes, 500 rows | logistic | interior probability | 0.884 (0.009) | 91 | 0.893 | 0.885 (0.021) | 0.845 to 0.926 | 22 | -0.7 |
| rare outcomes, 500 rows | logistic | probability near 0 or 1 | 0.891 (0.006) | 100 | 0.902 | 0.906 (0.009) | 0.889 to 0.923 | 25 | +0.7 |
| rare outcomes, 500 rows | probit | interior probability | 0.895 (0.009) | 82 | 0.911 | 0.909 (0.013) | 0.884 to 0.934 | 22 | +0.7 |
| rare outcomes, 500 rows | probit | probability near 0 or 1 | 0.819 (0.021) | 100 | 0.892 | 0.900 (0.011) | 0.879 to 0.921 | 25 | +0.0 |
| rare outcomes, 10,000 rows | logistic | interior probability | 0.906 (0.006) | 40 | 0.905 | 0.915 (0.006) | 0.903 to 0.927 | 25 | +2.4 |
| rare outcomes, 10,000 rows | logistic | probability near 0 or 1 | 0.840 (0.030) | 40 | 0.825 | 0.863 (0.026) | 0.811 to 0.915 | 25 | -1.4 |
| rare outcomes, 10,000 rows | probit | interior probability | 0.878 (0.010) | 20 | 0.878 | 0.899 (0.008) | 0.883 to 0.915 | 20 | -0.1 |
| rare outcomes, 10,000 rows | probit | probability near 0 or 1 | 0.794 (0.048) | 20 | 0.794 | 0.849 (0.040) | 0.770 to 0.928 | 20 | -1.3 |
| small samples, strong signal | logistic | interior probability | 0.894 (0.004) | 361 | 0.888 | 0.889 (0.008) | 0.872 to 0.905 | 23 | -1.4 |
| small samples, strong signal | logistic | probability near 0 or 1 | 0.890 (0.005) | 400 | 0.911 | 0.916 (0.013) | 0.891 to 0.941 | 25 | +1.3 |
| small samples, strong signal | probit | interior probability | 0.889 (0.008) | 86 | 0.894 | 0.896 (0.015) | 0.867 to 0.926 | 20 | -0.3 |
| small samples, strong signal | probit | probability near 0 or 1 | 0.876 (0.009) | 100 | 0.864 | 0.893 (0.014) | 0.867 to 0.920 | 25 | -0.5 |
| many predictors | logistic | interior probability | 0.889 (0.006) | 46 | 0.875 | 0.881 (0.007) | 0.867 to 0.896 | 24 | -2.6 |
| many predictors | logistic | probability near 0 or 1 | 0.874 (0.010) | 36 | 0.870 | 0.901 (0.007) | 0.888 to 0.913 | 19 | +0.1 |
| many predictors | probit | interior probability | 0.898 (0.005) | 87 | 0.881 | 0.889 (0.007) | 0.875 to 0.902 | 21 | -1.6 |
| many predictors | probit | probability near 0 or 1 | 0.815 (0.030) | 67 | 0.870 | 0.891 (0.008) | 0.875 to 0.908 | 20 | -1.0 |
| moderate control | logistic | interior probability | 0.905 (0.005) | 50 | 0.901 | 0.903 (0.006) | 0.891 to 0.915 | 25 | +0.5 |
| moderate control | logistic | probability near 0 or 1 | 0.897 (0.010) | 32 | 0.888 | 0.892 (0.016) | 0.859 to 0.924 | 14 | -0.5 |
| moderate control | probit | interior probability | 0.898 (0.004) | 100 | 0.895 | 0.901 (0.005) | 0.891 to 0.911 | 25 | +0.2 |
| moderate control | probit | probability near 0 or 1 | 0.886 (0.007) | 83 | 0.873 | 0.888 (0.015) | 0.858 to 0.918 | 20 | -0.8 |
| effects, moderate prevalence | logistic | individual effects | 0.885 (0.012) | 100 | 0.863 | 0.866 (0.024) | 0.819 to 0.914 | 25 | -1.4 |
| effects, moderate prevalence | probit | individual effects | 0.905 (0.013) | 100 | 0.931 | 0.936 (0.017) | 0.902 to 0.970 | 25 | +2.1 |
| effects, rare prevalence | logistic | individual effects | 0.890 (0.019) | 100 | 0.908 | 0.894 (0.029) | 0.838 to 0.950 | 25 | -0.2 |
| effects, rare prevalence | probit | individual effects | 0.916 (0.013) | 100 | 0.884 | 0.888 (0.034) | 0.821 to 0.955 | 25 | -0.4 |
| propensity and weights | probit | individual effects | 0.897 (0.015) | 100 | 0.895 | 0.900 (0.022) | 0.857 to 0.943 | 25 | +0.0 |
| propensity and weights | probit | propensity | 0.864 (0.012) | 100 | 0.850 | 0.881 (0.009) | 0.864 to 0.898 | 25 | -2.2 |
| propensity and weights | probit | inverse weights | 0.934 (0.004) | 100 | 0.929 | 0.929 (0.007) | 0.915 to 0.944 | 25 | +3.9 |
| stan4bart, twins | probit | interior probability | 0.896 (0.004) | 100 | 0.880 | 0.881 (0.007) | 0.867 to 0.896 | 25 | -2.6 |
| stan4bart, twins | probit | probability near 0 or 1 | 0.888 (0.008) | 90 | 0.862 | 0.894 (0.009) | 0.876 to 0.912 | 24 | -0.6 |
| stan4bart, twins | probit | group intercepts | 0.910 (0.008) | 100 | 0.885 | 0.889 (0.023) | 0.843 to 0.934 | 25 | -0.5 |
| stan4bart, census regions | probit | interior probability | 0.895 (0.005) | 99 | 0.901 | 0.901 (0.011) | 0.879 to 0.924 | 24 | +0.1 |
| stan4bart, census regions | probit | probability near 0 or 1 | 0.848 (0.016) | 100 | 0.843 | 0.886 (0.015) | 0.857 to 0.915 | 25 | -1.0 |
| stan4bart, census regions | probit | group intercepts | 0.870 (0.017) | 100 | 0.876 | 0.907 (0.026) | 0.857 to 0.957 | 25 | +0.3 |

Under logistic, in the three regimes where section 3's largest gaps sit, the told fit at ten times is within 1.5
standard errors of 0.90 on its first 25 replications or fewer, and within 1.9 over 100 replications; over 100 it reads 0.908 (0.008) and 0.900 (0.007) near separation, interior
and near 0 or 1, 0.896 (0.007) and 0.907 (0.007) in small samples, and 0.883 (0.009) and 0.894 (0.007) for rare
outcomes at 500 rows.

Two readings sit farthest from 0.90. Inverse weights read 0.929 (0.007), +3.9 standard errors; the fit's own
draws put 0.943 (0.005) of their mass inside their interval, which is what an exact sampler's coverage averages to,
so 0.929 is under its own target and within noise of it. Near 0 or 1 near separation under probit the told fit
reads 0.854 (0.012) at ten times, -3.7 standard errors, and 0.885 (0.008) at forty times; by true k (chosen after
the data, descriptive) at forty times, 0.899 (0.009) with a true k of 0.5 or more and 0.869 (0.013) under it. A
small k makes latent values large and the told fit has no rescaling step to reach them, so it is slow there rather
than wrong; whether it reaches 0.90 under a true k of 0.5 was not run. Per fit at ten times, near 0 or 1, the told
fit reads 0.881 (0.006) under probit over 259 fits and 0.887 (0.011) under logistic over 133; pooled over rows, it
reads 0.860 (0.025) and 0.871 (0.022).

## Appendix B. Accepted long runs as a class

Under calibration, long runs that pass acceptance should themselves cover the truth at 0.90. Pooled over regimes
they do: pooled over row quantities, 0.894 (0.022) under logistic and 0.915 (0.008) under probit, on 41 and 75
runs; counted once per run, 0.893 (0.017) and 0.913 (0.010). Regime by regime, with 2 to 20 runs each, three of 67 readings sit more than 3 standard errors from 0.90, all
over-covering: the sampler loop's interior under probit, 0.958 (0.006) over 6 runs; individual effects at rare
prevalence under probit, 0.987 (0.007) over 5; and rare outcomes at 500 rows under logistic near 0 or 1, 0.941
(0.009) over 4. On the same replications the shipped and told fits over-cover too (0.958 and 0.939; 0.980 and
0.988; 0.922 and 0.901), which points to those few replications rather than to acceptance passing bad runs. With so
few runs a standard error is itself poorly estimated: Student's t at 3 to 5 degrees of freedom puts the 95 percent
interval at 2.6 to 3.2 standard errors.

## Appendix C. Every calibration reading

Coverage pooled over rows. The interval columns are 95 percent; the told fit's and the move's own intervals are
their estimates plus or minus 1.96 standard errors. Where the move ran on fewer replications, its count is shown.

| link | regime | estimand | tier | replications | shipped | 95% interval | told the true k | the move | shipped minus told | 95% interval | move minus told | 95% interval |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| logistic | small samples, strong signal | interior probability | 2 | 361 | 0.872 (0.006) | 0.861 to 0.883 | 0.894 (0.004) | 0.893 (0.005) | -0.022 (0.005) | -0.031 to -0.013 | -0.001 (0.004) | -0.009 to +0.007 |
| logistic | small samples, strong signal | probability near 0 or 1 | 3 | 400 | 0.764 (0.015) | 0.735 to 0.793 | 0.890 (0.005) | 0.893 (0.008) | -0.125 (0.014) | -0.152 to -0.099 | +0.003 (0.008) | -0.013 to +0.019 |
| logistic | small samples, strong signal | band on probabilities | 3 | 240 | 0.696 (0.030) | 0.637 to 0.754 | 0.833 (0.024) | 0.867 (0.022) | -0.138 (0.030) | -0.196 to -0.079 | +0.033 (0.023) | -0.011 to +0.078 |
| logistic | near separation | interior probability | 3 | 77 | 0.838 (0.014) | 0.811 to 0.866 | 0.897 (0.008) | 0.896 (0.009) | -0.059 (0.012) | -0.082 to -0.035 | -0.001 (0.006) | -0.012 to +0.011 |
| logistic | near separation | probability near 0 or 1 | 3 | 100 | 0.691 (0.030) | 0.632 to 0.751 | 0.883 (0.012) | 0.899 (0.015) | -0.192 (0.028) | -0.247 to -0.137 | +0.015 (0.011) | -0.007 to +0.038 |
| logistic | near separation | band on probabilities | 3 | 75 | 0.533 (0.058) | 0.420 to 0.646 | 0.733 (0.051) | 0.760 (0.050) | -0.200 (0.054) | -0.306 to -0.094 | +0.027 (0.062) | -0.095 to +0.149 |
| logistic | rare outcomes, 500 rows | interior probability | 2 | 91 | 0.894 (0.013) | 0.868 to 0.920 | 0.884 (0.009) | 0.908 (0.012) | +0.010 (0.016) | -0.021 to +0.041 | +0.024 (0.012) | +0.000 to +0.048 |
| logistic | rare outcomes, 500 rows | probability near 0 or 1 | 3 | 100 | 0.811 (0.022) | 0.769 to 0.854 | 0.891 (0.006) | 0.915 (0.010) | -0.079 (0.021) | -0.120 to -0.039 | +0.024 (0.011) | +0.003 to +0.046 |
| logistic | rare outcomes, 500 rows | band on probabilities | 3 | 100 | 0.740 (0.044) | 0.654 to 0.826 | 0.840 (0.037) | 0.870 (0.034) | -0.100 (0.049) | -0.196 to -0.004 | +0.030 (0.041) | -0.051 to +0.111 |
| logistic | rare outcomes, 500 rows | log risk ratio | 2 | 100 | 0.920 (0.030) | 0.861 to 0.979 | 0.860 (0.035) | 0.920 (0.030) | +0.060 (0.030) | +0.001 to +0.119 | +0.060 (0.030) | +0.001 to +0.119 |
| logistic | rare outcomes, 10,000 rows | interior probability | 2 | 40 | 0.919 (0.007) | 0.905 to 0.933 | 0.906 (0.006) | 0.917 (0.007) | +0.013 (0.003) | +0.007 to +0.019 | +0.011 (0.002) | +0.006 to +0.016 |
| logistic | rare outcomes, 10,000 rows | probability near 0 or 1 | 3 | 40 | 0.849 (0.029) | 0.792 to 0.907 | 0.840 (0.030) | 0.857 (0.029) | +0.009 (0.005) | -0.001 to +0.019 | +0.016 (0.004) | +0.009 to +0.024 |
| logistic | rare outcomes, 10,000 rows | band on probabilities | 3 | 40 | 0.675 (0.074) | 0.530 to 0.820 | 0.650 (0.076) | 0.725 (0.071) | +0.025 (0.056) | -0.085 to +0.135 | +0.075 (0.055) | -0.033 to +0.183 |
| logistic | rare outcomes, 10,000 rows | log risk ratio | 2 | 40 | 0.825 (0.060) | 0.708 to 0.942 | 0.800 (0.064) | 0.825 (0.061) | +0.025 (0.047) | -0.068 to +0.118 | +0.025 (0.047) | -0.068 to +0.118 |
| logistic | many predictors | interior probability | 2 | 46 | 0.887 (0.008) | 0.872 to 0.902 | 0.889 (0.006) | 0.902 (0.006) | -0.002 (0.006) | -0.014 to +0.010 | +0.012 (0.005) | +0.002 to +0.023 |
| logistic | many predictors | probability near 0 or 1 | 3 | 36 | 0.829 (0.037) | 0.756 to 0.901 | 0.874 (0.010) | 0.866 (0.026) | -0.045 (0.030) | -0.105 to +0.014 | -0.008 (0.020) | -0.046 to +0.031 |
| logistic | many predictors | band on probabilities | 3 | 50 | 0.700 (0.065) | 0.573 to 0.827 | 0.740 (0.063) | 0.760 (0.061) | -0.040 (0.075) | -0.188 to +0.108 | +0.020 (0.062) | -0.102 to +0.142 |
| logistic | moderate control | interior probability | 1 | 50 | 0.907 (0.006) | 0.895 to 0.918 | 0.905 (0.005) | 0.914 (0.005) | +0.002 (0.004) | -0.006 to +0.011 | +0.009 (0.004) | +0.002 to +0.016 |
| logistic | moderate control | probability near 0 or 1 | 3 | 32 | 0.862 (0.018) | 0.826 to 0.898 | 0.897 (0.010) | 0.906 (0.012) | -0.035 (0.016) | -0.066 to -0.004 | +0.009 (0.009) | -0.008 to +0.026 |
| logistic | moderate control | band on probabilities | 3 | 50 | 0.880 (0.046) | 0.790 to 0.970 | 0.840 (0.052) | 0.840 (0.052) | +0.040 (0.055) | -0.068 to +0.148 | +0.000 (0.042) | -0.083 to +0.083 |
| logistic | sampler loop | interior probability | 1 | 100 | 0.892 (0.006) | 0.881 to 0.903 | 0.903 (0.004) | 0.902 (0.005) | -0.010 (0.005) | -0.020 to -0.001 | -0.001 (0.004) | -0.010 to +0.008 |
| logistic | sampler loop | probability near 0 or 1 | 3 | 73 | 0.816 (0.039) | 0.740 to 0.893 | 0.896 (0.010) | 0.903 (0.010) | -0.079 (0.032) | -0.142 to -0.017 | +0.007 (0.014) | -0.021 to +0.035 |
| logistic | sampler loop | band on probabilities | 3 | 100 | 0.790 (0.041) | 0.709 to 0.871 | 0.870 (0.034) | 0.880 (0.033) | -0.080 (0.045) | -0.167 to +0.007 | +0.010 (0.039) | -0.067 to +0.087 |
| logistic | effects, moderate prevalence | individual effects | 2 | 100 | 0.884 (0.014) | 0.857 to 0.910 | 0.885 (0.012) | 0.893 (0.012) | -0.001 (0.007) | -0.015 to +0.012 | +0.007 (0.005) | -0.003 to +0.018 |
| logistic | effects, moderate prevalence | band on individual effects | 3 | 100 | 0.820 (0.038) | 0.746 to 0.894 | 0.840 (0.037) | 0.870 (0.034) | -0.020 (0.031) | -0.081 to +0.041 | +0.030 (0.033) | -0.034 to +0.094 |
| logistic | effects, moderate prevalence | average effect | 1 | 100 | 0.890 (0.032) | 0.828 to 0.952 | 0.890 (0.031) | 0.900 (0.030) | +0.000 (0.030) | -0.059 to +0.059 | +0.010 (0.030) | -0.049 to +0.069 |
| logistic | effects, moderate prevalence | effect on the treated | 1 | 100 | 0.910 (0.030) | 0.851 to 0.969 | 0.900 (0.030) | 0.920 (0.030) | +0.010 (0.030) | -0.049 to +0.069 | +0.020 (0.030) | -0.039 to +0.079 |
| logistic | effects, moderate prevalence | subgroup effects | 1 | 100 | 0.904 (0.022) | 0.861 to 0.946 | 0.890 (0.024) | 0.900 (0.022) | +0.014 (0.011) | -0.007 to +0.035 | +0.010 (0.012) | -0.013 to +0.033 |
| logistic | effects, moderate prevalence | log risk ratio | 2 | 100 | 0.920 (0.030) | 0.861 to 0.979 | 0.890 (0.031) | 0.920 (0.030) | +0.030 (0.030) | -0.029 to +0.089 | +0.030 (0.030) | -0.029 to +0.089 |
| logistic | effects, moderate prevalence | log odds ratio | 2 | 100 | 0.910 (0.030) | 0.851 to 0.969 | 0.880 (0.033) | 0.910 (0.030) | +0.030 (0.030) | -0.029 to +0.089 | +0.030 (0.030) | -0.029 to +0.089 |
| logistic | effects, rare prevalence | individual effects | 2 | 100 | 0.886 (0.020) | 0.848 to 0.925 | 0.890 (0.019) | 0.893 (0.018) | -0.004 (0.011) | -0.024 to +0.017 | +0.003 (0.006) | -0.008 to +0.015 |
| logistic | effects, rare prevalence | band on individual effects | 3 | 100 | 0.800 (0.040) | 0.721 to 0.879 | 0.780 (0.042) | 0.780 (0.042) | +0.020 (0.032) | -0.043 to +0.083 | +0.000 (0.038) | -0.075 to +0.075 |
| logistic | effects, rare prevalence | average effect | 2 | 100 | 0.890 (0.031) | 0.829 to 0.951 | 0.870 (0.034) | 0.880 (0.033) | +0.020 (0.030) | -0.039 to +0.079 | +0.010 (0.030) | -0.049 to +0.069 |
| logistic | effects, rare prevalence | effect on the treated | 2 | 100 | 0.900 (0.030) | 0.841 to 0.959 | 0.890 (0.031) | 0.890 (0.031) | +0.010 (0.030) | -0.049 to +0.069 | +0.000 (0.030) | -0.059 to +0.059 |
| logistic | effects, rare prevalence | subgroup effects | 2 | 100 | 0.891 (0.027) | 0.838 to 0.944 | 0.884 (0.028) | 0.881 (0.028) | +0.008 (0.012) | -0.015 to +0.030 | -0.003 (0.012) | -0.026 to +0.020 |
| logistic | effects, rare prevalence | log risk ratio | 2 | 100 | 0.910 (0.030) | 0.851 to 0.969 | 0.890 (0.031) | 0.900 (0.030) | +0.020 (0.030) | -0.039 to +0.079 | +0.010 (0.030) | -0.049 to +0.069 |
| logistic | effects, rare prevalence | log odds ratio | 2 | 100 | 0.900 (0.030) | 0.841 to 0.959 | 0.900 (0.030) | 0.900 (0.030) | +0.000 (0.030) | -0.059 to +0.059 | +0.000 (0.030) | -0.059 to +0.059 |
| probit | small samples, strong signal | interior probability | 2 | 86 | 0.890 (0.010) | 0.871 to 0.909 | 0.889 (0.008) | 0.890 (0.009) | +0.001 (0.006) | -0.010 to +0.012 | +0.001 (0.005) | -0.010 to +0.011 |
| probit | small samples, strong signal | probability near 0 or 1 | 3 | 100 | 0.877 (0.018) | 0.842 to 0.913 | 0.876 (0.009) | 0.886 (0.017) | +0.001 (0.016) | -0.030 to +0.031 | +0.009 (0.015) | -0.020 to +0.038 |
| probit | small samples, strong signal | band on probabilities | 3 | 60 | 0.767 (0.055) | 0.660 to 0.874 | 0.683 (0.061) | 0.883 (0.042) | +0.083 (0.065) | -0.044 to +0.210 | +0.200 (0.062) | +0.078 to +0.322 |
| probit | near separation | interior probability | 3 | 76 | 0.874 (0.010) | 0.855 to 0.894 | 0.877 (0.007) | 0.876 (0.009) | -0.003 (0.005) | -0.013 to +0.007 | -0.002 (0.006) | -0.014 to +0.010 |
| probit | near separation | probability near 0 or 1 | 3 | 100 | 0.797 (0.024) | 0.750 to 0.843 | 0.741 (0.028) | 0.831 (0.023) | +0.056 (0.021) | +0.015 to +0.097 | +0.090 (0.025) | +0.041 to +0.140 |
| probit | near separation | band on probabilities | 3 | 75 | 0.520 (0.058) | 0.406 to 0.634 | 0.520 (0.058) | 0.600 (0.057) | +0.000 (0.054) | -0.105 to +0.105 | +0.080 (0.058) | -0.034 to +0.194 |
| probit | rare outcomes, 500 rows | interior probability | 2 | 82 | 0.884 (0.012) | 0.861 to 0.907 | 0.895 (0.009) | 0.877 (0.013) | -0.011 (0.009) | -0.028 to +0.005 | -0.018 (0.011) | -0.039 to +0.003 |
| probit | rare outcomes, 500 rows | probability near 0 or 1 | 3 | 100 | 0.841 (0.018) | 0.807 to 0.876 | 0.819 (0.021) | 0.853 (0.018) | +0.023 (0.016) | -0.009 to +0.054 | +0.035 (0.023) | -0.010 to +0.079 |
| probit | rare outcomes, 500 rows | band on probabilities | 3 | 100 | 0.650 (0.048) | 0.557 to 0.743 | 0.630 (0.049) | 0.720 (0.045) | +0.020 (0.050) | -0.078 to +0.118 | +0.090 (0.060) | -0.028 to +0.208 |
| probit | rare outcomes, 500 rows | log risk ratio | 2 | 100 | 0.920 (0.030) | 0.861 to 0.979 | 0.920 (0.030) | 0.920 (0.030) | +0.000 (0.030) | -0.059 to +0.059 | +0.000 (0.030) | -0.059 to +0.059 |
| probit | rare outcomes, 10,000 rows | interior probability | 2 | 20 | 0.881 (0.008) | 0.865 to 0.898 | 0.878 (0.010) | 0.890 (0.009) | +0.003 (0.003) | -0.003 to +0.010 | +0.012 (0.006) | +0.001 to +0.023 |
| probit | rare outcomes, 10,000 rows | probability near 0 or 1 | 3 | 20 | 0.818 (0.046) | 0.728 to 0.907 | 0.794 (0.048) | 0.830 (0.047) | +0.024 (0.007) | +0.011 to +0.037 | +0.036 (0.007) | +0.022 to +0.050 |
| probit | rare outcomes, 10,000 rows | band on probabilities | 3 | 20 | 0.350 (0.107) | 0.141 to 0.559 | 0.200 (0.092) | 0.350 (0.109) | +0.150 (0.129) | -0.102 to +0.402 | +0.150 (0.081) | -0.009 to +0.309 |
| probit | rare outcomes, 10,000 rows | log risk ratio | 2 | 20 | 0.750 (0.098) | 0.558 to 0.942 | 0.800 (0.092) | 0.750 (0.099) | -0.050 (0.067) | -0.181 to +0.081 | -0.050 (0.088) | -0.222 to +0.122 |
| probit | many predictors | interior probability | 2 | 87 | 0.891 (0.007) | 0.878 to 0.904 | 0.898 (0.005) | 0.890 (0.007) | -0.007 (0.005) | -0.018 to +0.003 | -0.008 (0.005) | -0.018 to +0.002 |
| probit | many predictors | probability near 0 or 1 | 3 | 67 | 0.808 (0.031) | 0.747 to 0.869 | 0.815 (0.030) | 0.812 (0.030) | -0.008 (0.017) | -0.041 to +0.026 | -0.003 (0.023) | -0.049 to +0.043 |
| probit | many predictors | band on probabilities | 3 | 100 | 0.670 (0.046) | 0.580 to 0.760 | 0.640 (0.048) | 0.640 (0.048) | +0.030 (0.047) | -0.062 to +0.122 | +0.000 (0.047) | -0.092 to +0.092 |
| probit | moderate control | interior probability | 1 | 100 | 0.895 (0.005) | 0.885 to 0.906 | 0.898 (0.004) | 0.896 (0.006) | -0.003 (0.004) | -0.011 to +0.005 | -0.003 (0.004) | -0.011 to +0.005 |
| probit | moderate control | probability near 0 or 1 | 3 | 83 | 0.875 (0.013) | 0.849 to 0.901 | 0.886 (0.007) | 0.877 (0.014) | -0.010 (0.011) | -0.032 to +0.011 | -0.009 (0.010) | -0.029 to +0.011 |
| probit | moderate control | band on probabilities | 3 | 100 | 0.870 (0.034) | 0.804 to 0.936 | 0.880 (0.033) | 0.840 (0.037) | -0.010 (0.033) | -0.075 to +0.055 | -0.040 (0.030) | -0.099 to +0.019 |
| probit | sampler loop | interior probability | 1 | 100 | 0.888 (0.006) | 0.876 to 0.901 | 0.896 (0.004) | 0.889 (0.006) | -0.008 (0.005) | -0.018 to +0.002 | -0.007 (0.005) | -0.016 to +0.002 |
| probit | sampler loop | probability near 0 or 1 | 3 | 86 | 0.891 (0.009) | 0.873 to 0.910 | 0.891 (0.006) | 0.899 (0.008) | +0.001 (0.008) | -0.015 to +0.016 | +0.008 (0.007) | -0.006 to +0.022 |
| probit | sampler loop | band on probabilities | 3 | 100 | 0.790 (0.041) | 0.710 to 0.870 | 0.790 (0.041) | 0.820 (0.039) | +0.000 (0.050) | -0.098 to +0.098 | +0.030 (0.047) | -0.062 to +0.122 |
| probit | stan4bart, twins | interior probability | 1 | 100 (move 12) | 0.897 (0.005) | 0.887 to 0.907 | 0.896 (0.004) | 0.896 (0.009) | +0.001 (0.003) | -0.004 to +0.007 | +0.011 (0.007) | -0.003 to +0.025 |
| probit | stan4bart, twins | probability near 0 or 1 | 3 | 90 (move 11) | 0.899 (0.006) | 0.887 to 0.911 | 0.888 (0.008) | 0.884 (0.013) | +0.010 (0.006) | -0.002 to +0.022 | +0.011 (0.013) | -0.015 to +0.037 |
| probit | stan4bart, twins | group intercepts | 1 | 100 (move 12) | 0.914 (0.008) | 0.898 to 0.929 | 0.910 (0.008) | 0.865 (0.047) | +0.004 (0.004) | -0.005 to +0.012 | +0.002 (0.013) | -0.023 to +0.026 |
| probit | stan4bart, twins | group sd | 1 | 100 (move 12) | 0.930 (0.030) | 0.871 to 0.989 | 0.950 (0.030) | 1.000 (0.087) | -0.020 (0.030) | -0.079 to +0.039 | +0.000 (0.087) | -0.170 to +0.170 |
| probit | stan4bart, census regions | interior probability | 1 | 99 | 0.885 (0.007) | 0.872 to 0.899 | 0.895 (0.005) | 0.886 (0.007) | -0.010 (0.004) | -0.018 to -0.002 | -0.009 (0.005) | -0.018 to -0.000 |
| probit | stan4bart, census regions | probability near 0 or 1 | 3 | 100 | 0.862 (0.014) | 0.834 to 0.890 | 0.848 (0.016) | 0.875 (0.014) | +0.014 (0.011) | -0.007 to +0.035 | +0.027 (0.015) | -0.002 to +0.057 |
| probit | stan4bart, census regions | group intercepts | 1 | 100 | 0.879 (0.015) | 0.849 to 0.908 | 0.870 (0.017) | 0.887 (0.016) | +0.009 (0.014) | -0.019 to +0.037 | +0.017 (0.015) | -0.013 to +0.047 |
| probit | stan4bart, census regions | group sd | 1 | 100 | 0.910 (0.030) | 0.851 to 0.969 | 0.880 (0.033) | 0.910 (0.030) | +0.030 (0.030) | -0.029 to +0.089 | +0.030 (0.033) | -0.034 to +0.094 |
| probit | effects, moderate prevalence | individual effects | 2 | 100 | 0.908 (0.012) | 0.884 to 0.932 | 0.905 (0.013) | 0.907 (0.013) | +0.003 (0.004) | -0.004 to +0.011 | +0.002 (0.004) | -0.006 to +0.009 |
| probit | effects, moderate prevalence | band on individual effects | 3 | 100 | 0.790 (0.041) | 0.710 to 0.870 | 0.810 (0.039) | 0.820 (0.039) | -0.020 (0.030) | -0.079 to +0.039 | +0.010 (0.030) | -0.049 to +0.069 |
| probit | effects, moderate prevalence | average effect | 1 | 100 | 0.920 (0.030) | 0.861 to 0.979 | 0.920 (0.030) | 0.900 (0.030) | +0.000 (0.030) | -0.059 to +0.059 | -0.020 (0.030) | -0.079 to +0.039 |
| probit | effects, moderate prevalence | effect on the treated | 1 | 100 | 0.920 (0.030) | 0.861 to 0.979 | 0.920 (0.030) | 0.910 (0.030) | +0.000 (0.030) | -0.059 to +0.059 | -0.010 (0.030) | -0.069 to +0.049 |
| probit | effects, moderate prevalence | subgroup effects | 1 | 100 | 0.920 (0.018) | 0.886 to 0.954 | 0.916 (0.020) | 0.900 (0.021) | +0.004 (0.011) | -0.017 to +0.025 | -0.016 (0.011) | -0.037 to +0.005 |
| probit | effects, moderate prevalence | log risk ratio | 2 | 100 | 0.930 (0.030) | 0.871 to 0.989 | 0.920 (0.030) | 0.910 (0.030) | +0.010 (0.030) | -0.049 to +0.069 | -0.010 (0.030) | -0.069 to +0.049 |
| probit | effects, moderate prevalence | log odds ratio | 2 | 100 | 0.930 (0.030) | 0.871 to 0.989 | 0.920 (0.030) | 0.920 (0.030) | +0.010 (0.030) | -0.049 to +0.069 | +0.000 (0.030) | -0.059 to +0.059 |
| probit | effects, rare prevalence | individual effects | 2 | 100 | 0.918 (0.013) | 0.894 to 0.943 | 0.916 (0.013) | 0.917 (0.013) | +0.003 (0.004) | -0.005 to +0.010 | +0.002 (0.005) | -0.009 to +0.012 |
| probit | effects, rare prevalence | band on individual effects | 3 | 100 | 0.790 (0.041) | 0.710 to 0.870 | 0.710 (0.046) | 0.700 (0.046) | +0.080 (0.037) | +0.007 to +0.153 | -0.010 (0.036) | -0.081 to +0.061 |
| probit | effects, rare prevalence | average effect | 2 | 100 | 0.930 (0.030) | 0.871 to 0.989 | 0.920 (0.030) | 0.930 (0.030) | +0.010 (0.030) | -0.049 to +0.069 | +0.010 (0.030) | -0.049 to +0.069 |
| probit | effects, rare prevalence | effect on the treated | 2 | 100 | 0.920 (0.030) | 0.861 to 0.979 | 0.920 (0.030) | 0.930 (0.030) | +0.000 (0.030) | -0.059 to +0.059 | +0.010 (0.030) | -0.049 to +0.069 |
| probit | effects, rare prevalence | subgroup effects | 2 | 100 | 0.924 (0.021) | 0.884 to 0.965 | 0.912 (0.023) | 0.921 (0.022) | +0.012 (0.012) | -0.011 to +0.035 | +0.009 (0.012) | -0.014 to +0.032 |
| probit | effects, rare prevalence | log risk ratio | 2 | 100 | 0.910 (0.030) | 0.851 to 0.969 | 0.900 (0.030) | 0.920 (0.030) | +0.010 (0.030) | -0.049 to +0.069 | +0.020 (0.030) | -0.039 to +0.079 |
| probit | effects, rare prevalence | log odds ratio | 2 | 100 | 0.920 (0.030) | 0.861 to 0.979 | 0.920 (0.030) | 0.930 (0.030) | +0.000 (0.030) | -0.059 to +0.059 | +0.010 (0.030) | -0.049 to +0.069 |
| probit | propensity and weights | individual effects | 2 | 100 | 0.887 (0.016) | 0.856 to 0.918 | 0.897 (0.015) | 0.883 (0.017) | -0.010 (0.006) | -0.021 to +0.002 | -0.014 (0.007) | -0.029 to +0.001 |
| probit | propensity and weights | band on individual effects | 3 | 100 | 0.770 (0.043) | 0.686 to 0.854 | 0.870 (0.034) | 0.810 (0.039) | -0.100 (0.039) | -0.176 to -0.024 | -0.060 (0.037) | -0.133 to +0.013 |
| probit | propensity and weights | average effect | 1 | 100 | 0.900 (0.030) | 0.841 to 0.959 | 0.920 (0.030) | 0.910 (0.030) | -0.020 (0.030) | -0.079 to +0.039 | -0.010 (0.030) | -0.069 to +0.049 |
| probit | propensity and weights | effect on the treated | 1 | 100 | 0.910 (0.030) | 0.851 to 0.969 | 0.940 (0.030) | 0.920 (0.030) | -0.030 (0.030) | -0.089 to +0.029 | -0.020 (0.030) | -0.079 to +0.039 |
| probit | propensity and weights | subgroup effects | 1 | 100 | 0.894 (0.024) | 0.846 to 0.942 | 0.907 (0.023) | 0.912 (0.021) | -0.014 (0.011) | -0.035 to +0.007 | +0.005 (0.011) | -0.016 to +0.026 |
| probit | propensity and weights | propensity | 1 | 100 | 0.878 (0.009) | 0.860 to 0.896 | 0.864 (0.012) | 0.882 (0.009) | +0.014 (0.011) | -0.007 to +0.035 | +0.018 (0.014) | -0.009 to +0.046 |
| probit | propensity and weights | inverse weights | 1 | 100 | 0.935 (0.003) | 0.929 to 0.942 | 0.934 (0.004) | 0.935 (0.004) | +0.001 (0.001) | -0.001 to +0.004 | +0.001 (0.001) | -0.002 to +0.003 |
| probit | propensity and weights | inverse-weighted effect | 1 | 100 | 0.840 (0.031) | 0.780 to 0.900 | 0.855 (0.030) | 0.840 (0.032) | -0.015 (0.021) | -0.057 to +0.027 | -0.015 (0.021) | -0.057 to +0.027 |
| probit | propensity and weights | weighted effect | 1 | 100 | 0.910 (0.030) | 0.851 to 0.969 | 0.920 (0.030) | 0.900 (0.030) | -0.010 (0.030) | -0.069 to +0.049 | -0.020 (0.030) | -0.079 to +0.039 |
| probit | propensity and weights | weights effective size | 1 | 100 | 0.870 (0.033) | 0.805 to 0.935 | 0.840 (0.037) | 0.880 (0.033) | +0.030 (0.030) | -0.029 to +0.089 | +0.040 (0.031) | -0.021 to +0.101 |

## Appendix D. Every long-run reading

Simulated and designed regimes. "Long runs passed" counts runs attempted. "Passing runs" is the study's reading;
"every run, worse half" scores every run against the regime's worse half (section 2), was chosen after the data
and is descriptive; the move's own figure is its default scored over every run. Intervals are 95 percent,
Student's t on the runs with a value less one; a passing run with no rows of a class adds nothing to that reading.
A blank interval means one passing run.

| link | regime | estimand | tier | long runs passed | shortfall, passing runs | 95% interval | shortfall, every run, worse half | 95% interval | the move's own, every run |
|---|---|---|---|---|---|---|---|---|---|
| logistic | small samples, strong signal | interior probability | 2 | 9 of 24 | +0.018 (0.007) | +0.002 to +0.034 | +0.041 (0.010) | +0.020 to +0.062 | +0.003 |
| logistic | small samples, strong signal | probability near 0 or 1 | 3 | 9 of 24 | +0.031 (0.012) | +0.004 to +0.058 | +0.085 (0.018) | +0.047 to +0.123 | +0.002 |
| logistic | small samples, strong signal | band on probabilities | 3 | 9 of 24 | +0.087 (0.027) | +0.002 to +0.172 |  |  |  |
| logistic | near separation | interior probability | 3 | 2 of 12 | +0.043 (0.004) | -0.006 to +0.092 | +0.109 (0.031) | +0.035 to +0.184 | +0.008 |
| logistic | near separation | probability near 0 or 1 | 3 | 2 of 12 | +0.051 (0.009) | -0.062 to +0.164 | +0.233 (0.059) | +0.103 to +0.363 | +0.006 |
| logistic | near separation | band on probabilities | 3 | 2 of 12 | +0.292 (0.047) | -0.309 to +0.893 |  |  |  |
| logistic | rare outcomes, 500 rows | interior probability | 2 | 4 of 12 | +0.007 (0.008) | -0.019 to +0.034 | +0.013 (0.007) | -0.004 to +0.030 | +0.005 |
| logistic | rare outcomes, 500 rows | probability near 0 or 1 | 3 | 4 of 12 | +0.018 (0.013) | -0.024 to +0.060 | +0.077 (0.036) | -0.002 to +0.156 | +0.002 |
| logistic | rare outcomes, 500 rows | band on probabilities | 3 | 4 of 12 | +0.087 (0.035) | -0.025 to +0.198 |  |  |  |
| logistic | rare outcomes, 500 rows | log risk ratio | 2 | 4 of 12 | +0.000 (0.006) | -0.020 to +0.020 | +0.005 (0.007) | -0.010 to +0.019 | -0.000 |
| logistic | rare outcomes, 10,000 rows | interior probability | 2 | 0 of 6 |  |  | +0.003 (0.003) | -0.007 to +0.012 | +0.008 |
| logistic | rare outcomes, 10,000 rows | probability near 0 or 1 | 3 | 0 of 6 |  |  | +0.150 (0.148) | -0.230 to +0.529 | +0.056 |
| logistic | rare outcomes, 10,000 rows | log risk ratio | 2 | 0 of 6 |  |  | -0.009 (0.009) | -0.033 to +0.015 | -0.007 |
| logistic | many predictors | interior probability | 2 | 3 of 6 | -0.003 (0.006) | -0.030 to +0.025 | +0.023 (0.017) | -0.023 to +0.069 | +0.015 |
| logistic | many predictors | probability near 0 or 1 | 3 | 3 of 6 | +0.001 (0.010) | -0.128 to +0.131 | +0.088 (0.044) | -0.033 to +0.209 | +0.014 |
| logistic | many predictors | band on probabilities | 3 | 3 of 6 | +0.070 (0.028) | -0.051 to +0.191 |  |  |  |
| logistic | moderate control | interior probability | 1 | 6 of 6 | +0.015 (0.004) | +0.006 to +0.024 | +0.016 (0.004) | +0.006 to +0.026 | +0.005 |
| logistic | moderate control | probability near 0 or 1 | 3 | 6 of 6 | +0.014 (0.004) | +0.004 to +0.024 | +0.018 (0.003) | +0.011 to +0.025 | +0.002 |
| logistic | moderate control | band on probabilities | 3 | 6 of 6 | +0.096 (0.025) | +0.031 to +0.162 |  |  |  |
| logistic | sampler loop | interior probability | 1 | 8 of 12 | +0.013 (0.005) | +0.002 to +0.024 | +0.035 (0.013) | +0.006 to +0.065 | +0.005 |
| logistic | sampler loop | probability near 0 or 1 | 3 | 8 of 12 | +0.019 (0.006) | +0.005 to +0.034 | +0.073 (0.030) | +0.004 to +0.142 | +0.003 |
| logistic | sampler loop | band on probabilities | 3 | 8 of 12 | +0.072 (0.013) | +0.042 to +0.102 |  |  |  |
| logistic | effects, moderate prevalence | individual effects | 2 | 5 of 6 | +0.003 (0.002) | -0.003 to +0.008 | +0.004 (0.001) | +0.001 to +0.007 | -0.001 |
| logistic | effects, moderate prevalence | band on individual effects | 3 | 5 of 6 | +0.023 (0.010) | -0.006 to +0.052 |  |  |  |
| logistic | effects, moderate prevalence | average effect | 1 | 5 of 6 | +0.002 (0.003) | -0.007 to +0.011 | +0.002 (0.003) | -0.005 to +0.009 | -0.001 |
| logistic | effects, moderate prevalence | effect on the treated | 1 | 5 of 6 | +0.004 (0.003) | -0.003 to +0.011 | +0.004 (0.002) | -0.003 to +0.010 | +0.001 |
| logistic | effects, moderate prevalence | subgroup effects | 1 | 5 of 6 | +0.002 (0.002) | -0.004 to +0.009 | +0.003 (0.002) | -0.003 to +0.009 | -0.000 |
| logistic | effects, moderate prevalence | log risk ratio | 2 | 5 of 6 | +0.002 (0.004) | -0.009 to +0.013 | +0.002 (0.004) | -0.007 to +0.012 | -0.003 |
| logistic | effects, moderate prevalence | log odds ratio | 2 | 5 of 6 | -0.002 (0.003) | -0.010 to +0.007 | +0.002 (0.001) | -0.001 to +0.005 | -0.000 |
| logistic | effects, rare prevalence | individual effects | 2 | 4 of 6 | +0.001 (0.002) | -0.007 to +0.008 | +0.075 (0.082) | -0.136 to +0.286 | +0.001 |
| logistic | effects, rare prevalence | band on individual effects | 3 | 4 of 6 | +0.043 (0.026) | -0.039 to +0.125 |  |  |  |
| logistic | effects, rare prevalence | average effect | 2 | 4 of 6 | -0.000 (0.004) | -0.014 to +0.013 | -0.004 (0.006) | -0.020 to +0.012 | +0.002 |
| logistic | effects, rare prevalence | effect on the treated | 2 | 4 of 6 | -0.001 (0.005) | -0.016 to +0.014 | -0.001 (0.004) | -0.011 to +0.009 | +0.005 |
| logistic | effects, rare prevalence | subgroup effects | 2 | 4 of 6 | -0.001 (0.005) | -0.017 to +0.015 | +0.006 (0.007) | -0.014 to +0.025 | -0.002 |
| logistic | effects, rare prevalence | log risk ratio | 2 | 4 of 6 | -0.001 (0.004) | -0.015 to +0.013 | -0.003 (0.005) | -0.015 to +0.010 | -0.001 |
| logistic | effects, rare prevalence | log odds ratio | 2 | 4 of 6 | -0.002 (0.006) | -0.021 to +0.018 | -0.004 (0.005) | -0.017 to +0.008 | -0.003 |
| logistic | multiple treatments, null design | unit contrasts | 1 | 4 of 4 | +0.003 (0.003) | -0.006 to +0.013 | +0.003 (0.003) | -0.007 to +0.014 | -0.005 |
| logistic | multiple treatments, null design | average contrasts | 1 | 4 of 4 | +0.003 (0.003) | -0.005 to +0.012 | +0.003 (0.003) | -0.006 to +0.013 | -0.003 |
| logistic | multiple treatments, null design | unit band | 1 | 4 of 4 | +0.005 (0.005) | -0.011 to +0.020 |  |  |  |
| logistic | multiple treatments, null design | overall band | 1 | 4 of 4 | +0.048 (0.008) | +0.022 to +0.075 |  |  |  |
| probit | small samples, strong signal | interior probability | 2 | 20 of 24 | +0.011 (0.006) | -0.002 to +0.023 | +0.013 (0.006) | +0.000 to +0.027 | +0.014 |
| probit | small samples, strong signal | probability near 0 or 1 | 3 | 20 of 24 | +0.015 (0.007) | +0.001 to +0.029 | +0.034 (0.013) | +0.008 to +0.060 | +0.012 |
| probit | small samples, strong signal | band on probabilities | 3 | 20 of 24 | +0.112 (0.021) | +0.066 to +0.159 |  |  |  |
| probit | near separation | interior probability | 3 | 3 of 6 | +0.002 (0.005) | -0.018 to +0.022 | +0.006 (0.005) | -0.006 to +0.019 | +0.029 |
| probit | near separation | probability near 0 or 1 | 3 | 3 of 6 | +0.012 (0.008) | -0.021 to +0.044 | +0.064 (0.026) | -0.003 to +0.131 | +0.021 |
| probit | near separation | band on probabilities | 3 | 3 of 6 | +0.168 (0.051) | -0.052 to +0.389 |  |  |  |
| probit | rare outcomes, 500 rows | interior probability | 2 | 7 of 12 | +0.009 (0.007) | -0.007 to +0.026 | +0.014 (0.007) | -0.001 to +0.029 | +0.013 |
| probit | rare outcomes, 500 rows | probability near 0 or 1 | 3 | 7 of 12 | +0.016 (0.006) | +0.000 to +0.032 | +0.037 (0.017) | +0.001 to +0.074 | +0.019 |
| probit | rare outcomes, 500 rows | band on probabilities | 3 | 7 of 12 | +0.112 (0.025) | +0.050 to +0.174 |  |  |  |
| probit | rare outcomes, 500 rows | log risk ratio | 2 | 7 of 12 | +0.012 (0.006) | -0.002 to +0.026 | +0.004 (0.009) | -0.016 to +0.023 | +0.003 |
| probit | rare outcomes, 10,000 rows | interior probability | 2 | 0 of 6 |  |  | +0.060 (0.021) | +0.005 to +0.115 | +0.051 |
| probit | rare outcomes, 10,000 rows | probability near 0 or 1 | 3 | 0 of 6 |  |  | +0.140 (0.097) | -0.110 to +0.390 | +0.129 |
| probit | rare outcomes, 10,000 rows | log risk ratio | 2 | 0 of 6 |  |  | +0.034 (0.024) | -0.026 to +0.095 | +0.034 |
| probit | many predictors | interior probability | 2 | 3 of 6 | -0.004 (0.008) | -0.040 to +0.032 | +0.009 (0.010) | -0.019 to +0.038 | +0.005 |
| probit | many predictors | probability near 0 or 1 | 3 | 3 of 6 | -0.006 (0.005) | -0.069 to +0.056 | +0.029 (0.020) | -0.028 to +0.085 | +0.003 |
| probit | many predictors | band on probabilities | 3 | 3 of 6 | +0.100 (0.011) | +0.051 to +0.149 |  |  |  |
| probit | moderate control | interior probability | 1 | 6 of 6 | -0.003 (0.003) | -0.011 to +0.005 | -0.003 (0.003) | -0.012 to +0.006 | +0.000 |
| probit | moderate control | probability near 0 or 1 | 3 | 6 of 6 | +0.004 (0.006) | -0.014 to +0.021 | +0.004 (0.007) | -0.016 to +0.023 | -0.001 |
| probit | moderate control | band on probabilities | 3 | 6 of 6 | +0.033 (0.014) | -0.004 to +0.070 |  |  |  |
| probit | sampler loop | interior probability | 1 | 6 of 6 | +0.004 (0.003) | -0.005 to +0.012 | +0.004 (0.004) | -0.006 to +0.013 | +0.007 |
| probit | sampler loop | probability near 0 or 1 | 3 | 6 of 6 | -0.003 (0.006) | -0.019 to +0.013 | -0.002 (0.005) | -0.016 to +0.013 | +0.008 |
| probit | sampler loop | band on probabilities | 3 | 6 of 6 | +0.075 (0.026) | +0.007 to +0.142 |  |  |  |
| probit | stan4bart, twins | interior probability | 1 | 6 of 6 | +0.002 (0.002) | -0.003 to +0.008 | +0.002 (0.002) | -0.003 to +0.008 | +0.002 |
| probit | stan4bart, twins | probability near 0 or 1 | 3 | 6 of 6 | -0.003 (0.005) | -0.018 to +0.011 | +0.002 (0.004) | -0.010 to +0.014 | +0.009 |
| probit | stan4bart, twins | group intercepts | 1 | 6 of 6 | +0.002 (0.001) | -0.001 to +0.006 | +0.003 (0.001) | -0.000 to +0.006 | +0.001 |
| probit | stan4bart, twins | group sd | 1 | 6 of 6 | +0.002 (0.005) | -0.010 to +0.014 | +0.002 (0.005) | -0.011 to +0.016 | +0.001 |
| probit | stan4bart, census regions | interior probability | 1 | 9 of 24 | +0.008 (0.003) | +0.001 to +0.014 | +0.010 (0.003) | +0.003 to +0.017 | +0.007 |
| probit | stan4bart, census regions | probability near 0 or 1 | 3 | 9 of 24 | +0.012 (0.004) | +0.004 to +0.021 | +0.035 (0.011) | +0.013 to +0.057 | +0.016 |
| probit | stan4bart, census regions | group intercepts | 1 | 9 of 24 | +0.010 (0.005) | -0.002 to +0.021 | +0.031 (0.009) | +0.012 to +0.049 | +0.022 |
| probit | stan4bart, census regions | group sd | 1 | 9 of 24 | +0.004 (0.003) | -0.003 to +0.011 | +0.029 (0.008) | +0.012 to +0.046 | +0.024 |
| probit | effects, moderate prevalence | individual effects | 2 | 6 of 6 | +0.000 (0.003) | -0.007 to +0.008 | +0.000 (0.003) | -0.007 to +0.008 | +0.001 |
| probit | effects, moderate prevalence | band on individual effects | 3 | 6 of 6 | +0.027 (0.006) | +0.010 to +0.043 |  |  |  |
| probit | effects, moderate prevalence | average effect | 1 | 6 of 6 | -0.001 (0.002) | -0.006 to +0.003 | -0.000 (0.001) | -0.004 to +0.003 | -0.002 |
| probit | effects, moderate prevalence | effect on the treated | 1 | 6 of 6 | +0.000 (0.002) | -0.004 to +0.005 | +0.000 (0.002) | -0.004 to +0.005 | -0.001 |
| probit | effects, moderate prevalence | subgroup effects | 1 | 6 of 6 | -0.001 (0.002) | -0.007 to +0.005 | -0.001 (0.003) | -0.008 to +0.006 | -0.001 |
| probit | effects, moderate prevalence | log risk ratio | 2 | 6 of 6 | -0.002 (0.002) | -0.008 to +0.003 | +0.000 (0.002) | -0.005 to +0.005 | -0.000 |
| probit | effects, moderate prevalence | log odds ratio | 2 | 6 of 6 | -0.001 (0.002) | -0.007 to +0.005 | +0.001 (0.002) | -0.004 to +0.005 | -0.001 |
| probit | effects, rare prevalence | individual effects | 2 | 5 of 6 | +0.005 (0.005) | -0.009 to +0.018 | +0.006 (0.005) | -0.008 to +0.019 | -0.001 |
| probit | effects, rare prevalence | band on individual effects | 3 | 5 of 6 | +0.057 (0.024) | -0.010 to +0.124 |  |  |  |
| probit | effects, rare prevalence | average effect | 2 | 5 of 6 | -0.010 (0.003) | -0.018 to -0.001 | -0.006 (0.004) | -0.017 to +0.005 | -0.005 |
| probit | effects, rare prevalence | effect on the treated | 2 | 5 of 6 | -0.008 (0.003) | -0.017 to +0.001 | -0.005 (0.003) | -0.014 to +0.004 | -0.003 |
| probit | effects, rare prevalence | subgroup effects | 2 | 5 of 6 | -0.007 (0.003) | -0.015 to +0.000 | -0.003 (0.003) | -0.012 to +0.006 | -0.005 |
| probit | effects, rare prevalence | log risk ratio | 2 | 5 of 6 | -0.009 (0.003) | -0.016 to -0.002 | -0.004 (0.004) | -0.014 to +0.006 | -0.004 |
| probit | effects, rare prevalence | log odds ratio | 2 | 5 of 6 | -0.009 (0.003) | -0.016 to -0.001 | -0.004 (0.004) | -0.014 to +0.006 | -0.004 |
| probit | propensity and weights | individual effects | 2 | 4 of 6 | -0.006 (0.006) | -0.024 to +0.012 | +0.001 (0.007) | -0.017 to +0.020 | +0.029 |
| probit | propensity and weights | band on individual effects | 3 | 4 of 6 | +0.038 (0.026) | -0.043 to +0.120 |  |  |  |
| probit | propensity and weights | average effect | 1 | 4 of 6 | +0.002 (0.002) | -0.005 to +0.009 | -0.001 (0.003) | -0.008 to +0.006 | -0.001 |
| probit | propensity and weights | effect on the treated | 1 | 4 of 6 | +0.002 (0.002) | -0.004 to +0.008 | -0.002 (0.003) | -0.009 to +0.006 | -0.000 |
| probit | propensity and weights | subgroup effects | 1 | 4 of 6 | +0.000 (0.001) | -0.003 to +0.003 | -0.002 (0.002) | -0.008 to +0.004 | -0.003 |
| probit | propensity and weights | propensity | 1 | 4 of 6 | +0.003 (0.001) | -0.001 to +0.006 | +0.029 (0.026) | -0.036 to +0.095 | +0.015 |
| probit | propensity and weights | inverse weights | 1 | 4 of 6 | -0.031 (0.005) | -0.048 to -0.015 | -0.039 (0.008) | -0.061 to -0.017 | -0.041 |
| probit | propensity and weights | inverse-weighted effect | 1 | 4 of 6 | +0.005 (0.005) | -0.009 to +0.020 | -0.002 (0.010) | -0.028 to +0.024 | -0.007 |
| probit | propensity and weights | weighted effect | 1 | 4 of 6 | +0.004 (0.002) | -0.002 to +0.010 | -0.001 (0.003) | -0.008 to +0.007 | +0.001 |
| probit | propensity and weights | weights effective size | 1 | 4 of 6 | +0.003 (0.002) | -0.004 to +0.009 | +0.011 (0.010) | -0.015 to +0.037 | +0.012 |
| probit | multiple treatments, null design | unit contrasts | 1 | 3 of 4 | -0.005 (0.006) | -0.029 to +0.019 | +0.002 (0.008) | -0.023 to +0.026 | -0.003 |
| probit | multiple treatments, null design | average contrasts | 1 | 3 of 4 | -0.004 (0.005) | -0.027 to +0.019 | +0.001 (0.006) | -0.020 to +0.021 | -0.002 |
| probit | multiple treatments, null design | unit band | 1 | 3 of 4 | -0.003 (0.008) | -0.035 to +0.029 |  |  |  |
| probit | multiple treatments, null design | overall band | 1 | 3 of 4 | +0.088 (0.030) | -0.043 to +0.219 |  |  |  |
| probit | weighted effect, base rate 0.05 | individual effects | 2 | 0 of 6 |  |  | +0.017 (0.007) | +0.000 to +0.034 | +0.023 |
| probit | weighted effect, base rate 0.05 | average effect | 1 | 0 of 6 |  |  | -0.002 (0.008) | -0.021 to +0.018 | +0.006 |
| probit | weighted effect, base rate 0.05 | effect on the treated | 1 | 0 of 6 |  |  | -0.006 (0.004) | -0.017 to +0.006 | -0.001 |
| probit | weighted effect, base rate 0.05 | subgroup effects | 1 | 0 of 6 |  |  | +0.005 (0.008) | -0.014 to +0.024 | +0.012 |
| probit | weighted effect, base rate 0.05 | log risk ratio | 2 | 0 of 6 |  |  | -0.012 (0.006) | -0.026 to +0.002 | +0.002 |
| probit | weighted effect, base rate 0.05 | log odds ratio | 2 | 0 of 6 |  |  | -0.011 (0.005) | -0.025 to +0.002 | +0.003 |
| probit | weighted effect, base rate 0.05 | weighted effect | 1 | 0 of 6 |  |  | -0.005 (0.005) | -0.018 to +0.009 | +0.003 |
| probit | weighted effect, base rate 0.05 | largest weight | 1 | 0 of 6 |  |  | -0.100 (0.000) | -0.100 to -0.100 | -0.100 |
| probit | weighted effect, base rate 0.30 | individual effects | 2 | 1 of 6 | +0.005 |  | +0.005 (0.012) | -0.026 to +0.036 | +0.027 |
| probit | weighted effect, base rate 0.30 | band on individual effects | 3 | 1 of 6 | +0.112 |  |  |  |  |
| probit | weighted effect, base rate 0.30 | average effect | 1 | 1 of 6 | -0.004 |  | -0.001 (0.003) | -0.008 to +0.006 | -0.003 |
| probit | weighted effect, base rate 0.30 | effect on the treated | 1 | 1 of 6 | -0.005 |  | +0.003 (0.002) | -0.002 to +0.009 | +0.001 |
| probit | weighted effect, base rate 0.30 | subgroup effects | 1 | 1 of 6 | -0.004 |  | +0.002 (0.003) | -0.005 to +0.010 | +0.000 |
| probit | weighted effect, base rate 0.30 | log risk ratio | 2 | 1 of 6 | +0.000 |  | -0.002 (0.003) | -0.010 to +0.007 | -0.005 |
| probit | weighted effect, base rate 0.30 | log odds ratio | 2 | 1 of 6 | -0.000 |  | -0.001 (0.003) | -0.009 to +0.007 | -0.003 |
| probit | weighted effect, base rate 0.30 | weighted effect | 1 | 1 of 6 | -0.004 |  | +0.003 (0.003) | -0.004 to +0.009 | -0.003 |
| probit | weighted effect, base rate 0.30 | largest weight | 1 | 1 of 6 | -0.100 |  | -0.100 (0.000) | -0.100 to -0.100 | -0.100 |

## Appendix E. How the stopping was replayed

For each of the 21 calibration regimes, the stopping rule was rewritten from the plan and checked against the stored
look records: it reproduces all 39 stop-or-continue decisions and 173 of 174 readings, the one difference a band,
which never decided a stop. Each regime's stored replications were taken as the population. A replay draws a
sequence of replications with replacement, applies the rule at each look, and records every estimate where it
stops; 4,000 replays per regime. Bias is the replayed mean at the stop less the pooled value of the stored set, over
all stops and given the stop the regime actually took, each with its Monte Carlo standard error. Interval coverage
is the share of replays whose 95 percent interval at the stop contains the stored set's value, compared with fixed
counts equal to the first and second look, which separates the effect of stopping from that of a small count.
Standard errors in the replay are linearized; they fall within 0.92 to 1.04 of the stored bootstrap values. The
long runs were replayed the same way with a simplified rule (the no-shortfall bound and the trigger to continue),
which agrees with all 28 stored decisions.

The literature on sampler comparisons asks for a Monte Carlo standard error on every estimate and allows adding
replications (Morris, White and Crowther 2019); it does not treat the bias of a stop chosen on the data, so the
replay sizes it directly.

## Appendix F. Rulings that shape this reading

- An off-nominal long told fit stops its regime only if it also fails at a longer run (dec-B555); the two probit
  readings of appendix A are kept with a note.
- Real datasets read one at a time, with pooled figures beside them labeled as covering only those that passed
  (dec-B532).
- Estimands with one value a fit may read on long runs alone (dec-B533).
- Where accepted long runs over-cover, the readings are kept with a note (dec-B534).
- The long runs that failed were not run further (dec-B531, then dec-B537).
- Pricing follows the sequence of section 12 (dec-B530).
- The colleagues' multiple-treatments case did not run; an amendment's slot stays, about 5 core-hours (dec-B529).
- The readings are given as estimates with standard errors and intervals, without pass or fail classes; groupings
  chosen after the data are labeled so; probit evidence is given arm by arm against nominal; coverage per fit is
  given beside the pooled figure where the two differ (dec-A252, calls 7, 8, 24 and 25, 2026-12-10).

## Appendix G. Evidence

All paths are under `scratch/` in the main checkout (not shipped, not tracked). One script recomputes every
estimate, standard error and interval below from the stored records and checks them against the study's stored
readings: `kfae-writer/estimates.R`, whose printed output is `kfae-writer/out/estimates.txt` and whose tables are
`kfae-writer/out/*.md` and `*.csv`. It refits nothing. A second script, `kmn-readings/extract.R`, whose output is
`kmn-readings/out.txt`, gives the real datasets' single-dataset readings and the pooled figures beside per-fit ones
in sections 4 and 8 and appendix A, also without fits.

The stored records:

- [R1] `kmn-run/box-copy/t2/readings-t2.rds`: the study's final reading. `$table` holds each regime, link and
  estimand's shipped coverage less 0.90 (`gSigned`) and its bootstrap standard error (`seG`), shipped minus told
  (`D`, `seD`), replications (`sbcReps`), the long-run shortfall over passing runs (`S`, `seS`), long runs attempted
  (`refs`) and the share passing (`passShare`); `$moveSbc` the move's coverage and move minus told (`D`, `seD`);
  `$bPooled` real data pooled over passing datasets. Each real dataset's rows in `$table` carry its shortfall
  (`S`, the mean over its 6 seeds) and the bootstrap standard error over those seeds (`seS`); a failed dataset's
  rows are empty. The seed counts and the datasets without rows near 0 or 1 are read from the per-seed score files,
  `kmn-run/box-copy/t2/refscore/<link>/<dataset>/r001.rds`.
- [R2] `kmn-run/where/perrep-D.rds`: per replication and estimand, the rows (`nr`) and the coverage of the shipped
  sampler (`cs`), the told fit (`co`) and the move (`cm`), the true k (`k0`) and the separation score (`score`).
  Pooled over replications it reproduces every coverage and shipped minus told in R1 exactly (92 readings) and every
  move figure in R1's `$moveSbc`.
- [R3] `kmn-read1-rev/cov-sum.rds`: move minus shipped near 0 or 1 under probit with its bootstrap standard error
  (`moveMinusShip`, `seMS`); near separation +0.0345 (0.0143).
- [R4] `kmn-fin2/allruns-table.rds`: every long run scored against each half; the worse half (`Sworse`, `se`), runs
  (`runs`, `passed`) and the move's own figure (`mvAll`).
- [R5] `kmn-long/c3-table.rds` and `kmn-long/c1.rds`: the told fit at the default length and at ten times;
  `kmn-long/c7.out` the 100-replication logistic extension and the inverse weights' own mass;
  `kmn-long/c6-s1p.out` the forty-times run near separation under probit.
- [R6] `kmn-run/box-copy/t1/readings-t1.rds`, `$d1Secondary`: multiple treatments against the designed truth
  (`measure == "t90Cov"`).
- [R7] `kmn-run/box-copy/t2/readings-refclass.rds` and `kmn-fin2/f8-refcover.out`: accepted long runs covering the
  truth, by regime and pooled.
- [R8] `kmn-fin2/acc.rds`: acceptance of every long run (292), its kind by share of quantities disagreeing
  (`fracZ`) and the checks it failed; `kmn-run/where/refs-kind.rds` adds each run's true k.
- [R9] `kmn-read1-rev/fc6.rds`, `$k`: lowest k and share of draws under 0.05 in each long run's halves;
  `kmn-read1-rev/final.md` (an independent critique's report) for the small-k tail check of section 12.
- [R10] `kmn-run/where/features2.tsv`: the separation score of each real dataset.
- [R11] `kfae-replay/`: the replay of the stopping rule: `summary.csv` and `summary2.rds` (every reading),
  `table-by-setting.md`, `report.md` and the scripts `s1-looks.R` to `s11-setting-table.R`.

Where each number comes from:

- Summary: the figures repeat sections 3, 4, 6, 7, 8 and 11 and come from the same records.
- Section 2: the bootstrap and its floor, R1; the delta-method standard errors, R2 through `estimates.R`, which prints
  their ratio to R1's bootstrap where both exist (0.86 to 1.04 for the shipped sampler; at the one-value estimands
  R1's floor of 0.03 governs). The literature: `klit/txt/morris_white_crowther-2019.txt`,
  `hahn_murray_carvalho-2020.txt`, `he_hahn-2023.txt`.
- Section 3 table (`out/table-logistic.md`): shipped, shipped minus told and move minus told with their standard
  errors from R1; the told fit's and the move's standard errors from R2 (recomputed); intervals recomputed. The
  pooled and per-fit figures over every logistic replication, the per-fit differences by regime, and the first 100
  against replications 101 to 400 in small samples: R2 (recomputed; the stored readings give no per-fit standard
  error for the arms). The replay coverage of short intervals: R11 `summary.csv` and `summary2.rds` (`covCovSeq`,
  `DCovSeq` for near 0 or 1 at a stop of 50 or fewer).
- Section 4 table (`out/table-probit.md`): as section 3, with move minus shipped from R2 (recomputed; it equals R3's
  `moveMinusShip`, near separation +0.034 with R3's standard error 0.014). Pooled and per-fit figures: R2. The told
  fit per fit at ten times, 233 fits: R5 `c1.rds` (recomputed); the same pooled over rows, with the climb's standard
  error linearized over the paired fits: R5 `c1.rds` through `kmn-readings/extract.R`.
- Section 5 and the subgroup and band contrasts of section 4: R1 and R2 (`out/calibration.csv`); the count of 41
  readings with one interval excluding zero, and of 28 move-minus-shipped contrasts with three, printed in the
  "second round" block of `out/estimates.txt` (recomputed).
- Section 6 table (`out/table-d1.md`): R6; intervals recomputed with t on 9 degrees of freedom.
- Section 7 table (`out/table-longrun-tier1.md`): passing runs from R1 (`S`, `seS`; passing count `refs` times
  `passShare`, runs attempted `refs`), every run from R4 (`Sworse`: the half with the larger mean shortfall over all
  of a regime's runs, chosen once per regime and estimand); intervals recomputed with t on the runs with a value less one. Tail coverage of failed and passing
  runs: R7 `f8-refcover.out` (fTail block: pooled and per-run mean with its standard error).
- Section 8 table (`out/table-truek.md`) and every figure by true k, per fit within regime and equally weighted: R2
  (recomputed); the pooled figures beside the per-fit ones within regime, R2 through `kmn-readings/extract.R`. Lowest
  k in long runs: R9 `fc6.rds` (recomputed).
- Section 9: counts of failed runs, kinds, and real datasets disagreeing on 20 percent or more: R8 (recomputed).
  The precision demand of R-hat at 1.01 over 16 or 20 chains: `kmn-fin2/f5-rhat.out`, taken from the record.
  Real-data tables, through `kmn-readings/extract.R`: each dataset's reading from R1 `$table` (`S`, `seS`), its 6
  seeds and its rows near 0 or 1 from the per-seed score files, intervals with t on 5 degrees of freedom; the pooled
  figures from R1 `$bPooled`, intervals with t on the datasets with a value less one; acceptance by link from R8.
- Section 10: 2 of 1,040 logistic fits and 18 of 2,160 over both links with a k R-hat under 1.05, R2 (recomputed,
  "second round" block). The shares of variation explained (2 and 11.6 percent) are from the study's earlier finding text and
  its script `kmn-run/where/where.R`, whose output was not stored; not recomputed. The threshold table and where the fits at or above 0.8 sit: R2 (recomputed). Real datasets'
  scores and acceptance: R10 and R8 (recomputed).
- Section 11 and appendix E: R11. Bias at the stop (`covBiasAtActual`, `DBiasAtActual`) over `covmeanSe` and
  `DmeanSe`, largest 0.62; deciding readings' largest bias 0.31 and 0.28 points; interval coverage at the stop
  (`DCovSeq`) and at fixed counts (`DCovFix`, `DCovFirst`, `covCovFirst`); the 39 decisions and 173 of 174
  readings from `report.md`. The one regime where the stop costs visibly: `summary2.rds`, rare outcomes at 10,000
  rows, logistic, interior, `DCovSeq` 0.907 against `DCovFix` 0.928. Small samples' three interior figures: R2 (recomputed), equal to R11's.
- Section 12: the small-k tail check (0.84 percent, se 0.35; 1 of 90; 5 of 1,040; 0.005 percent) from R9
  `final.md`, taken from the record; the 7.7 percent mean share, R9 `fc6.rds` (recomputed).
- Appendix A table (`out/table-toldlong.md`): R5 `c3-table.rds` for every coverage; the told fit's standard error at
  the default length from R2 by the delta method, as in appendix C (the coverages agree exactly with R2); intervals
  and standard errors from 0.90 recomputed. The 100-replication logistic figures and the inverse weights' own mass: R5 `c7.out`. Forty times:
  R5 `c6-s1p.out`. Per fit at ten times: R5 `c1.rds` (recomputed); pooled over rows at ten times, R5 `c1.rds`
  through `kmn-readings/extract.R`.
- Appendix B: R7 (`readings-refclass.rds` columns `coverage`, `se`, `refs`, `told`, `shipped`). Pooled figures
  from `f8-refcover.out`: the pooled coverage from the "all row classes" block, accepted rows, and its bootstrap
  error from the lines "logistic accepted pooled 0.894 boot se by run 0.0224" and "probit accepted pooled 0.915 boot
  se by run 0.00805"; the per-run means and their errors from the same block's `runMean` and `se`.
- Appendix C (`out/appendix-calibration.md`): R1 and R2, as section 3.
- Appendix D (`out/appendix-longrun.md`): R1 and R4, as section 7; the count of passing runs with a value, from the
  per-run score files `kmn-run/box-copy/t2/refscore/<link>/<regime>/r<run>.rds`, through `kmn-readings/extract.R`.

Other records name the seven calibration readings that the study's written rule flagged as problems; they are the
seven rows of section 3 for interior, near 0 or 1 and band in small samples and near separation,
and near 0 or 1 for rare outcomes at 500 rows. The plan is `docs/plans/binary-k-mixing-need.md`; the study's
calls and the rulings of appendix F are in `docs/decisions.md` (dec-A252 and the entries named there).
