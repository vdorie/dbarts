# The default number of trees: appendix to the protocol

Status: run 2026-12-22 to 2026-12-23, by version 4 of 2026-12-22. Companion to [n-trees-study.md](n-trees-study.md): the exact design, the statistics, the ground for every choice, the commands and the costs. Where the two differ, this file holds.

rng: NEUTRAL. No package code changes; a changed default would change draws.
budget: 70 core-hours, a hard stop.

## 1. Versions

R 4.6; dbarts 1.0.0, at the commit in the suite's log when the study starts; bartCause 1.1.0 at 52b0e45; stan4bart 0.0.14 at d3da678. Each result row keeps versions, build and commit. All fits come from one build of each package.

## 2. Problems

A repetition's data depend on the problem and its number, never on the setting. Names are those of the evaluation suite ([README.md](../../benchmarks/R/evaluation/README.md)); "own" marks a problem that is this study's alone. This is also the order of extension.

| Name | Rows | Sets | What it is |
|:-------------------------|:---------------|:--------|:------------------------------------------------------------------------------------------|
| `acic1k` (own) | 1,000 | 231 | For each repetition, 1,000 rows of `acic`'s data set with the same number, drawn without replacement. Effect on the treated among them |
| `acic` | 4,802 | 231 | Contest settings 1 to 77 in turn, three data sets each: numbers 2, 3, 4 of each setting. Number 1 was fitted in the check against published results and is not used |
| `acicYesNo30`, `acicYesNo05` | 1,000 | 200 | Setting 31, mapped to probabilities, 30% and 5% yes among controls. Effect on all 1,000 rows, in probability; 1,000 other rows score the probability |
| `ihdpGrouped` | 747 | 200 | Surface C, mother's age as group, varying intercept and slope; stan4bart. Effect on the treated |
| `hahn250`, `hahn500` | 250; 500 | 200 | Nonlinear mean, varying effects. The paper prints no noise sd: a third of the sd of the mean, from the authors' later code. At 250 rows the paper's error of the average effect is not reproduced (.47 against .84). Effect on the sample |
| `index500`, `index1k` (own), `index10k`, `index100k` (10 sets) | 500 to 100,000 | 100 | Single index; 30 independent predictors; noise sd equal to that of the function |
| `trig500`, `trig1k` (own), `trig10k`, `trig100k` (10 sets) | the same | 100 | Trigonometric plus polynomial, the same |
| `friedman`, `friedmanLow`, `friedman100` | 500 | 100 | Noise sd 1, .25, 1; 10, 10, 100 predictors |
| `friedman10k`, `friedman100k` (own; 10 sets) | 10,000; 100,000 | 100 | Noise sd 1, 10 predictors |
| `local10k`, `local100k` (own; 10 sets) | 10,000; 100,000 | 100 | 10 uniform predictors. f = 2(x4 + x5) plus the levels of those of 200 boxes in x1, x2, x3 that hold the row. Sides uniform on (.04, .12), lower corners uniform where the box fits, levels normal with sd 4; the boxes are drawn once, with one fixed seed. Noise variance half that of f, computed once from 1,000,000 rows |
| Real sets | 748 to 53,940 | 32 | TabArena's splits: 3 folds, 10 repeats up to 2,500 rows (30 splits) and 3 above (9) |

## 3. Settings

| Name | What | Problems |
|:-------------------------|:------------------------------------------|:--------------------------------------------------------------|
| `default`, `trees200` | 75 and 200 trees | all, and the real sets |
| `trees50`, `trees100` | 50 and 100 | the 14: `acic1k`, `acicYesNo30`, `hahn500`, `index*`, `trig*`, `friedman`, `friedmanLow`, `friedman100`; and the real sets |
| `chains10` | 75 trees, 10 chains for the shipped 4 | the 11 of those with a known function; the real sets |
| `chains25` | 75 trees, 25 chains for bartCause's shipped 10 | `acic1k`, `acicYesNo30`, `hahn500` |
| `trees10`, `trees20`, `trees500` | 10, 20, 500 | `friedman`, `friedmanLow`, `friedman100` |
| `default.long`, `trees200.long` | 1, 2, 4, 8 and 16 times warm-up and kept draws, shipped chains; every length run whatever settles, every length a row | first 10 sets of `friedman`, `friedmanLow`, `hahn500`, `acicYesNo30` |

`chains10` and `chains25` are read against `trees200` and against `default`; all others against `default`, and `trees200.long` against `default.long` at the same length. In effect problems `n.trees` and `n.chains` reach both of bartCause's models. Fits use one thread.

## 4. Statistics

1. **Error of a function, a probability or individual effects:** RMSE over the scored rows of a data set, then the mean over data sets of log(error, 200) - log(error, 75). Paired t interval.
2. **Error of the average effect:** ratio of the root mean squared errors over data sets, with Fieller's interval on the paired squared errors. Its test is the paired t test on their difference.
3. **Coverage:** paired difference, t interval. An average effect is covered or not in each data set; elsewhere it is the share of rows. "Worse" is an interval that excludes zero with the mean coverage further from 95%. If the two mean coverages lie on opposite sides of 95%, the reading is neither.
4. **Contest** (`acic`, `acic1k`): equal weight for the 77 settings; every variance is pooled within settings (154 degrees of freedom; sets less 77 if extended). The 77 means are plotted, none read alone. The average effect's ratio is also given as a range, leaving each setting out in turn.
5. **Real sets:** the log ratio of RMSE, or of log loss, is averaged over a set's splits, with Nadeau and Bengio's variance. Each set then counts once: mean of the set means with a t interval, 11 and 19 degrees of freedom. The interval from resampling sets, and Wilcoxon's test, stand beside; at 10 sets that resampling covered .89.
6. **Size, simulated:** the mean log ratio at the largest rows minus that at the smallest: `index`, `trig` and `friedman` 100,000 against 500, `local` 100,000 against 10,000 (Welch's interval); `acic` against `acic1k`, paired by data set, within settings. Every size is plotted. **Real:** least squares slope of the set means on log2 of the training rows, by kind of outcome, with a t interval.
7. **Section 8 of the protocol.** Prediction: the interval in 5, by kind of outcome, unadjusted. Key measures: for continuous outcomes eight, being items 2 and 3 for the average effect and items 1 and 3 for individual effects, on `acic1k` and `acic`; for yes/no outcomes ten, the same four and coverage of the probability, on `acicYesNo30` and `acicYesNo05`. Their p values are adjusted by Holm's method within each kind of outcome; "better" and "worse" there mean an adjusted p value under .05. A key reading that is neither by item 3 keeps its p value in the adjustment. An unusable key reading (item 8) counts as neither, with p = 1; an unusable real set leaves the mean, and the degrees of freedom fall with it. Beside a recommendation of 200, each key measure whose unadjusted interval shows a loss is named. If the counts truly do not differ, the rule recommends 200 in 4.8% of cases for each kind of outcome with independent readings, and in 3.3% with readings correlated at .9 (simulated, 200,000 draws). The infant study, Hahn's designs and the known functions do not enter.
8. **Failures:** an error, a crash, a memory limit or a score that is not finite. No failed fit is rerun with another seed. Failures are counted by setting; the pair is left out. If either setting fails on more than 5% of a problem's sets, or of a real set's splits, the comparison is unusable: shown, and treated in section 8 as item 7 says. Chains that disagree are not a failure.
9. **Count of comparisons:** 200 against 75 gives 2 primary and 18 key secondary readings; the report prints, for all readings, how many there are and how many intervals exclude zero.
10. **Extension, once.** After `default` and `trees200` finish on the simulated problems: s is the sd of the paired log ratio in item 1 (the function, else individual effects; the contest's within settings), computed without printing a mean, a sign or a name of a setting. If 1.96 s / sqrt(sets) exceeds .03, the problem gets ceiling((1.96 s / .03)^2) sets, at most twice the plan, in the order of section 2, while the projected total stays under 70 hours. Only those two settings are extended. Never extended: problems with 100,000 rows, the real sets. Average effects and coverage do not trigger it.
11. **Nothing else is printed early.** No report compares settings until every planned fit, the real ones included, is in or has failed.

## 5. Changes to the evaluation suite

(1) The problems, settings and counts of sections 2 and 3. New since version 3: `friedman10k`, `friedman100k`, `local10k`, `local100k`, and the contest's data sets numbered 2 to 4 at the full size. (2) A problem is run only with the settings listed for it. (3) Long runs: five rows a data set and setting. (4) Section 4, items 4 to 11. (5) `real=yes` takes all five settings of the real sets in one command, once. (6) `timing.R` (section 7). (7) Plots of the difference against rows. (8) In the study rules ([Studies](README.md#studies)): the t interval leads across real sets, with resampling beside; long runs use every length for both settings.

## 6. Ground for every choice

"Limit" is a limit of computing time; "ours" has no published source.

| Choice | Ground |
|:-----------------------------|:------------------------------------------------------------------------------------------------------------------------|
| Real corpus | Practice: Chipman 2010, 5.1 (42 sets, comparing the default with other methods); Gelman 2008, 5.1 (45 sets, choosing a default). Sets and splits: Erickson 2025, B.1, B.2. Fixed beforehand: Boulesteix 2017; Niessl 2022, 2.2.1. Ours: at most 100 columns; no outcome of three or more classes. Limit: yes/no sets above 15,000 rows |
| Real data read with the rest, once | No source for reading them last; choices are to be made before the study (Niessl 2022, 2). Once: ours, so that defaults are not fitted to the corpus |
| 200 trees | Chipman 2010, 2.2.5, from experience. For yes/no, their 5.3 uses 50 and then 200 as "default settings" |
| 10, 20, 50, 100, 500 trees | Tan 2024, 9.3. Limit: the problems they run on |
| Contest; its 77 settings averaged | Dorie 2019, whose summaries run over all 77. Morris 2019, 5.2, advises against averaging in general. Limit: three sets a setting |
| Contest at 1,000 rows | Subsamples of real sets at 200 to 10,000 rows: Tan 2024, 9.1.3. Ours: applied to the contest, to see size on real predictors with known effects |
| Contest, yes/no | Ours. Yes/no outcomes on real predictors are where trouble was reported. Setting 31 and the two rates were taken from our study of k |
| Infant study; Hahn's design | Dorie 2022, 6; Hahn 2020, 6.1. Limit: one of twelve settings, one of eight designs |
| He and Hahn's functions | Their 4.1; 10,000 rows from their 5. Rows varied: Morris 2019, 3.2; 500, 1,000 and 10,000 as in Tan 2024. Ours: two of the four functions; 100,000 rows, between their 50,000 and 250,000 |
| Friedman's function | Chipman 2010, 5.2, at 100 rows. Ours: 500 rows and more, low noise |
| Local features | Ours, from our comparison of BART programs, where 75 trees did better at 100,000 rows. Without it, size would be studied only on functions where 200 had done better |
| 100 and 200 sets | Chipman 2010, 5.2.3; He and Hahn 2023, 5; Hahn 2020, 6.1. From the error wanted (Morris 2019, 5.3), section 9. Limit: 10 at 100,000 rows |
| Extension | Lakens 2022, internal pilot, blinded; Pawel 2023 on optional stopping. Ours: 3%, twice, the order |
| More chains | 1, 4 and 10 chains: Carnegie 2019, who found little gain from 4 to 10. Ours: 2.5 times, to match time |
| Both of bartCause's models change | Ours: it is what a new default would do. `args.trt = list(n.trees = 75L)` would hold the first fixed, and is not run |
| Primary measure named; Holm's adjustment | Boulesteix 2017; Demsar 2006, 3.2. Ours: which measures. The key ones are those with which the study rules lead for effects; error of individual effects is among them although small runs had it 3% higher with 200 on `acicYesNo30` and 10% higher on `hahn500` |
| No relevant difference named | Optional in the template of Siepe 2024, though the paper asks researchers to consider one. We chose not to |
| Recommendations; 5% of failures; order of dropping; 70 hours | Ours |
| Other measures, long runs | The study rules, [Studies](README.md#studies) |

## 7. Commands

**First:** one fit of each simulated problem with `default`, `trees200` and more chains, in a throwaway copy, for seconds and memory. **Clean timings** (`timing.R`) with nothing else of ours on the machine: Friedman's function, 10 predictors, 500, 1,000, 10,000 and 100,000 rows; every count, and 75 with 10 chains; trees kept; 5 rounds, a new order each; one thread and the default threads; the fit, prediction of 10,000 new rows, and peak memory, one process a fit; median and range. At 100,000 rows this runs on the larger machine.

A problem stays on one machine: A has 8 cores and 7.7 GB, B 4 cores and 24 GB. At 100,000 rows a fit needs 3.6 GB with 4 chains and 8.7 GB with 10, so all of those run on B.

    R="Rscript run.R run size=full question=n-trees"; T="ratio=0.03 coverage=0.05"
    F=friedman,friedmanLow,friedman100; S=index500,trig500,index1k,trig1k,index10k,trig10k
    # A
    $R arms=default,trees200 problems=$F,$S,friedman10k,local10k,hahn250,hahn500,ihdpGrouped,acic1k $T processes=6
    $R arms=trees50,trees100,chains10 problems=$F,$S processes=6;  $R arms=trees10,trees20,trees500 problems=$F processes=6
    $R arms=trees50,trees100,chains25 problems=hahn500,acic1k processes=4
    # B
    $R arms=default,trees200 problems=acic,acicYesNo30,acicYesNo05 $T processes=4
    $R arms=default,trees200 problems=index100k,trig100k,friedman100k,local100k $T processes=4
    $R arms=trees50,trees100 problems=index100k,trig100k processes=4;  $R arms=chains10 problems=index100k,trig100k processes=2
    $R arms=trees50,trees100,chains25 problems=acicYesNo30 processes=2;  $R arms=default.long processes=3
    $R arms=trees200.long problems=friedman,friedmanLow processes=3
    $R arms=trees200.long problems=hahn500 processes=2;  $R arms=trees200.long problems=acicYesNo30 processes=1
    # copy A's fits to B and repeat A's commands there (nothing is refitted); the spread alone; any extension; then
    Rscript run.R fetch real=yes;  $R arms=default,trees200,trees50,trees100,chains10 real=yes processes=4
    Rscript run.R report size=full question=n-trees

Added 2026-12-22, before the first run. The memory given for 100,000 rows is that of `bart()` keeping its training fits, as `timing.R` runs it, and was measured with 5 trees: 3.6 GB with 4 chains and 8.9 GB, not 8.7, with 10 chains. With 200 trees and 4 chains it was 4.4 GB; 75 trees with 10 chains was not measured. The suite's fits drop the training fits: with 4 chains, 0.6 GB at 75 trees and 1.0 GB at 200.

Two commands were missing. Clean timings: `Rscript timing.R run sizes=500,1000,10000` on A, and `sizes=100000` on B. Extension, on B: `Rscript run.R spread question=n-trees hours=<h>`, where `<h>` is 70 less the projected total of core-hours. The number is committed here once the runs are done and before the spread is read, and no other is used; about 4 is expected. If the rule prints an extension, `$R arms=default,trees200 extend=<list> hours=<h>`, both as printed.

Clean timings are estimated at 3.6 core-hours, not 2.5, and the total at about 66; the limit stays 70.

Committed 2026-12-23, with every simulated fit done (11,157, none failed), no outcome read and the spread not read: `hours=4.2`. That is 70 less 65.8: 43.9 core-hours used, 3.6 for the clean timings and 18.3 for the real data sets. The real sets' one timed split gives 16.5, but one split is thin, so the larger figure is kept.

## 8. Costs

Processor seconds a fit on a laptop, core-hours for 75 and 200 together, and peak memory of one process.

| Problem | 75 | 200 | Sets | Hours | GB |
|:------------------------------------------------|:--------------|:--------------|:------|:------|:----------|
| `friedman`; `friedmanLow`; `friedman100` | 1.8 | 4.4; 4.2; 4.5 | 100 | 0.5 | 0.2 |
| `index`, `trig` at 500; at 1,000 (estimates) | 1.8; 2.2 | 4.4; 5.4 | 100 | 0.8 | 0.3 |
| `index10k`; `trig10k` | 6.4; 6.3 | 16.5; 16.1 | 100 | 1.3 | 0.3 |
| `friedman10k`; `local10k` (estimates) | 6.4 | 16.5 | 100 | 1.3 | 0.3 |
| the four at 100,000 (two estimated) | 49 to 54 | 128 to 134 | 10 | 2.0 | 3.6 |
| `hahn250`; `hahn500` | 3.3; 5.8 | 8.2; 14.5 | 200 | 1.8 | 0.4; not measured |
| `acic1k` (estimate); `acic` | 11; 41 | 26; 92 | 231 | 2.4; 8.5 | not measured; 2.5 |
| `acicYesNo30`; `acicYesNo05` | 12.4; 11.9 | 27.7; 28.4 | 200 | 4.5 | 1.0 to 1.3 |
| `ihdpGrouped` | 7.1 | 13.7 | 200 | 1.2 | not measured |

Hours: 75 and 200 trees 24.1; 50 and 100 on 14 problems 5.4; 10, 20 and 500 on three 1.0; more chains 6.8; long runs 6.3; clean timings 2.5; real sets 18.3 (75 and 200: 8.0; 50 and 100: 4.6; more chains 5.7). **Total 64.** Can be dropped: 1.0, 5.7, 4.6. Time is taken as linear in trees. By this table 200 trees take .89 to 1.04 times as long as 75 with 2.5 times the chains. The real sets' hours come from one split of one unlisted set (27 s). Long runs needed 1.2 to 7.1 GB at 75 trees; 12 GB for `acicYesNo30` at 200 is extrapolated.

## 9. Precision

Half-widths are 1.96 s / sqrt(sets), with t at 10 or 12 sets. s of the paired log ratio over the 25 small-run pairs: `friedman` .041, `friedmanLow` .040, `hahn500` .070, `acicYesNo30` .031 (probability) and .058 (individual effects), `ihdpGrouped` .045. Borrowed: `friedman100` .097; the larger functions .04 to .1; the contest .07. Assumed: real sets .02 to .07. Average effects, from Fieller's intervals in the small runs scaled to 200 sets: 3.3% `hahn500`, 2.1% `acicYesNo30`, 5.1% `ihdpGrouped`; not known for the contest. Coverage of an average effect: the two settings disagreed on 8 of 75 pairs (Wilson's interval 5.5% to 19.7%), so its difference is known to 3.3 to 6.1 points at 200 sets, and a coverage of 95% itself to 3. The long runs resolve about 3% on Friedman's problems with 10 sets, too little for the 2% seen at low noise.

## 10. The template's items

General information and earlier studies: protocol 1, 2. Aims: 1. Data: 3, and 2 here. Estimands: 4. Methods: 5, and 3 here. Measures, uncertainty, repetitions: 4 and 6, and 4 and 9 here. Failures: 4.8 here. Interpretation: 7, 8. Software, machines, reproducibility: 1 and 7 here. Order of running and reading: 7, and 4.10, 4.11 here.

## 11. Sources

The earlier results in the protocol's section 2: the suite's stored small runs; [benchmark-surfaces.md](../design/benchmark-surfaces.md), section 10.4, for 10,000 rows; working notes, not published, for the older fits and for 100,000 and 1,000,000 rows.

Boulesteix, Lauer, Eugster 2013, PLoS ONE 8(4) e61562. Boulesteix, Wilson, Hapfelmeier 2017, 10.1186/s12874-017-0417-2. Carnegie 2019, 10.1214/18-STS682. Chipman, George, McCulloch 2010, Annals of Applied Statistics 4, 266-298. Demsar 2006, Journal of Machine Learning Research 7, 1-30. Dorie, Hill, Shalit, Scott, Cervone 2019, 10.1214/18-STS667. Dorie, Perrett, Hill, Goodrich 2022, 10.3390/e24121782. Erickson and others 2025, arXiv 2506.16791v4. Franz 2007 (Fieller), arXiv 0710.2024. Gelman, Jakulin, Pittau, Su 2008, 10.1214/08-AOAS191. Hahn, Murray, Carvalho 2020, arXiv 1706.09523v4. He, Hahn 2023, arXiv 2002.03375v4. Lakens 2022, Sample Size Justification, Collabra: Psychology. Morris, White, Crowther 2019, 10.1002/sim.8086. Nadeau, Bengio 2003, Machine Learning 52, 239-281. Niessl and others 2022, arXiv 2106.02447v1. Pawel, Kook, Reeve 2023, 10.1002/bimj.202200091. Siepe and others 2024, 10.1037/met0000695. Tan, Ronen, Saarinen, Yu 2024, arXiv 2406.19958v2 (February 2026; its section numbers).
