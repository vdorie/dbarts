# The default number of trees: a study protocol

Status: run 2026-12-22 to 2026-12-23, by version 4 of 2026-12-22; report revised twice on 2026-12-23 after two referees. The dated push of this file and of its companion, [n-trees-study-appendix.md](n-trees-study-appendix.md), to the public repository registers it. Later changes are added at the end, each with its date and reason.

*It follows the ADEMP outline for simulation studies (Morris and others 2019) and its template (Siepe and others 2024). "Ours" marks a choice with no published source; the appendix gives the ground for every choice.*

## 1. Aim

To describe how prediction, estimated treatment effects, their intervals, run time and memory change with the number of trees in `bart()`, and how that depends on the data. **The main comparison is 75 trees, today's default, against 200.** Chipman, George and McCulloch (2010) set 200 for continuous outcomes; for yes/no outcomes their one example calls both 50 and 200 the default. They saw error fall fast with more trees, level off, then slowly rise. Tan and others (2024) found the best count for error to depend on the data, and the effect on coverage "highly ambiguous".

The study does not judge the other changes to `bart()` since version 0.9-34: four chains for one, more draws, k learned for yes/no outcomes, factors kept whole.

## 2. What we had already seen

We wrote dbarts and chose 75, and its maintainer is an author of the contest and of the infant study used below. This is not a neutral comparison in the sense of Boulesteix and others (2013).

| Seen | 200 trees against 75 |
|:-----------------------------------|:-------------------------------------------------------------------|
| Small runs, five of the problems below, 25 data sets each | Error 8% higher on Friedman's function, 2% lower at low noise, 6% higher for yes/no probabilities. Individual effects: 10% and 3% higher, and 1% on grouped data (interval includes 0); their coverage 96% for both, 59% to 53%, 83% to 80% |
| Older fits, 1,000 to 2,000 rows | Error 4 to 10% higher on four problems, 8% lower at low noise |
| Two smooth functions, 10,000 rows, one chain | Error 4% and 8% lower; coverage 82% to 92%. Tries of 35 to 50 trees were also seen |
| Three other functions, 100,000 rows, equal time | Error 6% lower on Friedman's, 23% lower on a quadratic, 9% higher on one with small local features |
| The same three, 1,000,000 rows, equal time | As run, with 2 chains of 200 trees (4 did not fit in memory) against 4 of 75: 7% higher, 25% lower, 2% lower (interval includes 0). Calculated for 4 chains each: 6%, 38% and 4% lower (the last interval includes 0) |

**What this could have influenced.** Both smooth functions were chosen after 200 trees had done better on them, and the low-noise problem to set beside one where 75 had. To balance them, the function with local features is included. Today's prior on k for yes/no outcomes was studied at 75 trees on the same yes/no problems as here, which may favor 75. An earlier draft expected 75 to be kept, and had rules that favored it.

**What is reused.** No simulated data set of the study has been used to compare settings; single fits of some were run for their time and memory. The 32 real sets have not been fitted for it; one other set from the same source was, for timing. Some of the 32 may have served in earlier work on dbarts, and the report says how many.

## 3. Data

**Real data: 32 public sets, 12 with a continuous and 20 with a yes/no outcome.** TabArena (Erickson and others 2025) examined 1,053 sets and kept 51 by criteria that it publishes and calls partly subjective. We leave out 8 with three or more classes, 4 with over 100 columns, and, for lack of computing time, 7 yes/no sets above 15,000 rows. The training parts have 499 to 35,960 rows. Outcomes are used as served, with no transformation.

**Simulated data, where the truth is known.**

| Problem | Rows | Data sets |
|:-------------------------------------------------------------------|:------------------------|:-----------|
| *Real predictors:* 2016 causal contest, all 77 settings (Dorie 2019) | 1,000; 4,802 | 231 each |
| One setting of the contest with a yes/no outcome, 30% and 5% yes (ours) | 1,000 | 200 each |
| Infant health study with groups, one of its twelve settings (Dorie 2022) | 747 | 200 |
| *Made-up predictors:* Hahn's treatment effects (2020), one of eight designs | 250; 500 | 200 each |
| Two of He and Hahn's four functions (2023) | 500; 1,000; 10,000 | 100 each |
| | 100,000 | 10 each |
| Friedman's function | 500; 10,000 | 100 each |
| | 100,000 | 10 |
| The same at low noise; with 100 predictors | 500 | 100 each |
| A function with small local features (ours) | 10,000; 100,000 | 100; 10 |

The contest's errors are averages over its 77 settings with equal weight, as in the contest itself. The infant study fits BART inside a larger model through stan4bart. It is evidence about the count there, and is reported as that.

## 4. What is measured

| | Measures |
|:-----------|:-----------------------------------------------------------------------------------------|
| **Primary** | Error on the test rows of the real sets: root mean squared error (RMSE) for continuous outcomes, log loss for yes/no |
| **Key secondary** | On the contest's problems, continuous and yes/no: error and coverage of the average effect and of individual effects; for yes/no also coverage of the probability |
| Secondary | All else: error and coverage on the other problems, error of the probability, interval width, bias, other scores of prediction |

The effect is that on the treated for the contest and the infant study, and that on everyone in the sample for Hahn's design and the yes/no problems, where it is a difference in probability. Coverage above 95% is an error, as coverage below it is. Seconds, agreement between chains, effective draws and failed fits stand beside every result.

## 5. Settings

- **75 and 200 trees on everything.** 50 and 100 on the real data and 14 of the 22 simulated problems; 10, 20 and 500 on three small ones.
- **75 trees with 2.5 times the chains,** on the real data and the same 14 problems. This is meant to equal the processor time of 200 trees; the measured ratio is reported. It compares two procedures, not two models: more chains average over more places where chains stick. A user with ten free cores waits no longer for ten chains than for four.
- **Long runs** of 75 and 200 at 1, 2, 4, 8 and 16 times the usual length, on 10 data sets of each of four problems, all with 1,000 rows or fewer. Every length is run and shown for both.
- Everything else is as shipped: 4 chains, each with 500 warm-up and 500 kept draws. The results hold *at today's k*: k = 2 for continuous outcomes was proposed together with 200 trees.
- **Effects are fitted by bartCause,** except the infant study's (stan4bart, its shipped chains). It first estimates each person's chance of treatment with a BART model of its own, and it uses 10 chains. A new default reaches that model too, so both change here, as they would for a user. The study cannot say which of the two a change in effects comes from.

## 6. How many data sets

100 for a known function and 200 for effects, as in the published studies; computing time sets the 10 at 100,000 rows. For 200 against 75 we expect the difference in error to within 1 to 2% on most simulated problems, 3 to 7% at 100,000 rows and 1 to 4% over the 12 continuous sets, partly from a borrowed or assumed spread. In average effects it was 2 to 5% by the small runs on three problems. The difference in coverage of an average effect will be known to 3 to 6 points on a problem.

If a problem turns out noisier than planned, its data sets are increased once, by a formula in the appendix that sees the spread and not which setting is ahead. Nothing is added or stopped because of a result.

## 7. Reading the results

Nothing is compared until every fit is done; real and simulated results are then read together. Each problem and kind of data is reported by itself, and none is averaged with another. There are many comparisons, and about one interval in twenty would miss zero by chance: their number stands beside the number that do. We name no size of difference as important. That leaves interpretation more open, which is why section 8 is fixed now.

These analyses are fixed, and the report discusses each:

1. **Size.** Simulated: the difference between 200 and 75 at the largest size minus that at the smallest. Real: the slope of the difference on the number of training rows, which is only descriptive, since size moves with everything else there.
2. **Kind of outcome.** Descriptive: the yes/no problems also differ in setting, effect, size and prior on k.
3. **Equal time.** 200 trees against 75 with more chains.
4. **Chains.** How far they agree at each count, and the gap between 200 and 75 at every length of the long runs. The answer may be "not known", and says nothing about large data.
5. **Cost.** For each count, error and coverage beside the seconds a user waits, processor seconds, seconds to predict 10,000 rows, and peak memory, from clean timings at 500 to 100,000 rows.
6. **Real against simulated.** Exploratory.

"It depends on the data" is said only where the interval for a difference between two problems, or for a slope, excludes zero.

## 8. What the report would recommend

This rule is ours. It says what the report recommends; **the maintainer decides.** It is read for continuous and for yes/no outcomes apart. "Better" and "worse" mean that the 95% interval excludes zero, for the contest after allowing for the number of its key measures; worse coverage is coverage further from 95%. If the two coverages lie on opposite sides of 95%, the reading is neither.

| Prediction on the real sets | Contest: 200 better on a key measure, none shown worse | Neither | Contest: 200 worse on a key measure, even if better on another |
|:-------------------------|:--------------------------|:---------------|:------------------------|
| **200 better** | 200 | 200 | Argued |
| **Not resolved** | 200 | 75 stays | 75 stays |
| **75 better** | Argued | 75 stays | 75 stays |

- **Effects and intervals can decide, as prediction can,** because they are why many people use BART. A loss there stops a gain in prediction from carrying the day alone, and a gain there is enough where prediction does not speak against it. The small runs already hint at a loss with 200 on individual effects for yes/no outcomes, in error and in coverage.
- **Beside any recommendation of 200,** the report names each key measure whose unadjusted interval shows a loss, since the allowance for their number makes losses harder to show.
- **"Argued"** means that each setting wins something people want. The report shows both sides and says which it prefers and why.
- **"75 stays" when nothing is resolved** because a change alters every user's results, and that needs a reason. It is not evidence that 75 is as good, and the report says so.
- **With 200 goes its price:** the gain beside the added seconds and memory, and whether 75 with more chains gained as much. If it did, the report sets that beside 200 as the other way to spend the time.
- **The made-up functions are not in the rule.** We already know that 75 did better on Friedman's and 200 on the smooth ones, so a rule that counted them would be settled before the study. They show how the answer moves with size and shape.
- **If the two kinds of outcome differ,** the report gives a recommendation for each, and says what two defaults would cost a user: more to know and explain, and models of the two kinds that no longer match, as inside bartCause.
- **An answer that depends on size** leads to advice in the help page, not to a default that changes with size, until new data confirm it. A count other than 75 or 200 also needs new data first.
- **By chance alone:** if the two counts truly do not differ, the rule recommends 200 about 3 to 5 times in 100 for each kind of outcome.

**What the study cannot show.** It cannot say what data users have. Sets under 748 rows are missing among the real data, though 27 of Chipman's 42 were smaller, and conclusions for yes/no outcomes stop at 12,684 rows. Twelve continuous sets are few. Real data say nothing about effects or about intervals for the true function. Counts, survival and ordered outcomes are not covered.

## 9. Computing

About 64 core-hours on two machines, about two nights, with a limit of 70. The real data's 18 are a rough estimate. One fit of each simulated problem first gives seconds and memory alone. If the total would pass 70, these go, in order: 10, 20 and 500 trees; more chains on the real data; 50 and 100 trees on the real data. No problem is dropped. If that is not enough, nothing runs until the maintainer has seen the new cost. Code, seeds, versions and one line per fit are published with the report, which two independent referees read first.

## Changes since registration

No change to the questions, problems, settings, measures or the rule. Departures in carrying it out, all in the night of 2026-12-22 to 2026-12-23, Pacific time:

1. **The real sets ran on the other machine** than the one named, to finish in time. Each set ran whole on one machine. Its power setting changed meanwhile, so their seconds are not used.
2. **The long runs on Friedman's function, both noise levels,** ran on the machine where their other fits had run, and not where the list of commands has them.
3. **The long runs and the real sets were started by scripts beside the listed commands,** which call the study's own functions with its seeds, so that no fit began that could not end in time. The listed commands were then run over the finished fits.
4. **The clean timings on the 8-core machine came after its long runs** and not before. The machine's load was 2.0 to 4.7 while they ran.
5. **Memory:** the longest yes/no runs took 9 GB with 75 trees and 13.8 with 200, where 7.1 and 12 were expected. No fit was lost.
6. **One set is out of the mean by the rule on failures:** Polish bankruptcy, 3 of 9 splits failed under all five settings (15 fits). In those splits a predictor has missing values in the test rows and none in the training rows. The yes/no mean is over 19 sets.
7. **False records restored:** a script wrote a false error over 2,670 finished fits. All were put back from copies made as each finished, and checked. None was run again.
8. **Extension:** the hours were committed first, the spread was then read once, without sign or name, and called for no more data sets.
9. **Overlap:** up to 8 of the 32 real sets may have served in earlier work on dbarts (matched by name, count only).

58.2 of 70 core-hours were used. No outcome was read before every fit was in. What the report adds to this protocol was decided after the results were seen, and is marked exploratory there.

Correction to section 8: it keeps 75 when nothing is resolved "because a change alters every user's results". That holds for `bart2()`, bartCause and stan4bart. In the version on CRAN, 0.9-34, `bart()` has 200 trees, so for its users 75 is the change.
