# Plan process

The backlog is the private GitHub project board vdorie/1, one draft item
per open piece of work, written to the template in
`.claude/commands/follow-ups.md`, step 4 (list it with
`node .claude/scripts/board/list-issues.mjs`; the repo-root TODO file is
a pointer to it). Most items name a plan file here, a few record instead
in a design doc or a differently-named plan. This document covers the plan-file format, the
citation rule, the RNG-class gates a change needs, how a landing is
recorded and carried out, the reviewer's checklist, gate hygiene, and
what CI runs on a push.

## Standing rules and facts of the backlog

Moved here from the head of the backlog file, quotes and dates as they
stood. They govern how backlog items are gated and verified; the backlog
itself is the project board (top of this file).

A "door" in an item means a recorded, undecided question, not a task.

Gate labels (decision-gated, consumer-gated) rank priority rather than
block work (VD 2026-07-17); where a later VD stamp schedules an item
after 1.0-0, the item carries that stamp.
Standing rule (VD 2026-08-06): gate an item IF we cannot think of
anything valuable it might enable - that failure, not the absence of
a caller today, is the only licensed gating fact. "consumer-gated"
below reads accordingly, and the gate lifts the moment a valuable
enabled model or use comes to mind. An existing consumer is
sufficient evidence of value, never necessary.

Standing fact (VD): large datasets are common, and multiple chains
remain the default. The "single-chain n >= 1e5" spelling this entry
used to carry is an agent paraphrase VD disowns (docs/decisions.md
dec-B50, VD 2026-09-08). The large-n performance items are live, not
consumer-gated.

Standing discipline (from the 2026-08-07 census): verify an entry's
status claims against git and live code before scoping from it;
re-run a full census before release.

## Plan format

One file per plan, `<plan>.md`, its name a short slug; the board items that
are part of it hold that name in their Plan field. A small decision-gated stub
targets roughly 80 lines; a landed or multi-slice item's file commonly
runs to several hundred lines (occasionally thousands) once Landing
notes, amendments, and session logs accumulate - there is no enforced
cap on the final file. Front block, should carry:
`agent:`, `rng:`, `window:` (if any), `budget:` (expected diff size).
Sections, should carry:

- Goal: two or three sentences; what is true after the item lands.
- Context: durable references (a code symbol name, a doc section title
  or item label) and design-doc pointers; no narrative a pointer can
  replace. Never a bare line number - see Cross-references.
- Decision (decision-gated items only): the question, a recommendation,
  and what evidence would change it. VD signs off before implementation.
- Constraints: gates, contract freezes, explicit out-of-scope list.
- Steps: numbered; each independently verifiable.
- Verification: exact commands and expected outcomes.

## Cross-references

Documentation cites code by SYMBOL. Every citation - of code or of
another document - is written in one machine-checked grammar: an
ordinary markdown link, so it renders and resolves on GitHub. The target
is the file, written relative to the citing document's own directory;
the text is what in that file is meant:

    [`rollTreeResidual`](../../src/bartcore/chain.hpp)  current state, by symbol
    [`GaussianResponse`](../../src/bartcore/model.hpp), [`ProbitResponse`](../../src/bartcore/model.hpp)  several symbols, one cite
    [`bart2()`](../../R/bart.R)  a trailing () is stripped
    [`dbartsSampler$setResponse`](../../man/dbartsSampler-class.Rd)  split on $ as well as ::
    ["hurdle.lognormal"](../../inst/tinytest/test-argument-surface.R)  verbatim fragment
    [Implementation record](../design/data-ownership.md#implementation-record)  doc to doc, by heading slug
    [src/bartcore/chain.hpp:2581](https://github.com/vdorie/dbarts/blob/d477a46be658d885b769dc186c2832991348187d/src/bartcore/chain.hpp#L2581)  history, a line at a commit
    retired: [`refuseHostMutation`](../../R/spec.R)  the construct is gone
    unresolved: [inst/include/dbarts/R_C_interface.hpp:40](https://github.com/vdorie/dbarts/blob/d477a46be658d885b769dc186c2832991348187d/inst/include/dbarts/R_C_interface.hpp#L40)  cannot be placed

- A target is a path relative to the citing document, and it must
  resolve to a file that exists: a citation into another repository is
  prose, not a cite. A link whose text is the target's own path or
  basename is a plain file link, not a cite; any OTHER link into a
  tracked file fails, because it reads as a cite and is checked by
  nothing.
- A symbol is checked component-wise - split on `::` and `$`, each part a
  whole-word token somewhere in that file. Adjacency is not required and
  no line number is involved, so a definition that moves needs no re-pin.
  Several symbols of one file are several links separated by `, `; that
  run is one cite, and a marker in front of it covers all of it.
- A `.md` target carrying a `#` fragment is a heading cite: the fragment
  must be GitHub's slug of one of the target document's headings -
  lowercased, everything but letters, digits, spaces, hyphens and
  underscores dropped, spaces to hyphens - and the link text is that
  heading, so a renamed section breaks the cite instead of drifting
  quietly. A heading of the citing document itself is `(#slug)`, with no
  path.
- A quoted fragment is checked as a literal substring. That is the form
  for a file with no symbols to name - a tinytest script; a tests/cpp
  citation names its test function instead. A bracket inside the fragment
  is backslash-escaped so the link still parses.
- A line number appears ONLY in the history form, a link to
  `https://github.com/vdorie/dbarts/blob/<sha>/<path>#L<a>-L<b>` whose
  sha is the full 40 hex digits and must be an ancestor of HEAD, and
  whose text repeats `path:a-b`, the claim the URL makes. The claim is
  read AT THAT COMMIT: the path must exist in that commit's tree and the
  cited line must be within the file's length there. A file deleted since
  therefore still cites cleanly, while a line that never existed at the
  named commit does not - which is what catches a bare `:NNN` whose file
  was guessed wrong. Landing notes and a plan's Landing section cite this
  way, pinned to the commit the note describes.
- `retired:` before a cite says the named CONSTRUCT is gone, so its
  content is not checked; the location must still be real - the target
  resolves, and a history cite's sha, path and line are checked as usual.
  The prose around it must say the thing is gone.
- `unresolved:` before a HISTORY cite says the LOCATION itself cannot be
  established: the target of a frozen record's line reference could not
  be placed at any candidate commit. The link must still parse and the
  sha must still be an ancestor; the path and the line are not checked.
  It is the honest marker for a record that cannot be repaired, never a
  way to quiet a cite that can be.
- A marker binds only when it sits immediately before the link, so
  `un-retired:` and any other word ending in `retired:` disarms nothing.
- A cite parked inside a fenced code block is not checked at all: a fence
  is a code sample or a transcript. Do not put a live cite in one.
- A symbol is found by token search over the whole file, so a name
  occurring only in a comment or a string satisfies its cite. Qualify a
  name the target file defines more than once - `ProbitResponse::computeLogLikelihood`,
  not `computeLogLikelihood` - so the token that answers is the one the
  sentence means.

Backticks belong inside a symbol cite's link text and nowhere else in
the grammar. `tools/check-doc-freshness.R`
checks every cite in everything under docs/, the top-level README.md,
man/*.Rd and vignettes/*.Rmd, and fails on any bare line reference left
outside the history form, so an unconverted citation cannot pass
unnoticed. State each fact in one home doc; elsewhere link to it by
title, do not restate it (a copied fact is a second thing to keep in
sync, and the one that rots).

## RNG classes and their gates

- neutral: draws unchanged.
  Gates: tests/cpp component tests; full tinytest suite.
- shifting: draws change, the posterior does not.
  Gates: the above, plus regenerate RNG-locked snapshots by replaying
  whole test files, re-record the equivalence baseline, and pass the
  statistical (z) mode against the previous baseline.
- posterior-changing: the stationary distribution or a default changes.
  Gates: all of the above, plus the exact-posterior gates
  (.github/workflows/exact-gates.yaml's per-family list) and a design
  note in docs/design/.

Hot-path changes of any class additionally need bench-sampler.R compare
on a quiet machine (maintainer-run; never concurrent with other load).

## Process by risk

Effort follows what a change can break (VD 2026-10-08, dec-B383). Pick
the tier from the diff, not from the plan's size; a slice that spans two
tiers takes the higher.

- Changes draws (the engine, a prior, a default, a sampler move, an exact or
  calibration gate): a plan with a blind critique; an implementer; one opus
  review that runs mutants, which no other agent does (dec-B1056) beyond the
  one run that proves a gate (Gate hygiene). The same reviewer checks the
  fix round unless the fixes change engine behavior, which takes a fresh
  review. The builder runs what
  [RNG classes and their gates](#rng-classes-and-their-gates) asks and
  GitHub does not: the z compare against the previous baseline.
- Small R-only fix (no draw moves; nothing a fit object carries changes; no
  argument, return shape or message changes beyond the fix's own; about 50
  lines of package code or fewer): no review agent. The orchestrator reads
  the diff; CI on the tip (check-standard, lint, doc-freshness) is the
  gate (dec-B769).
- R surface, no draw change (arguments, messages, return shapes, help): a
  short plan, or none where the ruling states the change; one sonnet
  review, whose reviewer also checks the fix round (from 2026-11-29 to
  2026-12-11, 15 of 35 R-surface reviewers' fix-round checks owed a
  further fix, 11 leaving out wording-only fixes; 8 of 13 over the twelve
  landings measured on 2026-10-08).
- When a review sends the same function back a second time, its report names
  the function, and the next step restates what the code should do, starting
  from what `lm` or a like function does, and rewrites it if a simpler rule
  covers the cases, instead of mending it again (dec-B1052).
- Docs, text, workflows, records: no review, except the process rules of
  this file, which are reviewed as the harness is.
- Gate-only slices (a test harness or a CI gate, no package code) take
  the R-surface tier's review, not the engine tier's: in the measured
  twelve, the one such slice took three reviews and two fix rounds and
  none of its six blocking findings was a package defect.
- Small rulings are batched: one R-surface slice and one engine slice for
  a sitting's small items, not one slice each.
- Records at a landing: the ledger entry for the calls made, the plan's
  Status and Landing note, and the board item (status Done). The plan and design indexes and the
  design Status lines are brought up to date in batches, before the
  merge at the latest.
- Work stays on its branch until the feature is complete: implemented,
  reviewed, gated, recorded and green in CI on the branch tip; only then
  does it merge into main (dec-B494). A feature built in several slices
  merges once, at the end. Engine features merge serially.

## Local checks

While working, run what helps. Then, once, on the commit you report, run
`tools/local-checks.sh <library>`: the format of the R files and the lint of
those the branch changed (air and lintr, each where it is installed), the lines
the mutation battery's faults are planted at, the documents' links and
citations, the whole R suite and, when C, C++ or configure changed, the C++
tests (dec-B1014). It can take 10 minutes: run it
in the background and wait on it. The lint of names not defined is left to
GitHub. The pull request opens at the builder's
report (a stack's: Landing, step 3), and the review runs beside GitHub's
checks. Nothing merges until those pass; the slower checks run on main at night
(CI). A failure goes to the builder with the review's findings.
Nobody reruns what GitHub runs to see whether it passes.

A recorded result that changes (a baseline, a snapshot) is compared on the Mac,
on the reference build, by whoever records it: Linux cannot tell a wrong
recording from a right one. A change of docs or records alone runs nothing
here, but one that goes to main without a pull request runs
`Rscript tools/check-doc-freshness.R .` first.

## Studies

A study behind changing a default prior holds up to academic scrutiny, and is
presented as a small research report: a PDF of at most 5 pages of text with as
many graphs as needed, self contained and easily read. It argues as others argue
for a default prior, and does not invent its own kind of argument (dec-B559). The
maintainer's questions of the negative binomial study (dec-B558) are ones it
should answer: whether its datasets are ones people meet, whether its estimands
are natural to each dataset, and whether it scores RMSE, bias and, where they
apply, heterogeneous effects.

Every study whose result decides a default, a sampler change or a gate follows
what published research of its kind would do: its readings, bars, datasets and
decision rules come from published comparisons, and anything without a
published model is named as the project's own (dec-B633). Landed studies are
brought up to that standard in order of priority (dec-B637; board item
study-firming). Before a report is written, published reports of its kind are
read for what they contain (dec-B626).

### Metrics and stopping rules

Every study of a default, a prior or a sampler change uses this set unchanged
(VD 2026-12-22). It may add a reading, marked as its own; it may not swap one.
"Ours" marks a rule with no published source. The problems, and the code that
scores them this way, are the evaluation suite's
([README.md](../../benchmarks/R/evaluation/README.md)).

Reported everywhere:

- Intervals are 95 percent (90 percent ends are stored), equal-tailed from the
  draws unless the table says otherwise. The estimate is the posterior mean.
- Average over rows within a data set, then over data sets; never over kinds of
  problem. All arms see the same data sets.
- Between arms: the mean log ratio of errors to the current default (the ratio:
  Linero and Yang 2018; the log: ours) and the difference in coverage, each with
  a 95 percent interval.
- Coverage above nominal is an error as coverage below it is (dec-B455): give
  each arm's distance from nominal, signed.
- Always beside: seconds, R-hat, effective draws, failed fits.

| Problem | Leads | Beside | Source |
|---|---|---|---|
| Known mean function f | RMSE of the posterior mean of f; coverage of f; both at 1,000 new rows | interval width; bias | Chipman 2010, 5.2.3; Tan 2024, App. L.1; He and Hahn 2023, Table 4 |
| Real outcomes, continuous | RMSE of y on test rows | CRPS over the training sd of y; coverage and width of predictive intervals | Chipman 2010, 5.1; Tan 2024, L.1; Zhao 2026, App. C |
| Yes/no outcomes | known truth: RMSE and coverage of the probability; real: log loss on test rows | Brier score; AUC, only to compare with published tables | Gelman 2008, 5.2; Gneiting and Raftery 2007; Erickson 2025 (AUC). Known truth: the first row carried over, ours |
| Treatment effects | average effect: RMSE in sd of y, and coverage; individual effects: RMSE within the sample, and coverage | bias; length; population average where rows are drawn from a known population | Hill 2011, 4.3; Dorie 2019, 6; Hahn 2020, Tables 2 and 3 |
| Inside a larger model | average effect: RMSE and coverage; the same per group | length; error and coverage of the group sd (ours) | Dorie and others 2022, 7 |
| Counts, known mean | f is the log of the expected count at exposure 1. RMSE of its posterior mean, its coverage, and the log score of new counts; all at 1,000 new rows | the log score's distance from that of the true distribution; bias; interval width; RMSE of the expected count; bias of 1/shape, and its coverage where the shape is finite; CRPS; predictive coverage | Wood 2016, 6; Klein 2015, 4.1; Krueger 2021, 2.2 and 4; Kowal and Canale 2020, A.1; Lloyd-Smith 2007 |
| Counts, real | log score on test rows | CRPS; predictive coverage | Kowal and Canale 2020, 5; Murray 2017, 5.2; Czado 2009 |
| Counts, treatment effects | the log ratio of the mean expected counts, treated over untreated, averaged over the rows the source design averages over: RMSE and coverage | bias; length; the same for the difference in mean expected counts; each row's log ratio, RMSE and coverage | Qu 2024, Table A2; Hill 2011 and Yadlowsky 2021 (each row) |

- The average effect is the one the source design scores (whole sample or the
  treated), and its truth is the quantity the interval is for. Its interval is
  the one `summary()` prints, mean plus or minus 1.96 sd (Hill 2011);
  equal-tailed beside.
- Counts: all lines on them are for choosing among versions by estimates and
  forecasts at the shipped run length. Mixing and speed get sets of their own.
- Counts. The log score averages the probability of the count over the draws,
  then takes the log (Krueger 2021). Arms are compared by its difference.
  Predictive coverage is Czado's (2009, 2.1): the mean of the nonrandomized
  transform at .975 less that at .025. Effects are log ratios, not in sd of y,
  with equal-tailed intervals. A failed fit gets the result of a constant rate
  (a negative binomial without predictors); beside it stands the comparison
  where both arms finished (Gijsbers 2024, 5.1.3).
- Monte Carlo error (Morris 2019, Table 6). Quantities first averaged over rows:
  sd over data sets / sqrt(count), on paired differences between arms; where the
  data sets run through a list of settings, equal weight to each setting and the
  sd within them (ours). Coverage of one effect a data set: sqrt(c(1 - c) /
  count), given with Wilson's (1927) interval, since that error is 0 at a
  coverage of 1. The RMSE of an average effect is one number over data sets: the
  ratio's interval is Fieller's, for the ratio of the paired means of the squared
  errors (Franz 2007). With few data sets it may have no upper end: "not
  resolved".
- Several splits of one data set share rows: the variance of their mean is the
  variance over the J splits times (1/J + test rows / training rows) (Nadeau and
  Bengio 2003).
- Across real data sets, the data set is the unit (Boulesteix 2015): show every
  set, then the mean log ratio with its t interval; beside it the interval from
  resampling data sets (Zhao 2026) and Wilcoxon's signed-rank test (Demsar 2006).
- Real sets of counts are chosen by the rule in the evaluation suite. The
  difference in log score takes the place of the log ratio. Rows of one unit
  stay on one side of a split (Roberts 2017). Outcomes that share rows are
  averaged first and count as one set (ours). Sets of 500 training rows or
  more (Erickson 2025, B.1) are put together, and the smaller ones by
  themselves. Better or worse is written only from the larger sets' mean and
  from single outcomes; name each where an arm did worse (Murray 2017, 5.1).
- No pass marks. We found no published size of loss that is too much. Give the
  estimate, its interval and the largest loss the interval still allows. Never
  write "the same" or "no difference".
- Counts: no word for a study or an arm as a whole. Say which arm did better or
  worse, on which measure, in which setting, by how much, with the interval
  (Siepe 2024). Those words are for intervals that leave out zero, held together
  by Bonferroni over the comparisons the plan names; for coverage the arm farther
  from nominal did worse if its own interval leaves out nominal too (ours); if
  not, "coverage differs, neither did worse". Where the interval holds zero, "no
  difference detected", with what it allows. A setting that did worse stands in
  the same paragraph as the mean.
- Counts, several candidates: any number, named beforehand, all on the same data
  sets. Each is compared with the default; with each other only if the study is
  also to choose among them (Demsar 2006, 3.2.2). One Bonferroni correction
  covers all pairs; state the number tried. This replaces "one main comparison".

How long a chain runs:

- Default runs use the shipped chains and draws and are never extended or
  dropped: they are what users get.
- Counts, choosing among versions: no long runs, so skip the other bullets. As a
  caution, not a pass mark, report R-hat and effective draws (Vehtari 2021) from
  the default runs, for the shape, f at the new rows and every effect scored.
  Give the share that misses the advice there; if above zero, say that the chains
  may have shaped the result, not that a longer run helps (Tan 2024, L.3).
- Long runs, on 10 data sets of each of four problems, for both main arms at 1,
  2, 4, 8 and 16 times the shipped warm-up and kept draws, show whether a
  difference belongs to the model or to short chains. Every length is run and
  shown, whether or not a shorter one settled. Settled means at least four
  chains, rank-normalized R-hat below 1.01, and bulk and tail effective draws
  above 400 (Vehtari 2021), for sigma, f at 25 fixed rows and every effect scored
  (Dorie 2022: check the quantity of interest).
- Not settled at the longest: say so, with the values, and do not credit the
  model with the difference. Expect this: longer warm-up can raise BART's R-hat
  (Tan 2024, 9.1).
- Ours: the 10 data sets, the 25 rows, the lengths, and what is concluded.

How many repetitions a study runs:

- Fixed before the first run, from the Monte Carlo error wanted (Morris 2019,
  5.3), and never fewer than published studies of the kind: 100 for a known f
  (Chipman 2010; He and Hahn 2023), 200 for treatment effects (Hahn 2020).
- One extension is allowed, if the plan names it: when the spread turns out
  larger than planned, recompute the count from the spread alone, without
  looking at which arm leads (Lakens 2022, internal pilot).
- Counts, choosing among versions: no extension. Numbers of data sets change only
  between studies, from the spreads earlier ones printed (Morris 2019, 5.3).
- No stopping or adding because of the result: it biases the estimate (Pawel
  2023). A study that must stop on the result fixes its looks and error rate
  beforehand (Lakens 2022).
- A limit on core-hours may set the size if stated first, with the precision it
  buys (Lakens 2022). If the precision is missed: "not resolved", with the
  interval.

Before the first run the plan fixes the analyses: one main comparison, the
problems, the counts and what would be recommended for each outcome. Nothing is
compared until every fit is done. The report takes each kind of problem by itself
and argues for a default; the maintainer decides. A small study may stop an idea
or call for a full one; it may not change a default or support a claim in NEWS.
The full one uses new seeds and does not count the small one's runs.

## Landing

The landing record is the plan's `## Landing` (or `## Landing note`)
note, its Status, the ledger entry for the calls made and the board item (status Done,
updated with `.claude/scripts/board/edit-issue.mjs <itemId> --status Done`). The
matching `docs/design/<x>.md` `Status:` line (`LANDED <date> (<commit>)`)
and the indexes are brought up to date in batches (Process by risk); the
design Status line is the record most often missed, so the batch checks
every landing since the last one.
release-candidate-review.md inserts its landing notes newest-first
under its "## Landing notes" heading; every other plan file appends at
the end. Never insert into the middle of a note sequence another doc
cites.

The procedure around those edits, as practiced:

1. Implement in a linked worktree branched off `origin/main`, with
   its own private R library (`R CMD INSTALL -l <lib> .` and `R_LIBS=<lib>`
   on every R call; `~/.Renviron` overrides `R_LIBS_USER`, so the prefix
   is not optional). One writer per worktree.
2. Review and gates by the slice's tier (Process by risk, above): for a
   change to draws, a second reader's review, which runs its own mutants
   and probes, against its own library. `--preclean` on every engine
   commit: a stale object silently fails the bitwise gates.
3. At the builder's report (Local checks), rebase onto `origin/main`, push
   the branch and open its pull request into main (dec-B929). The fix round
   and then, when the feature is complete (Process by risk), the records
   commit (a fast-forward keeps its hashes) go to the same branch. The pull
   request's triggers and path filters start every workflow its diff owes
   (CI, below). The nightly checks can be dispatched on the branch when a
   change is likely to break one: `gh workflow run nightly.yaml --ref <branch>`
   for all of them, or one by its own file. The merge script reads a
   dispatched run on the head as it reads the others: it waits for one still
   going and refuses on a red one. valgrind's list
   (`.github/valgrind-targeted.txt`) is the only check that sees a leak on the
   R-loaded path: a change that adds memory handling or an error path in the
   R-to-C++ layer adds a test file reaching it in the same pull request.
   A stack: when two reviewed features wait on each other, open one pull
   request, for the top of the stack, when both are ready to land, and land
   that. Main fast-forwards through both; the lower one is not landed on its
   own first, so its checks run once, as part of the top's.
   There is no x86 leg: the x86 bench box is for timings, new SIMD kernels,
   and statistical readings that must be taken on x86 (a mixing bound read
   on both machines, say), not for landing gates (dec-B769). Land with
   `.claude/scripts/land-pr.mjs`: it fast-forwards main to the head and
   pushes main only when main is an ancestor of the head and every owed
   check passed on that head; GitHub then marks the pull request merged. A
   check skipped by a label that the pull request carries also passes, and
   its line in the script's output names the label. A run that failed, or
   was cancelled after it started, still refuses, so a pull request labeled
   after such a run needs a new commit, not `--runner-fault`. If main moved
   meanwhile, rebase, rewrite the records commit for the new hashes and push
   the result as a
   new branch `<branch>-r<k>`. When main moved by records commits only,
   land on the same pull request with `--carry-from <the pull request's
   head>`: a check whose filter ignores every file that differs keeps its
   result, and the rest rerun. When main moved by code, open a new pull
   request for the new branch and close the old one naming it; every owed
   check runs again. Either way the
   old branch holds a records commit rewritten only for its hashes, a
   pre-rebase copy that counts as merged, so it is deleted without asking
   (Git, pushes and deletion in the ruleset). Records cite only hashes that
   end up ancestors of `origin/main` (`git merge-base --is-ancestor`); a
   rebase renames them.
4. Clean up the worktree and its library only after the merge script
   landed it (exit 0, "landed: <sha> is pushed to main"), each deletion its
   own command on a literal path; never read a merge's or push's status
   through a pipe: `git merge --ff-only X | tail -1` reports tail's exit
   status, not the merge's.
5. On main only doc-freshness and pkgdown follow the push: the merge is a
   fast-forward to the commit the pull request tested. Watch those two. Then
   delete the merged branch, and
   any `-r<k>` branch, on origin (dec-B844, checked by `git cherry`). If
   the script left the pull request open, close it with a comment naming
   main's sha.

Each session closes out (dec-B629). The maintainer calls a wind-down: no
new work starts and the lines in flight finish. Then every agent-made call
recorded in the session (each section A entry written in it, and the
calls of plans built or amended in it) is brought to the maintainer to
ratify or reject. Each entry's Marked line records the answer, and a
rejected call gets a fix. Then the follow-ups are planned. Landings do not
wait for the close-out.

Independent file-disjoint slices may run in parallel worktrees off one
base, each with its own implementer; they stack by rebase in slice order,
and the local checks and cross-slice probes run once on the top. Hard chains
stay serial.

## Reviewer checklist

The reviewer runs the test files the change touches and its own probes, for a
change to draws or the engine their mutants too (dec-B1056), and no more
(Local checks).

- A `_pkgdown.yml` entry plus `pkgdown::check_pkgdown(".")` for every new
  exported Rd topic.
- `inst/NEWS.Rd` must parse when touched: gate on a non-NULL result from
  `tools:::.build_news_db_from_package_NEWS_Rd("inst/NEWS.Rd")` and its
  entry count. `tools:::.build_news_db(".")` is a silent no-op.
- When `R CMD check --as-cran` is run by hand, build the tarball from a clean
  copy staged outside the tree; CRAN's core limit fires parallel's own error
  before the package's validation does.
- A change that adds, lifts or rewords a refusal, or moves what a family
  takes, brings docs/design/feature-matrix.md and the pins of
  benchmarks/R/composition-matrix.R up to date in the same commit.
- Build provenance before trusting a suite: the installed package's mtime
  must postdate the source it claims to test, and the build MODE must be
  the one the gate expects: `dbarts:::buildInfo()$mode` on the library
  under test. The objects under src/ do not depend on the generated
  config headers, so a plain install after a reference install silently
  keeps the reference objects; every change of `--configure-args` needs
  `--preclean`.
- C/C++ held to the standard the maintainer named (2026-11-10): "For the
  internal work, we used to pride ourselves on having some of the best C++
  in the R ecosystem - I'd like to try and keep that standard." Clear
  interfaces and ownership; no dead or half-removed paths; no duplicated
  logic or special case where the general shape fits; engine code
  R-agnostic; Doxygen in the LLVM house style; tests that pin what they
  claim. Code below that bar is a finding even when the gates pass.
- Repeated code, in any language: search for existing code that already does
  the job, and for the change's siblings (the other families, precisions, paths
  and packages it should reach). The report says what was searched (dec-B1051).

## Gate hygiene

- The equivalence harnesses' terminal summary line is not evidence.
  Count the per-scenario "identical draws (same RNG stream)" lines and
  require the full scenario count with no "max |z|" line. Any skipped
  scenario or any |z| means a wrong baseline file or a real change.
  benchmarks/baselines/MANIFEST names the current baselines.
- Count warnings with `withCallingHandlers`; a bare `expect_warning`
  is blind to extras. Muffle a third-party warning at its source only when
  it is meaningless to the user, and pin new leaks by pattern per class
  rather than retreating to a pattern-only expectation.
- Prove a new or changed gate (a CI job, a harness, a check script; not each
  new test) discriminates by running, once, the mutation it exists to catch.
  Run it, and any mutant, first against the one C++ suite
  (`./test_bartcore <suite>`) or R test file that should catch it; only one
  that survives meets the rest. Exit 2 from test_bartcore is no catch:
  nothing ran. A fault in src/misc, src/external or src/rc reaches tests/cpp
  only after `R CMD INSTALL`. After reverting a mutation, `touch` the file:
  an `mv` back preserves the mtime and the next install keeps the mutated
  object.
- `expect_equal` on an always-NULL field is a no-op, and a fixture whose
  factor has one level vacates its pin. A constant "filler" predictor
  column is not inert either; never use one to disable splitting.
- A snapshot-valued test is replayed as a whole file when its draws move;
  the values depend on the file's full execution history.
- To reproduce a finding of the cpp-leak job on the Mac, build tests/cpp with
  `OPT="-O2 -g -fsanitize=address,undefined"` and run with
  `ASAN_OPTIONS=detect_container_overflow=0` (container-overflow is a
  false positive from mixing instrumented objects with the
  uninstrumented static libraries). On macOS symbolization spawns `atos`,
  which raises the Developer Tool Access prompt; a prompt means a
  diagnostic fired, so read the count.
- The R-loaded path (the bridge, the flat C entry file, anything only a
  `.Call` reaches) is sanitizers.yaml's, which runs the whole suite
  instrumented. Its findings can be reproduced on macOS too. SIP strips `DYLD_INSERT_LIBRARIES` from the
  `bin/R` shell wrapper, not from `$(R RHOME)/bin/exec/R`. Build with
  `R_MAKEVARS_USER=<file adding -fsanitize=address to CFLAGS, CXXFLAGS
  and LDFLAGS> R CMD INSTALL --preclean --no-test-load -l <lib> .` (the
  load test runs under the wrapper and would fail on uninstalled
  interceptors), then run the suite as
  `R_HOME=$(R RHOME) R_LIBS=<lib>
  DYLD_INSERT_LIBRARIES=<.../libclang_rt.asan_osx_dynamic.dylib>
  ASAN_OPTIONS=detect_container_overflow=0 $(R RHOME)/bin/exec/R --vanilla
  --no-echo -f <driver.R>`; `R_HOME` is not optional, the exec binary not
  setting it itself. Skip any test file that spawns a worker R process -
  the child goes through the wrapper and aborts on "Interceptors are not
  working".
- A renamed OPTIONAL state block is a silent misread, not an error, unless
  the format floor moves with it; see the registry rule at
  [`stateFormatVersion`](../../src/R_interface_bartcore.cpp).

## CI

What a change can break decides which checks run before its merge; the rest run
at night (dec-B1017). The path filters are in each file under `on:`.

| a pull request that changes | starts |
|---|---|
| anything | doc-freshness |
| package code or tests | check-standard (R release on Linux and Windows, and the API hash), lint, pkgdown |
| what can move a draw: R code, C or C++, the snapshot tests, the baselines | equivalence's draws job, with the composition matrix |
| C, C++ or configure | also exact-gates, cpp-tests' first job, sanitizers' gcc build, rchk |
| a gate's own files, or `tests/cpp/` | that gate: exact-gates, or cpp-tests |
| a study script | lint |
| a workflow | itself, except a weekly or monthly one, which is dispatched on its branch before it lands |

- Nightly: nightly.yaml calls check-standard, mac, cpp-tests, exact-gates,
  equivalence, sanitizers and valgrind (its list), each with every job but
  equivalence's draws, which has no base commit to compare with at night; the
  composition matrix is in that job, and so runs on pull requests and dispatches
  only. The night is skipped when the one before passed and nothing but docs and
  studies changed since; Sunday's always runs, and meets a new R, compiler or
  version of a dependency.
- Weekly: valgrind on the whole suite (skipped like a night, but for the first
  Saturday of a month), exact-gates-weekly (the full gates, and
  the test files with an at_home() block with it on), sbc, rchk and lint.
  Monthly: revdep-smoke.
- A push to main: doc-freshness, since records go there without a pull request,
  and pkgdown, which publishes the site.
- By hand, on any branch: every one, `gh workflow run <file> --ref <branch>`.

Before a release, put the release commit at the tip of a branch or tag, start
these on it, and read that every run on it is green:

    for w in nightly valgrind exact-gates-weekly sbc rchk revdep-smoke lint \
      doc-freshness pkgdown; do gh workflow run $w.yaml --ref <branch or tag>; done
    gh run list --commit <full sha> --limit 50

The nights, one line each:

    gh run list --workflow nightly.yaml --event schedule --limit 100 \
      --json createdAt,updatedAt,headSha,conclusion,attempt,url

A night of a minute or two had nothing to test: leave it out of the count. A
night failed when a job in it failed. When its only bad jobs are "cancelled" and
no machine picked them up, it still reads "failure", but tested nothing there:
rerun it with `gh run rerun <id> --failed`, and do not count it. With an
`attempt` above 1, read the first with `gh run view <id> --attempt 1`. A red
night is mended before other work (dec-B1017). GitHub starts a night 6 to 20
hours late, or drops it (a date without a line); the next covers what it missed.

Long steps run several processes at once, as many as the machine has cores,
through .github/run-parallel.sh: the exact gates, one process a gate, the
suites of tests/cpp in cpp-leak, and the
test files under the sanitizers and valgrind, in a fixed number of shards of
whole files (.github/test-shard.R). Each command's output is printed whole when
it ends and a table of minutes closes the step; a failure, a crash or a command
that never ran fails it. The files share the machine, so a limit on wall-clock
time in a test is tighter there: test-prior-predictive.R allows 1.5 s for a
call. To repeat a shard, `SHARD=3 SHARDS=16 Rscript
.github/test-shard.R` against an installed package.

Notes on single workflows:

- cpp-tests, all on Linux. Its
  cpp-tests job runs tests/cpp on arm64 and its cpp-leak job builds them under
  ASAN and UBSAN with the leak sanitizer on, with clang (sanitizers.yaml keeps
  detect_leaks=0 because R itself leaks). The suites that share a random stream
  run there in one process and the others in one each, so every test draws what
  it draws in one run of them all. The lists are in .github/cpp-leak-suites.sh,
  which the cpp-tests job also runs, so a suite in neither fails the pull
  request. That job also runs `./test_bartcore cells`
  ([test_cells.cpp](../../tests/cpp/test_cells.cpp)), a second program whose
  engine counts the ways its passes take, held to the slow ways the test lists:
  - Its cells: one fit for each combination of storage, kind of rule, weights,
    precision, variance forest and test rows, with one forest of constant
    leaves. Beside them, over each storage and kind of rule: monotone and linear
    leaves; two forests with amplitudes, and multinomial's; and a column of 3
    cuts or levels beside one of 1000 cuts or 300 levels. Every fit predicts, a
    weighted one from kept trees and the others from the current ones, from a
    matrix (which R makes of a data frame), from columns of values and of codes
    (which the C interface takes), or from sparse columns.
  - Left out, since the engine chooses nothing by them: pairs of the added
    things, the response families, one-byte codes (there are none) and a sampler
    made over a store. Left out though they have ways of their own: `rule_gibbs`
    and growing from the root, threads, what runs between sweeps, and a tree
    past 256 nodes, which the leafmap suite has.
  - The slow ways that a slice of
    [engine-abstractions.md](engine-abstractions.md) ends: the variance forest
    keeps lists of its trees' rows, moves them to score a birth or a new rule of
    a leaf's parent, and sums its leaves after the residual (S7f). S7h turns the monotone and the
    several-forest cells refused in single precision into fits, and S5 gives the
    forests with amplitudes the test fits that the engine does not form for them
    today.
  - Those that a board item is for: `predict` with linear leaves asks how a
    covariate is stored at every cell where other columns are sparse or a
    factor's come as codes; and a linear leaf's predictions read the number of
    covariates at each row, which nothing counts.
  - Those that stay: linear leaves list the rows of the leaves a move proposes,
    of every leaf in the first sweep and in each sweep of a logistic fit, whose
    cross-products are not held, of one below the switch to the square-root
    factor, and of leaves past the 256 MB budget; and a linear leaf past 4
    covariates reads their number at each row in its sums and its fits.
- lint: tools/check-engine-shapes.R holds a few patterns of the engine's
  sources, those a second copy of a loop would bring back, to the files where
  each belongs, and plants a line for each to show that it is caught.
- equivalence: its draws job installs the reference
  build (`--enable-reference-build`, which sums in one order everywhere) of the
  base commit and of the change, runs each commit's three equivalence harnesses
  on its own build (the first 2 of the 20 seeds, at full length) and compares
  the two bit for bit, on one machine (`.github/compare-draws.sh`). Two seeds,
  where the Mac's compare runs 20, is the harness's choice (dec-A645),
  not part of the ruling: of 13 planted changes the job's compare caught 12, and
  the 13th, a tiny shift in a gamma draw's cutoff, got past 20 seeds on the Mac
  too, in the 56 scenarios run (the three slowest left out). A scenario without a
  result, or with fewer seeds than were asked for, fails, on either side. A
  difference fails, except in a scenario whose recorded values in
  benchmarks/baselines the pull request changes: a change of draws is declared
  by recording its baselines again. "No verdict" means the base commit did not
  repeat its own draws there, so nothing is known of the change. The job also
  runs the four seeded-drift snapshot files. They exit on any other build,
  so a plain install and `tinytest::test_package("dbarts")` never run
  them; to run them locally, `R CMD INSTALL --preclean
  --configure-args=--enable-reference-build .` and then
  `tinytest::run_test_file()` on each. They were recorded on arm64 macOS
  and pass on Linux, arm64 and x86-64, within their tolerance; exact-gates runs
  them on x86-64, after its cross-host compares. Last it runs the composition
  matrix (benchmarks/R/composition-matrix.R: every claim of
  docs/design/feature-matrix.md attempted on the installed build, seconds).
- exact-gates: its gates are spread over four jobs. Its gate loop runs on the shipped build; the two cross-host
  equivalence compares that follow get their own reference install, the
  tier-1 bound being tighter than the shipped draw path holds off-host.
- pkgdown: README.md is an input.
  Its concurrency group is "deploy" only for a push or dispatch on main
  or a release; any other run has its own group, so a branch run never
  cancels main's. It deploys only from main or a release.
- The workflows' setup-r and setup-pandoc steps retry once after 30
  seconds when the download fails or times out. setup-r's first attempt has 3
  minutes (12 on windows-11-arm). Before its retry,
  .github/wait-before-retry.sh moves the Azure apt mirror to the end of the
  image's mirror list on Linux, since apt stays on a mirror that sends slowly,
  and ends a first attempt that still holds the package locks. The long Linux jobs
  of a pull request (check-standard, exact-gates and cpp-tests but its
  ThreadSanitizer job) move the mirror before the first attempt. The setup steps
  stay in each workflow: a composite action's steps cannot carry
  timeout-minutes.
- doc-freshness: nothing ignored, by design. It also runs
  `composition-matrix.R --parse`, which reads feature-matrix.md against the
  harness's pins without the package, so a docs-only edit of the matrix is
  checked too.
- check-api-hash (part of check-standard.yaml): a dedicated job, full
  checkout history, running
  [`tools/check-api-hash.sh`](../../tools/check-api-hash.sh). It reads
  the newest tag matching `v1.*` or `1.*` - `v<major>.<minor>-<patch>`,
  matching R's own version string, or the same without the `v`, this
  repo's existing spelling (`0.8-7`) - picking the newest by version
  across either spelling, and fails when
  [`DBARTS_C_API_HASH`](../../inst/include/dbarts/dbarts.h) moved since
  that tag but the major/minor pair did not. No `1.*`-or-later tag
  exists yet, so it prints "no release tag, skipped" and passes; this
  repo's pre-1.0-0 tags (`0.8-7`, `bartcore-pre-cran-rebase`) predate
  the major-1 line and do not match either pattern.

The Mac. mac.yaml holds the two jobs that need one, R CMD check and
the C++ tests with the snapshot files and the three `--bitwise` compares with
the baselines benchmarks/baselines/MANIFEST calls current, all 20 seeds. Only
there are found: a check failure of the Mac's own, a difference that Apple's
compiler or math library makes, and a baseline recorded wrongly or from another
commit.

A red Mac job: the fault is in one of the commits since the last night
that passed, which may be several merges, and main has it. Read the step first; a
failed setup step is the runner's. In R CMD check, compare with the Linux and
Windows checks of the same commit. In the compares, see which scenarios are named:
if a merge since the last pass recorded their baseline again, that file is the first
suspect; if none did, the draws moved in a way the Linux compare cannot see. Bisect
on an arm64 Mac with the reference build and `EQUIVALENCE_SCENARIOS`. A red
equivalence job is read the same way, but bisected on x86-64 Linux with the
default build, which is what it tests.

GitHub binds only `schedule` to the default branch, which is main.

Reading a red run: "cancelled" usually means the job hit its
`timeout-minutes` and left its running step cancelled; a step that hits its own
`timeout-minutes` fails ("The action has timed out"). A setup-r or setup-pandoc
step is retried once if it did not succeed, so a job's limit covers both
attempts at their step limits plus the job's slowest work. A timeout is never
rerun to green: compare the duration to the limit and read the step timings. A red that goes green on a
same-commit rerun is the runner-hardware class,
and the same-commit rerun is the first probe. A Linux-only red with macOS
and Windows green is the BLAS/platform class. Either way the fix is
host-independent code, never a retry, and the red run stays red in
history. Poll with `gh run list --commit <full sha>` (a short sha
silently matches nothing) and, after a rerun, by run id. A `run: |` step
wrapping `Rscript -e '...'` is a single-quoted shell string, so no
apostrophe anywhere inside it, comments included.
