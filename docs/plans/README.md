# Plan process

The backlog is the private GitHub project board vdorie/1, one draft item
per open piece of work, titled by its slug (list it with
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

One file per board item, `<item>.md`, named by the item's slug (its board title). A small decision-gated stub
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

- Changes draws (the engine, a prior, a default, a sampler move, an exact
  or calibration gate): a plan with a blind critique; an implementer; one
  opus review that runs mutants. The same reviewer checks the fix round
  unless the fixes change engine behavior, which takes a fresh review.
  Builder's local gates: the RNG class's battery above, the full tinytest
  suite, sanitizers on tests/cpp, and the arm64 reproducibility snapshots.
  The builder runs no local `R CMD check` (CI runs it on five
  configurations, and on the Mac after the merge) and no local R-loaded
  ASan run (sanitizers.yaml runs the whole suite instrumented). A change
  that records a baseline again gets its bitwise compare on the builder's
  Mac before the pull request: Linux cannot tell a wrong recording from a
  right one. No x86 leg: the landing takes its pull request's workflows
  (Landing, step 3).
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
  landings measured on 2026-10-08); locally the test files the change touches, the snapshots, lint,
  air, doc-freshness and the codoc checks. CI runs the full suite, check
  and sanitizers.
- Docs, text, workflows, records: no review; lint, air and doc-freshness.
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
  merges once, at the end. On main each commit runs in its own
  concurrency group, so a merge does not cancel the previous one's runs.
  Engine features merge serially.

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
| Counts | log score on test rows | CRPS; predictive coverage | Gneiting and Raftery 2007; choice ours |

- The average effect is the one the source design scores (whole sample or the
  treated), and its truth is the quantity the interval is for. Its interval is
  the one `summary()` prints, mean plus or minus 1.96 sd (Hill 2011);
  equal-tailed beside.
- Monte Carlo error (Morris 2019, Table 6). Quantities first averaged over rows:
  sd over data sets / sqrt(count), on paired differences between arms. Coverage
  of one effect a data set: sqrt(c(1 - c) / count), given with Wilson's (1927)
  interval, since that error is 0 at a coverage of 1. The RMSE of an average
  effect is one number over data sets: the ratio's interval is Fieller's, for
  the ratio of the paired means of the squared errors (Franz 2007). With few
  data sets it may have no upper end: "not resolved".
- Several splits of one data set share rows: the variance of their mean is the
  variance over the J splits times (1/J + test rows / training rows) (Nadeau and
  Bengio 2003).
- Across real data sets, the data set is the unit (Boulesteix 2015): show every
  set, then the mean log ratio with an interval from resampling data sets (Zhao
  2026), and Wilcoxon's signed-rank test (Demsar 2006).
- No pass marks. We found no published size of loss that is too much. Give the
  estimate, its interval and the largest loss the interval still allows. Never
  write "the same" or "no difference".

How long a chain runs:

- Default runs use the shipped chains and draws and are never extended or
  dropped: they are what users get.
- Long runs, on 10 data sets of each of four problems, for both main arms, show
  whether a difference belongs to the model or to short chains. Settled means at
  least four chains, rank-normalized R-hat below 1.01, and bulk and tail
  effective draws above 400 (Vehtari 2021), for sigma, f at 25 fixed rows and
  every effect scored (Dorie 2022: check the quantity of interest).
- Not settled: double warm-up and kept draws, up to 16 times the shipped length.
  Then stop, report "not settled" with the values, and do not credit the model
  with the difference. Expect this: longer warm-up can raise BART's R-hat (Tan
  2024, 9.1).
- Ours: the 10 data sets, the 25 rows, the doubling, the cap, and what is
  concluded.

How many repetitions a study runs:

- Fixed before the first run, from the Monte Carlo error wanted (Morris 2019,
  5.3), and never fewer than published studies of the kind: 100 for a known f
  (Chipman 2010; He and Hahn 2023), 200 for treatment effects (Hahn 2020).
- One extension is allowed, if the plan names it: when the spread turns out
  larger than planned, recompute the count from the spread alone, without
  looking at which arm leads (Lakens 2022, internal pilot).
- No stopping or adding because of the result: it biases the estimate (Pawel
  2023). A study that must stop on the result fixes its looks and error rate
  beforehand (Lakens 2022).
- A limit on core-hours may set the size if stated first, with the precision it
  buys (Lakens 2022). If the precision is missed: "not resolved", with the
  interval.

Before the first run the plan names one main comparison, the problems, the
counts and what would be recommended for each outcome. The maintainer decides. A
small study may stop an idea or call for a full one; it may not change a default
or support a claim in NEWS. The full one uses new seeds and does not count the
small one's runs.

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
   change to draws, a second reader's review, which audits the builder's
   gate logs (below, Reviewer checklist) and runs its own mutants and
   probes, against the slice's own library. `--preclean` on every engine commit: a stale
   object silently fails the bitwise gates.
3. When the feature is complete (Process by risk), rebase onto
   `origin/main` (re-gating what the rebase touches), write the records
   commit on the branch (a fast-forward keeps its hashes), then push the
   branch and open its pull request into main (dec-B929). The pull
   request's triggers and path filters start every workflow its diff owes;
   for an engine landing the cpp-leak job (tests/cpp under ASAN and UBSAN
   with the leak sanitizer), sanitizers and exact-gates are among them.
   Nothing is dispatched by hand except a workflow the merge script reports
   never started. valgrind's short run (the files in
   `.github/valgrind-targeted.txt`, the only check that sees a leak on the
   R-loaded path) starts on every pull request that changes package code or
   tests (dec-B939); the full run stays weekly. A change that adds memory
   handling or an error path in the R-to-C++ layer adds a test file reaching
   it to that list in the same pull request.
   A stack: when two reviewed features wait on each other, open one pull
   request, for the top of the stack, when both are ready to land, and land
   that. Main fast-forwards through both; the lower one is not landed on its
   own first, so its checks run once, as part of the top's.
   There is no x86 leg: the x86 bench box is for timings, new SIMD kernels,
   and statistical readings that must be taken on x86 (a mixing bound read
   on both machines, say), not for landing gates (dec-B769). Land with
   `.claude/scripts/land-pr.mjs`: it fast-forwards main to the head and
   pushes main only when main is an ancestor of the head and every owed
   check passed on that head; GitHub then marks the pull request merged. No
   pull request waits for a Mac (dec-B1013): R CMD check on the Mac and the
   compares with the recorded baselines run on main after the merge (CI,
   below), equivalence.yaml's statistical compare among them (dec-A648). If
   main moved meanwhile, rebase (re-gating what the rebase touches),
   rewrite the records commit for the new hashes and push the result as a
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
5. Watch CI on main to green (below). In the runs of check-standard,
   cpp-tests, exact-gates, lint and sanitizers the jobs read "skipped" when
   the pull request passed that workflow on the same commit, first time and
   with no other run of it there, failed or unfinished, and the run is
   green: nothing is left to wait for in it, and the pull request's run is the
   evidence. Jobs that do run there mean that no such pass was found, and
   they count as on a pull request; a workflow whose pull request run needed a
   rerun to pass runs again on main. pkgdown, doc-freshness, mac and, where the
   diff can change draws, equivalence always run.
   The Mac jobs and equivalence are part of what is watched: a landing is not
   green until they passed on its commit or on a later one that replaced it. Then
   delete the merged branch, and
   any `-r<k>` branch, on origin (dec-B844, checked by `git cherry`). If
   the script left the pull request open, close it with a comment naming
   main's sha. The next engine feature branches off a main whose engine CI
   is green; an R-surface feature need not wait.

Each session closes out (dec-B629). The maintainer calls a wind-down: no
new work starts and the lines in flight finish. Then every agent-made call
recorded in the session (each section A entry written in it, and the
calls of plans built or amended in it) is brought to the maintainer to
ratify or reject. Each entry's Marked line records the answer, and a
rejected call gets a fix. Then the follow-ups are planned. Landings do not
wait for the close-out.

Independent file-disjoint slices may run in parallel worktrees off one
base, each with its own implementer and gate run; they stack by rebase in
slice order and the batch is gated once with one merged-tree battery plus
cross-slice probes. Hard chains stay serial.

## Reviewer checklist

The reviewer audits the builder's logs rather than rerunning them: the
full suite, the equivalence trio, the snapshot files, and the cheap chain
(lintr, air, rc-codoc, win-drift, doc-freshness, verify-anchors). Each log
must name the tip's sha and the library it ran against, and each gate's
own exit status (a pipe into `tail` masks it). The bullets below say what
each cheap gate must show. CI's lint.yaml and doc-freshness.yaml on the
tip are the gate for the chain. The reviewer reruns
only the test files the change touches, their mutants and its own probes,
and reruns a full gate only when its log is missing, from another sha, or
doubtful. CI on the tip is the full-suite gate (dec-B769).

The builder's local pre-push chain (the cheap chain above) and its local
bitwise equivalence trio and snapshot files are feedback before the push,
not landing gates; CI on the tip is the gate. A builder may skip the trio
for a change that cannot reach the engine.

- `air format --check .` tree-wide, and `lintr::lint()` on every touched R
  file against the slice's own library (a stale library manufactures
  `object_usage_linter` false positives). `lintr::lint_package()` whenever
  a slice moves names, touches many R files or edits NAMESPACE; per-file
  lintr is necessary, not sufficient. `air.toml` excludes docs/, whose
  verbatim records must not be reformatted.
- A `_pkgdown.yml` entry plus `pkgdown::check_pkgdown(".")` for every new
  exported Rd topic.
- `inst/NEWS.Rd` must parse when touched: gate on a non-NULL result from
  `tools:::.build_news_db_from_package_NEWS_Rd("inst/NEWS.Rd")` and its
  entry count. `tools:::.build_news_db(".")` is a silent no-op.
- `R CMD check --as-cran` runs in CI (check-standard, five configurations; the
  Mac's on main, in mac), not locally. When one is run by hand, build the tarball from a clean copy
  staged outside the tree; CRAN's core limit fires parallel's own error
  before the package's validation does.
- A change that adds, lifts or rewords a refusal, or moves what a family
  takes, brings docs/design/feature-matrix.md and the pins of
  benchmarks/R/composition-matrix.R up to date in the same commit, and runs
  that script (about 5 seconds).
- `tools/check-rc-codoc.R` (reference-class methods, which `codoc` cannot
  see) and `tools/check-doc-freshness.R`, each gated on its OWN exit
  status. A `Rscript ... | tail -1` chain masks a failure behind tail's
  exit 0.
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
- Prove a gate discriminates by running the mutation it exists to catch.
  After reverting a mutation, `touch` the file: an `mv` back preserves the
  mtime and the next install keeps the mutated object.
- `expect_equal` on an always-NULL field is a no-op, and a fixture whose
  factor has one level vacates its pin. A constant "filler" predictor
  column is not inert either; never use one to disable splitting.
- A snapshot-valued test is replayed as a whole file when its draws move;
  the values depend on the file's full execution history.
- Sanitizers, locally, before pushing any engine commit that makes new
  numerics reachable: build tests/cpp with
  `OPT="-O2 -g -fsanitize=address,undefined"` and run with
  `ASAN_OPTIONS=detect_container_overflow=0` (container-overflow is a
  false positive from mixing instrumented objects with the
  uninstrumented static libraries). On macOS symbolization spawns `atos`,
  which raises the Developer Tool Access prompt; a prompt means a
  diagnostic fired, so read the count.
- That bullet covers tests/cpp, and the cpp-leak job runs the same build
  on Linux with the leak sanitizer on. The R-loaded path (the bridge, the
  flat C entry file, anything only a `.Call` reaches) is sanitizers.yaml's,
  which runs the whole suite instrumented; builders do not repeat it. To
  reproduce one of its findings locally, the path IS reachable on macOS. SIP strips `DYLD_INSERT_LIBRARIES` from the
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

Workflows on a push to main and on a pull request into main, and what they
ignore (read the yaml for the current lists; this is the shape).
check-standard, cpp-tests, exact-gates, lint, pkgdown and sanitizers take
one list for both, through a YAML anchor, so the two cannot drift. mac and
equivalence run on main only.

On a push to main, check-standard, cpp-tests, exact-gates, lint and sanitizers
start with a job, passed-already, that asks GitHub whether the same workflow
passed on the same commit in a pull request (.github/passed-on-pull-request.sh),
and skip their other jobs when it did. Anything short of a clear yes runs
everything: a run on that commit that failed, is still going or passed only
when rerun, a commit pushed without a pull request, an error. On other events passed-already is itself skipped and
nothing waits for it. check-standard and lint also run every Sunday on main, in
full: that meets a new R or a new version of a dependency, and it renews the
dependency caches, which a pull request can read from main but not from another
pull request. exact-gates-weekly renews the one with the BART package. mac runs
every Sunday too.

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

What each ignores:

- check-standard, sanitizers: `docs/**`, `TODO`, `**.md`,
  `benchmarks/**`. sanitizers also ignores `inst/NEWS.Rd`.
- cpp-tests, all on Linux: `docs/**`, `TODO`, `**.md`, `inst/NEWS.Rd`,
  `man/**`. It does NOT ignore `benchmarks/**`, which its draws job runs. Its
  cpp-tests job runs tests/cpp on arm64 and its cpp-leak job builds them under
  ASAN and UBSAN with the leak sanitizer on, with clang (sanitizers.yaml keeps
  detect_leaks=0 because R itself leaks). The suites that share a random stream
  run there in one process and the others in one each, so every test draws what
  it draws in one run of them all; a suite in neither list fails the job. Its draws job installs the reference
  build (`--enable-reference-build`, the scalar fixed-order draw path) of the
  base commit and of the change, runs each commit's three equivalence harnesses
  on its own build (the first 2 of the 20 seeds, at full length) and compares
  the two bit for bit, on one machine (`.github/compare-draws.sh`). Two seeds,
  where the Mac's compare on main runs 20, is the harness's choice (dec-A645),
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
  them on x86-64, after its cross-host compares.
- mac: `docs/**`, `TODO`, `**.md`. No pull request starts it (next).
- exact-gates: `docs/**`, `TODO`, `**.md`, `inst/NEWS.Rd`.
  It does not ignore benchmarks/. Its gates are spread over four jobs. On main each commit is
  its own concurrency group, so a later push no longer cancels a slice's
  run; on other branches a newer push still supersedes an older one. Its first
  check is the composition matrix (benchmarks/R/composition-matrix.R: every
  claim of docs/design/feature-matrix.md attempted on the installed build,
  seconds). Its gate loop runs on the shipped build; the two cross-host
  equivalence compares that follow get their own reference install, the
  tier-1 bound being tighter than the shipped draw path holds off-host.
- lint: `docs/**`, `TODO`, `**.md`, `benchmarks/baselines/**`.
- pkgdown: `docs/**`, `TODO`, `benchmarks/**`, but not `**.md`
  (README is an input).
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

The Mac (dec-B1013). mac.yaml holds the two jobs that need one, R CMD check and
the C++ tests with the snapshot files and the three `--bitwise` compares with
the baselines benchmarks/baselines/MANIFEST calls current, all 20 seeds. They
run on main after each merge, always (they do not ask passed-already), and
every Sunday. Only there are found: a check failure of the Mac's own, a
difference that Apple's compiler or math library makes, and a baseline recorded
wrongly or from another commit. Each job waits in a line of its own: a started
one finishes, and of those waiting behind it only the newest is kept. GitHub
counts a job that waits for a machine as started, so one older job may still
run before the newest. A replaced job ends as "cancelled" with the note "a
higher priority waiting request", and its commit is tested by the newer run. A
job no machine picked up ends as "cancelled" too, with the note "not acquired
by Runner"; it tested nothing and is not a pass. `land-pr.mjs --watch` tells
the two apart, and for a replaced job exits 3 and names the run to watch
instead.

A red Mac run on main: the fault is in one of the commits since the last Mac run
that passed, which may be several merges, and main has it. Read the step first; a
failed setup step is the runner's. In R CMD check, compare with the Linux and
Windows checks of the same commit. In the compares, see which scenarios are named:
if a merge since the last pass recorded their baseline again, that file is the first
suspect; if none did, the draws moved in a way the Linux compare cannot see. Bisect
on an arm64 Mac with the reference build and `EQUIVALENCE_SCENARIOS`. Then fix or
revert before the next engine change lands: until then nothing else on main has its
bits checked.

So a docs-only pull request or push (the TODO pointer file counts as docs)
fires doc-freshness alone; run the freshness guard locally and that is the
whole gate for a records push. Any `.github/` touch fires the workflows that
do not ignore it. equivalence runs on main after a push that
touches `src/**`, `R/**`, `inst/include/**`,
`configure`, `configure.ac`, `tools/m4/**`, `benchmarks/R/equivalence.R`, an
`equivalence-*.rds` baseline, the MANIFEST, `.github/compare-draws.sh` or its own
file, and weekly; it waits in a line and may be replaced as a Mac job is, and a
red run is read as one of theirs, but bisected on x86-64 Linux with the default
build, which is what it tests, not on a Mac with the reference build. valgrind also runs its short list on a pull request to main
whose diff touches `R/**`, `src/**`, `inst/**`, `DESCRIPTION`, `NAMESPACE`,
`configure`, `configure.ac`, `tools/m4/**`, its file, its scripts or its
list (a concurrency group per pull request); there it takes the short list without
first running the job that chooses a mode. Its scheduled runs skip when none of
those changed on main since the last scheduled run of the same mode that
succeeded, except the first Saturday of a month. rchk also runs on a pull
request to main whose diff touches `src/**`, `inst/include/**`, `configure`,
`configure.ac`, `tools/m4/**` or its file (a concurrency group per pull
request). revdep-smoke, sbc and exact-gates-weekly are schedule and dispatch
only, and valgrind and rchk have besides those only their pull
request: no push to main starts any of the five. A change to one of the first
three is tried by a dispatch on its branch before it lands.
exact-gates-weekly also runs the test files with an
at_home() block with it on, which no other workflow does. GitHub
binds only `schedule` to the default branch, which is
main; a dispatch runs from any branch the file is on
(`gh workflow run sbc.yaml --ref <branch>`).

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
