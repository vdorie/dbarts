# ci-by-pull-requests: landings run their CI through pull requests, merged by a script

Status: LANDED 2026-12-15, planned 2026-12-12; S1a LANDED 2026-12-12 on dbarts main, commits d2c62ef70 to a81a4a3c3 (dec-A554); S2 (land-pr.mjs) and S3 (the rule texts) LANDED 2026-12-13 (dec-A562); S1b (valgrind on pull requests) LANDED 2026-12-13 (dec-A565; commits 7528ae3f8 to abb810556); S4 (the first live landings, dbarts pull requests 93 to 95) done 2026-12-15 (dec-A568); S5 (stan4bart, pull request 23, main f3ca2d2b6) LANDED 2026-12-15 (dec-A569); S6 (bartCause, pull request 26, main 944e3dc) LANDED 2026-12-15 (dec-A570); every slice has landed

agent: one sonnet builder per slice; S2 (the merge script) and S3 (the rules) take one independent
reviewer each before the rules go live (the board item's harness check); S6 (bartCause) none beyond CI.
rng: NEUTRAL. No package code changes in dbarts; bartCause's lint pass changes no result.
window: S1a, S2 and S3 go live together; S1b after the valgrind decision; S5 and S6 after S3.
budget: S1a ~90 lines of workflow YAML and comments; S1b ~25; S2 ~330 lines of node plus ~300 of tests;
S3 ~120 lines of rule text; S5 ~30 (built at ~170 with the bitwise-draws job); S6 ~200 lines of new files, one mechanical reformat (6,829 lines rewritten) and about 55 lint fixes.

## Goal

Every landing opens a pull request from its branch; the pull request's own triggers and path filters start
the workflows its diff owes, and nobody dispatches them by hand. One script decides whether the pull request
may land: every owed check exists, ran on the exact commit that will become main, and passed; it then
fast-forwards main to that commit and pushes. GitHub marks the pull request merged by itself. The
maintainer is never asked to review and receives no notification he does not receive today. Records and
rulings commits stay direct to main (dec-B929).

## Context

- dec-B929 (the rule), dec-B905 (valgrind: targeted nightly, full weekly and on memory-handling landings),
  dec-B769 (engine landings take the per-push workflows on the tip, no x86 leg), dec-B838 (GitHub requires
  no checks on main; force-push and deletion refused, administrators included: checked today, `enforce_admins`
  on, `allow_force_pushes` off), dec-B835 and dec-B844 (deletion; merged remote branches deleted without
  asking).
- docs/plans/README.md, Process by risk, Landing (step 3), CI; .claude/orchestration/ruleset.md, Worktrees,
  libraries and landing, and Git, pushes and deletion; scratch/ci-wait.sh.
- The model, alcove (/Users/vdorie/Repositories/mdi/alcove, read only): its required checks run on every
  pull request and decide inside a first `scope` job (`.github/actions/path-scope`), with an `if: always()`
  terminal job that passes on a skip, because "a filtered-out run never reports, and the required check
  waits on it forever". Its ruleset adds two lessons that carry here: `gh pr checks --watch` sees only the
  checks registered when it started, so green is read fresh after the wait; and "a rerun of a pull_request
  run keeps the run's original merge commit". Alcove's maintainer merges by GitHub's button; ours will not.
- GitHub, checked: a path filter on `pull_request` reads the whole pull request's diff against its base
  (three-dot), not the last push; "If a workflow is skipped due to path filtering ... checks associated with
  that workflow will remain in a "Pending" state"
  ([workflow syntax](https://docs.github.com/en/actions/reference/workflows-and-actions/workflow-syntax)).
  "A pull request can be marked as merged if its head branch commits become reachable from the base branch
  outside that pull request ... pushed directly to the default branch"
  ([Pull request merges, Indirect merges](https://docs.github.com/en/pull-requests/reference/pull-request-merges)).
  YAML anchors work in workflow files since 2025-09-18
  ([changelog](https://github.blog/changelog/2025-09-18-actions-yaml-anchors-and-non-public-workflow-templates/)).
- The repository is public (free standard runners); merging, rebasing and squashing by button are all
  enabled and stay unused; no CODEOWNERS file, no dependabot, no workflow writes to pull requests.
- Landings 2026-12-02 to 2026-12-12, read from the dispatched branch tips in git: 22, of which 16 changed
  src/ and 13 changed the bridge files (src/R_interface*, src/C_interface.cpp).

## The facts given, checked on main 3e06c90e8

All held. check-standard, cpp-tests, doc-freshness, exact-gates, lint, pkgdown and sanitizers have
`pull_request: branches: [main]`; only sanitizers carries path filters there, so today a docs-only pull
request would start every heavy workflow. equivalence and valgrind have no pull_request trigger. origin is
`git@github.com:vdorie/dbarts.git`. stan4bart has four workflow files, of which rhub.yaml is dispatch only.
One new fact: scratch/ci-wait.sh reruns a run whose jobs have no failed step, and a job that hits its
`timeout-minutes` leaves its step "cancelled", not "failed" (valgrind run 48674755011, shard 3), so ci-wait
reruns timeouts up to five times. The merge script must not.

## 1. Workflows on a pull request

Minutes are read from `gh run list` and the jobs API, last 20 completed runs per workflow (push to main and
branch dispatches), 2026-12-08 to 2026-12-12. Wall is creation to completion, queue included; runner-minutes
sum the jobs.

| workflow | PR trigger today | PR filter after this plan | wall, min (typical, range) | runner-min | which diffs need it (Process by risk) |
|---|---|---|---|---|---|
| doc-freshness | yes, none | none (by design) | 1-2 (queue outliers to 28) | 1-2 | every diff |
| lint | yes, none | ignore docs/**, TODO, **.md, benchmarks/baselines/** | 7 (5-27) | 7-8 | every code, test or workflow diff |
| check-standard | yes, none | ignore docs/**, TODO, **.md, benchmarks/** | 17 (14-42) | 72-89 | R-only fix, R surface, engine |
| pkgdown | yes, none | ignore docs/**, TODO, benchmarks/** | 4 (3-24) | 3-4 | help, README, vignettes (catches a broken reference index) |
| sanitizers | yes, as push | unchanged: docs/**, TODO, **.md, benchmarks/**, inst/NEWS.Rd | 23 (17-32) | 34-40 | R surface, engine |
| cpp-tests | yes, none | ignore docs/**, TODO, **.md, inst/NEWS.Rd, man/** | 41 (28-66) | 55-79 | engine; its reference arm also any R change (snapshot files) |
| exact-gates | yes, none | ignore docs/**, TODO, **.md, benchmarks/baselines/MANIFEST, inst/NEWS.Rd | 31 (23-59) | 58-71 | engine, prior, default; R changes reach it |
| equivalence | no | paths: src/**, R/**, inst/include/**, configure, configure.ac, tools/m4/**, benchmarks/R/equivalence.R, benchmarks/baselines/equivalence-*.rds, its own file | 16 (10-29) | 11-16 | changes draws |
| valgrind | no | paths: src/**, R/**, inst/include/**, inst/tinytest/**, configure, configure.ac, tools/m4/**, .github/valgrind-targeted.txt, its own file; mode per the decision | targeted 15-24; full 102-121 (190 once) | targeted 13-24; full 414-521 | memory handling (the decision) |

Each PR filter copies the workflow's push filter through a YAML anchor (`paths-ignore: &ignored` under
push, `paths-ignore: *ignored` under pull_request), so the two cannot drift; the merge script's reader
resolves the anchor. equivalence keeps its schedule and gains a concurrency group by ref, as the others;
the comment in exact-gates.yaml that statistical gates "stay schedule / workflow_dispatch only" is
corrected for equivalence, whose landing run was already owed by dispatch (Landing step 3) and is now
started by the pull request. sbc, revdep-smoke and exact-gates-weekly stay off pull requests: no tier
owes them at landing. rchk, which runs in 4 to 5 minutes, later joined the pull-request list for a diff that touches src/, inst/include/ or the configure inputs.

The wait a landing sees is the slowest owed workflow: about 30 to 60 minutes (cpp-tests, exact-gates) for
any R or engine diff, 2 minutes for a docs-only diff, and 105 to 120 minutes wherever the full valgrind run
is owed. An R-only fix now waits for cpp-tests and exact-gates as well as check-standard, because its
filters start them and a red among them is real; the tier's review stays as it is.

After the fast-forward, main's push triggers run every per-push workflow again on the same commit. That is
kept: main's status reads true on its own, pkgdown deploys from it, and the runners cost nothing on a public
repository. The cost is doubled runner load per landing, including two macOS jobs.

### Is a required set needed?

No. Decided from how each design fails, the rule being that a workflow that never started must not read as
green.

- Required status checks in branch protection, with alcove's always-start scope jobs: GitHub would then
  refuse the merge button on a missing check, but nobody presses it; the merge is a push of main, and a
  required check on main would refuse every records commit pushed direct (dec-B838 ruled against exactly
  that). It would also add a scope job and a terminal job to seven workflows.
- The merge script computes the owed set from the same PR filters, read from the workflow files at the head
  commit, applied to the head's diff against main (renames counted on both names). A workflow the filters
  owe that has no run on the head is reported "never started" and refuses. A workflow the script does not
  owe but GitHub started must also be green, so a reader that disagrees with GitHub fails closed in both
  directions: owed but not started refuses; started but not owed is still checked. The one open failure
  needs both a reader bug that drops a workflow and a GitHub fault that fails to start it; the reader's tests
  run against every workflow file in the tree and GitHub's documented pattern cases.

So: no branch protection change, no always-start jobs.

## 2. The merge script

`.claude/scripts/land-pr.mjs`, node, no dependencies beyond git, gh and Rscript (for YAML). It replaces
scratch/ci-wait.sh for landings and for watching main.

Where: .claude/scripts beside the board and ledger scripts: it is the orchestrator's tool, uses his gh login
and ssh key, and binds no agent; the harness history (`.claude/history/snapshot.sh`) versions it. The
alternative, tracked tools/, ships in the tarball (`.Rbuildignore` drops only `tools/*.R`) and offers
nothing CI would run.

Inputs: `--repo <dir> --pr <n> --sha <full sha>`; `--wait` (poll every 3 minutes until every owed check is
complete, then decide); `--dry-run` (decide and print, push nothing); `--carry-from <sha>` (section 3);
`--runner-fault <run id>:<reason>` (section 3); `--watch <sha>` (watch a commit on main, no merge).

Checks, in order; any failure refuses and pushes nothing:

1. `git fetch origin`. The pull request is open, its base is main, its head is in this repository, and its
   head sha equals `--sha` and the local branch tip (no unpushed commits, no stale view).
2. `git merge-base --is-ancestor origin/main <sha>`. This is what makes the runs exact: a pull_request run
   tests GitHub's merge of the base, as it stood when the run started, into the head. Main only moves forward,
   so that base is an ancestor of today's main, which is an ancestor of the head; merging an ancestor changes
   nothing, so the tree every run tested is the head's tree, the tree main will hold.
3. The diff: `git diff --name-only --no-renames origin/main <sha>`.
4. The owed set: each `.github/workflows/*.yaml` at the head with a `pull_request` trigger whose branches
   include main and whose `paths` or `paths-ignore` (with `!` negation) pass at least one file of the diff.
   Patterns follow GitHub's filter syntax (`*` stops at `/`, `**` does not). The YAML is read through
   `Rscript -e` with yaml::read_yaml, whose YAML 1.1 reading turns the key `on` into `TRUE`: the reader
   takes either name. A trigger shape it cannot read refuses, naming the file.
5. The runs: `gh api repos/<o>/<r>/actions/runs?head_sha=<sha>`, events pull_request and workflow_dispatch,
   the newest run per workflow file. Each owed workflow:
   - no run: "never started" (dispatch it on the branch; the dispatched run on the same head counts);
   - queued or in progress: wait (`--wait`) or refuse;
   - success: passes;
   - a job that never got a runner (no step started): rerun with `gh run rerun <id> --failed`, at most five
     times, then refuse;
   - a step cancelled at its job's `timeout-minutes`: refuse, naming the step, its minutes and the limit;
   - a failed step: refuse, naming the job, the step, the run URL and
     `gh run view --job <id> --log-failed`, unless a later attempt of that run succeeded and
     `--runner-fault <id>:<reason>` names it.
   Every run that started on the head and is not owed must be green too.
6. The push: `git -C <repo> push origin <sha>:refs/heads/main`, plain (GitHub refuses a non-fast-forward;
   no force), its exit status read directly, never through a pipe. Then the main checkout, when it is on
   main and clean, `git merge --ff-only origin/main`.
7. After: `gh pr view <n> --json state` until MERGED (up to a minute); if GitHub has not marked it, the
   script says so and leaves it open for the orchestrator. It prints main's new sha and starts nothing.

On refusal it prints one line per owed workflow (`passed`, `running`, `never started`, `failed: <job> /
<step> <url>`, `timed out: <step> <min> of <limit>`), the files that made each owed, and, when main moved,
the commits main gained with their files and whether `--carry-from` would apply. Exit codes: 0 landed,
1 refused, 2 usage or environment (no ssh identity: `ssh-add -l` is checked before the push, and the script
says to ask the maintainer to run `! ssh-add`).

Tests: `.claude/scripts/land-pr.test.mjs`, node:test, run beside scripts.test.mjs. A temporary git
repository with a bare origin (real git for ancestry, the diff, the ff push and the refused non-ff push), and
a fake gh on PATH that answers from fixtures (runs, jobs, pull request state). Cases: green lands; each
refusal above; a workflow GitHub started but the reader did not owe, red, refuses; a dispatched run counts;
a timeout is not rerun; a no-runner job is rerun and counted; the anchor and the `on`/`TRUE` key; every
workflow file in this tree parses and its filters resolve (a test over the real tree). Mutants the reviewer
runs: drop step 2, drop the not-owed check, treat "cancelled" as "no runner"; each must turn a test red.

How the pull request closes: GitHub's indirect merge, quoted in Context. A fast-forward of main to the head
makes every head commit reachable from main, so the pull request reads "merged" with no button. Step 7 checks
it on the first live landing (S4).

## 3. The cases

- A fix round: new commits pushed to the branch start the owed workflows again on the new head; the
  concurrency group of a pull request is its merge ref, so the superseded runs cancel. The script reads only
  the head.
- A feature in stacked slices merges once (Landing), so it has one pull request, opened at its first push
  for landing. A feature stacked on another feature in review: push it and open its pull request only once
  its predecessor's tip is final. Its pull request shows both until the predecessor lands; if the predecessor
  lands unchanged, the stacked head still descends from main and its runs stand as they are. If the
  predecessor landed changed, `git rebase --onto` gives a new head: push it as `<branch>-r<k>`, open a new
  pull request, close the old one with a comment naming the new.
- main moved by a records commit only. The rule: a check keeps its result from the old head H for the
  rebased head H' when its pull-request filter ignores every file that differs between H and H'. A records
  commit touches docs/ (and TODO), which every workflow but doc-freshness (and pkgdown, for a top-level .md)
  ignores, so all heavy results carry and only doc-freshness reruns. This is the reasoning GitHub already
  applies to a docs-only push to main. In practice: `git rebase origin/main` locally; push H' as
  `<branch>-r<k>` (a new branch, not a force-push); `land-pr.mjs --pr <n> --sha <H'> --carry-from <H>`,
  which requires the pull request's head to be H, computes the files differing between H and H', carries
  what may carry, dispatches the rest on `<branch>-r<k>` and waits for them, pushes main to H', and closes
  the pull request with "Landed as <H'>, rebased onto records commits; carried: ...; rerun: ...". H is not
  reachable from main, so GitHub will not mark it merged; it closes unmerged with that comment. The
  alternative, rebasing and rerunning everything, costs a full round (30 to 120 minutes) on each records
  commit that lands while a pull request waits, and a force-push.
- main moved by another landing: code differs, nothing carries; rebase, push as `<branch>-r<k>`, new pull
  request, full run. That is the correct cost: the tree changed.
- A force-push: none of the above needs one. The ruleset's ask stays as it is. The alternative, a standing
  grant of `--force-with-lease` on the orchestrator's own pull-request branches, keeps one pull request per
  feature through a rebase; its cost is a wider permission and a full rerun each time, since a pushed head
  reruns every check the whole diff owes.
- A red check known to be a runner fault: the script reruns only jobs that never got a runner. A failed step
  is read first. A fault outside the package (the runner lost, a download that failed after the workflows'
  own retry) is rerun by hand, and the land passes `--runner-fault <run id>:<reason>`, which the landing note
  records. A red in a test step that goes green on rerun is the runner-hardware class: CI, "Reading a red
  run", already says the fix is host-independent code, never a retry; `--runner-fault` is not for it.
- A timeout: never rerun by the script; the step timings decide (the ruleset's existing bullet).

## 4. stan4bart and bartCause

stan4bart's three CI workflows already trigger on `pull_request` to main or master: check-standard (no PR
filter; wall 6 to 15 minutes), gates (exactness on pull requests, the posterior leg nightly and by dispatch
only; 4 to 13), sanitizers (filtered as on push; 6 to 13). rhub.yaml is dispatch only and stays so. Changes:
check-standard gains the push filter on pull_request by anchor; each concurrency group becomes per-sha on
main, as dbarts' (today `${{ github.ref }}` lets a push to main cancel the previous commit's run). Its CI
installs dbarts from main, so a stan4bart change that needs a dbarts change lands after it (lockstep, as
today). The merge script runs unchanged with `--repo` pointing at the stan4bart checkout.

A fourth workflow, bitwise-draws.yaml, runs on pull requests to main. On one runner it installs stan4bart at the
pull request's base and at its head against one dbarts reference build, runs the seeded-drift fits of
test-reproducibility.R on both (the fits live in inst/common/reproducibilityFits.R, which the test and the job
share), and fails when any draw differs in any bit. This carries the bitwise check that the snapshot, pinned to
1e-12, does not carry. A pull request that means to move draws carries the label draws-move; the job is then
skipped, which the merge script reads as passing, and the snapshot is regenerated in the same pull request.
Estimated runner time 6 to 8 minutes (a dbarts source build about 3 minutes, two stan4bart installs about 1, the
fits seconds).

bartCause had no CI (one dispatch-only rhub.yaml) until S6. S6 added check-standard.yaml (the r-lib example: macOS,
Windows and Ubuntu release, Ubuntu devel and oldrel-1; dbarts installed from main first, as stan4bart does;
stan4bart, a suggested package, installed from main on one Ubuntu leg only, since its build takes tens of
minutes) and lint.yaml (lintr and air), both on pull_request to main and push to main, with .lintr and
air.toml copied from dbarts less dbarts' own exclusions. Findings on bartCause main 4dc4db5 today, run on a
git archive copy under scratch/cipr-plan/ (outputs beside it: air-default.txt, lintr-*.txt):

- air format --check: 64 of 65 R files would change; formatting rewrites 6,829 of their 17,213 lines into
  19,879, the files growing to 31,225 lines (mostly long calls broken one argument per line). One mechanical
  commit, listed in a new `.git-blame-ignore-revs`.
- lintr with dbarts' .lintr, after that reformat, with bartCause main installed: 114 findings. 97
  object_usage (unused locals and names the tests define in helpers: 38 in R/, 33 in tests/, 26 in
  inst/common), 12 bare expect_error or expect_warning with no pattern, 3 quotes, 1 brace, 1 vector logic.
  dbarts' .lintr exempts its sourced test helpers from object_usage; the same exemption for tests/testthat
  and inst/common leaves 55 (38 in R/, mostly locals assigned and never used, plus the 17 others). With
  lintr's defaults and no configuration, before the reformat: 8,031 (line length 2,967, object names 2,656,
  trailing whitespace 1,031, the rest under 340 each); dbarts' configuration drops the layout linters air
  owns and admits the package's dotted and camel-case names.

S6 as built (bartCause pull request 26, main 944e3dc; dec-A570). It differs from the text above in four places.

- Dependencies, per leg. bartCause's Suggests names stan4bart (>= 0.0-14), which CRAN does not carry, so a solve
  of every dependency fails. The four legs without stan4bart solve the hard dependencies only
  (`dependencies: "hard"`), name testthat, lme4, rpart, tmle and rcmdcheck as extra packages, and set
  `_R_CHECK_FORCE_SUGGESTS_` false. The Ubuntu release leg installs stan4bart from its main branch after dbarts
  and before the solve, then solves every dependency, the installed stan4bart meeting the requirement. lint.yaml
  solves the hard dependencies plus lintr. Each workflow's reinstall check guards dbarts only.
- Skips. Six test files that fit through stan4bart skip where it is not installed (test-03, 18, 33, 36, 37 and 44;
  the last two split so the parts that need no stan4bart still run), 87 skips against the 79 the legs showed.
  test-06's exact TMLE pin runs on arm64 macOS only, where it was recorded: tmle's targeting step reads random
  numbers, and the same fit gives other values on x86_64 Linux and Windows. test-40's new-group check compares
  draws that have a treatment effect and checks every draw's mu.obs.
- NAMESPACE. The check's note on undefined globals was cleared by importing `.hasSlot` from methods and
  `formula`, `model.response` and `terms` from stats.
- Lint pass. About 18 locals that `with()` or `eval()` read by name keep a `# nolint next:` line with the reason,
  not a deletion; bayesOptimize's two `within()` blocks became plain locals.

## 5. The rules that change

Ruleset, Git, pushes and deletion, first paragraph.
Old: "The push rule (VD, 2026-11-29; untracked files dec-B835) keeps main usable for anyone installing from
GitHub and keeps active work off it. No pull requests are required. No hook enforces it by parsing commands
(VD, 2026-11-28): you hold it yourself."
New: "The push rule (VD, 2026-11-29; untracked files dec-B835; pull requests dec-B929) keeps main usable for
anyone installing from GitHub and keeps active work off it. Each landing goes through a pull request, whose
triggers run its CI; you land it with `.claude/scripts/land-pr.mjs`, which fast-forwards main to the head and
pushes only when every check the diff owes passed on that head. Records and rulings commits go to main
directly. Never request the maintainer's review, assign or mention him on a pull request, or use GitHub's
merge buttons. No hook enforces it by parsing commands (VD, 2026-11-28): you hold it yourself."

Same section, first bullet.
Old: "At your discretion: push your own feature branches; fast-forward main with reviewed, passing work and
push it. A records commit (ledger entries, rulings files, plan Status lines) counts as such work (read from
VD, 2026-11-29)."
New: "At your discretion: push your own feature branches and open their pull requests
(`gh pr create --base main --head <branch> --title <slug> --body <plan path>`, no reviewer, assignee or
mention); land reviewed work with the merge script; push a records commit (ledger entries, rulings files,
plan Status lines) to main directly (read from VD, 2026-11-29)."

Worktrees, libraries and landing, the rebase bullet.
Old: "Rebase a branch onto main right before its first push: records commits land on main meanwhile, and main
only fast-forwards. Pushing a branch rebased after its push needs a force-push, which asks VD; Landing step
3's rebase before the fast-forward does not, because you push main, not the branch."
New: "Rebase a branch onto main right before its first push. When main moves while its pull request waits,
rebase locally and push the result as a new branch `<branch>-r<k>`, never over the old one (a force-push
asks VD): after records commits only, land with `--carry-from <old head>` (Landing step 3); after code, open a
new pull request and close the old one naming it."

Same section, the dispatch bullet.
Old: "Right after pushing a feature branch, dispatch the workflows its tier names (`gh workflow run <w> --ref
<branch>`; push filters name only main, so a branch push starts nothing)."
New: "Right after the first push of a feature branch for landing, open its pull request; its triggers start
the workflows its diff owes. Dispatch by hand only a workflow the merge script reports never started, on the
branch (`gh workflow run <w> --ref <branch>`); the script counts that run."

Same section, the ci-wait bullet.
Old: "After every push (and dispatch), start `scratch/ci-wait.sh <repo-dir> <full sha>` with
run_in_background (take the sha from `git rev-parse`); bartCause has no push CI. It reruns a run that ended
with no failed step up to five times, and exits 3 after about ten minutes with no runs: dispatch what is
missing and start it again."
New: "Then start `node .claude/scripts/land-pr.mjs --repo <dir> --pr <n> --sha <full sha> --wait` with
run_in_background (the sha from `git rev-parse`). It reruns a job no runner picked up, at most five times,
and lands the pull request or refuses, saying why; a refusal is read, never retried as is. After a land or a
records push, watch main with `--watch <full sha>`."

Choosing and delegating work, the landing bullet.
Old: "...you push, dispatch CI and fast-forward main; ..."
New: "...you push the branch, open its pull request and land it with the merge script; ..."

Capacity, the count bullet: "a ci-wait shell does not" becomes "a merge-script wait does not";
.claude/commands/wind-down.md: "ci-wait shells" becomes "merge-script waits". Agent rules
(.claude/scripts/agents-src/rules.md): "Do NOT push." becomes "Do NOT push or open a pull request."

docs/plans/README.md, Process by risk, engine tier.
Old: "No x86 leg: the landing takes the per-push workflows on the branch tip (Landing, step 3)."
New: "No x86 leg: the landing takes its pull request's workflows (Landing, step 3)."

Landing, step 3.
Old: the whole step, from "Records commit on the branch" to "a rebase renames them."
New: "Records commit on the branch (a fast-forward keeps its hashes), then push the branch and open its pull
request into main. The pull request's triggers and path filters start every workflow its diff owes; nothing
is dispatched by hand. [The valgrind sentence, by the decision.] There is no x86 leg: the x86 bench box is
for timings, new SIMD kernels, and statistical readings that must be taken on x86, not for landing gates
(dec-B769). Land with `.claude/scripts/land-pr.mjs`: it fast-forwards main to the head and pushes main only
when main is an ancestor of the head and every owed check passed on that head; GitHub then marks the pull
request merged. If main moved by records commits only, rebase, push the result as a new branch and land with
`--carry-from <old head>`: a check whose filter ignores every file that differs keeps its result, the rest
rerun. If main moved by code, the rebased branch takes a new pull request and a full run. Records cite only
hashes that end up ancestors of `origin/main` (`git merge-base --is-ancestor`); a rebase renames them."

Landing, step 5.
Old: "Watch CI on main to green (below), then ask the maintainer before deleting the merged branch on origin."
New: "Watch CI on main to green (below), then delete the merged branch, and any `-r<k>` branch, on origin
(dec-B844, checked by `git cherry`)." (The old wording predates dec-B844.)

CI, first line.
Old: "Per-push workflows and what they ignore (read the yaml for the current lists; this is the shape):"
New: "Workflows on a push to main and on a pull request into main, and what they ignore (each lists one set
for both, by YAML anchor; read the yaml for the current lists; this is the shape):"

CI, the closing paragraph on what fires.
Old: from "So a docs-only push" to "(`gh workflow run sbc.yaml --ref <branch>`)."
New: "So a docs-only pull request or push fires doc-freshness alone; run the freshness guard locally and that
is the whole gate for a records push. Any `.github/` touch fires the workflows that do not ignore it.
equivalence also runs on a pull request that touches a path that can move a draw (src/, R/, inst/include/,
the configure inputs, its harness and baseline); valgrind on a pull request that touches package code or
tests, in the mode the decision sets; rchk on one that touches src/, inst/include/ or the configure inputs.
revdep-smoke, sbc and exact-gates-weekly are schedule and dispatch only, and each also runs on a push to main touching its own file. GitHub binds only `schedule` to
the default branch, which is main; a dispatch runs from any branch the file is on
(`gh workflow run sbc.yaml --ref <branch>`)."

CI, Reading a red run: add after the first sentence: "A job that hits its limit leaves its step cancelled,
not failed; it is a timeout, never rerun to green."

CLAUDE.local.md: no line changes. Its push line already defers to the ruleset's push rule, and "merge into
main only when a feature is complete and green" holds as written.

Notifications. The pull requests are opened, pushed, commented on and closed under the maintainer's own
account. GitHub sends a person email about his own pull request activity only when "Your own updates, such
as when you open, comment on, or close an issue or pull request" is turned on in his email notification
settings ([Configuring notifications](https://docs.github.com/en/account-and-profile/managing-subscriptions-and-notifications-on-github/setting-up-notifications/configuring-notifications)).
No review is requested: no CODEOWNERS file, `gh pr create` names no reviewer, and no workflow comments on
pull requests. Workflow runs notify the user who triggered them, optionally only on failure
([Notifications for workflow runs](https://docs.github.com/en/actions/concepts/workflows-and-actions/notifications-for-workflow-runs)),
which is the maintainer's account today for every dispatch and push; pull request runs replace the
dispatches, so the count of run notifications does not change. S4 checks it: after the first live pull
request, `gh api 'notifications?all=true'` must show no thread for it.

## 6. Slices

- S1a (workflows, gate-only tier: one sonnet review). dbarts: the PR filters by anchor on check-standard,
  cpp-tests, exact-gates, lint and pkgdown (sanitizers moved to an anchor); equivalence's pull_request
  trigger by paths and a concurrency group; the exact-gates.yaml comment. ~90 lines.
- S1b (after the valgrind decision, same tier). valgrind's pull_request trigger by paths, its plan job
  choosing the mode for a pull request; a concurrency group. ~25 lines.
- S2 (harness, one opus review with the mutants above). land-pr.mjs and its tests. ~330 + ~300 lines.
- S3 (rules, docs tier, plus an independent reviewer reading the new rules against dec-B929, dec-B905,
  dec-B838 and dec-B844 before they go live). The ruleset, docs/plans/README.md, wind-down.md, the agents'
  rules.md (regenerate with build-agents.mjs). ~120 lines. ci-wait.sh is left in scratch, unused.
- S4 (the first live landing, no code). The next ready landing goes through a pull request with S1a to S3 in
  force; the orchestrator confirms the merged state, the main checkout's fast-forward, and the notifications
  check; any surprise goes to a fix of S2 or S3.
- S5 (stan4bart, gate-only tier). The anchor on check-standard, per-sha concurrency on main, and the
  bitwise-draws job with its shared fits file. ~170 lines.
- S6 (bartCause, small-fix tier: no review agent, CI the gate). .lintr, air.toml, lint.yaml,
  check-standard.yaml (~200 lines); the air reformat as its own commit with `.git-blame-ignore-revs`; the 55
  lintr findings left by the test-helper exemption fixed (about 40 lines in R/); the tests pass before and
  after. It lands through its own first pull request, the script run with `--repo` on the bartCause checkout.
  The merge script refused the pull request twice before it landed on the third run (dec-A570); the dependency handling and tests are as built above.

## Decision (the maintainer's, before S1b)

How valgrind runs on a pull request. Drafted in scratch/cipr-plan/message.md. Recommendation: the 34-file
short run on every pull request that changes package code or tests, the full suite on Saturdays, and a slice
that adds a new allocation or error path in the bridge adds a test file reaching it to the list in the same
pull request. What would flip it: a leak that Saturday's full run finds and that the short run missed at the
landing that brought it; then the full run on pull requests that change the bridge files.

## Constraints

- No branch protection change; no required checks; GitHub's merge buttons unused; no force-push.
- Records and rulings commits direct to main, unchanged. A branch naming a baseline after its own commit
  still holds main's records while it waits (the ruleset's bullet): its rebase renames pinned files, so
  nothing would carry.
- Out of scope: required reviews, a pull request template, labels beyond one, auto-merge, skipping main's push
  runs for commits already green on a pull request. The one label in use is stan4bart's draws-move: a pull
  request cannot say in a file that it means to move draws, and the label shows on the pull request and in the
  event the job reads.

## Verification

- S1a, S1b: `actionlint` if available, else GitHub's own parse: a draft pull request with a docs-only change
  starts doc-freshness alone; one touching R/ starts every workflow in the table but none of the schedule-only
  ones (read with `gh run list --commit <full sha>`). Then close it unmerged and delete its branch.
- S2: `node --test .claude/scripts/land-pr.test.mjs` green; the three mutants each turn it red;
  `--dry-run` against the S1a pull request prints the owed set that `gh run list` shows started.
- S3: the reviewer's report; `node .claude/scripts/build-agents.mjs` regenerates the agents; doc-freshness.
- S4: the pull request reads MERGED, `git merge-base --is-ancestor <head> origin/main`, main's push runs green,
  and `gh api 'notifications?all=true'` shows no thread for it.
- S5, S6: their first pull requests land through the script; bartCause's lint.yaml green after the fixes.
