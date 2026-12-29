# bartcore: the merge review

The case for merging bartcore into main is sections 1 to 6; Appendix A is
a reading order for the code. Differences are stated against dbarts
0.9-34, the release on main. Work scheduled between the merge and the
1.0-0 release is in section 6.

## 1. What the merge replaces

The sampling engine. 0.9-34's engine is deleted, with the C++ headers
other packages compiled against. In its place is a new C++20 engine and one
shipped header, `inst/include/dbarts/dbarts.h`, a C interface.

The R entry points. `bart` becomes the formula-first function that 0.9-34
called `bart2`, with its defaults. The BayesTree-style function with
0.9-34's argument names and defaults moves to `bartBT`. `bart2` stays as
an alias of `bart`, removed in 1.1-0 if no CRAN package still calls it.
`rbart_vi` stays for this release, deprecated and warning once per session;
grouped random effects are stan4bart's, and `rbart_vi` is removed in 1.1-0.

What the new engine adds, none of which 0.9-34 could fit: Student-t,
logistic, ordinal, multinomial, negative binomial, log-normal accelerated
failure time, discrete-time hazard and hurdle responses; a variance forest
for heteroscedastic residuals; a multi-forest family of which Bayesian
causal forests are the two-forest case; monotone and interaction
constraints; linear and Gaussian-process leaves; the DART prior; sparse
predictors; missing predictors modeled rather than dropped; and per-draw
callbacks. The BCF fitting function itself, `bcf()`, lives in bartCause;
dbarts carries the engine it runs on.

The engine implements six likelihoods: gaussian, probit, logistic, aft,
ordinal and nbinom ([`ResponseFamily`](../../src/bartcore/model.hpp)). The
other models named above - Student-t, multinomial, hazard, hurdle, BCF,
heteroscedastic - are built from those six. `docs/design/feature-matrix.md`,
the table of what each model supports, has twelve rows, one per model a user
can pick.

## 2. Breaking changes for R users

The UPGRADING and USER-VISIBLE CHANGES blocks at the head of `inst/NEWS.Rd`'s
1.0-0 section are the complete list. These are the breaks most likely to bite
a 0.9-34 script, most likely first.

1. **Every fit gives different draws.** The engine draws a different random
   stream, the tree change move now satisfies detailed balance, the initial
   forest is drawn without empty leaves, the chi hyperprior on `k` samples
   the degrees of freedom asked for, and the default tree-move mixture drops
   swap from 0.1 to 0, giving its mass to birth/death (0.6, 0, 0.4 for
   birth/death, swap, change); `bartBT` keeps BayesTree's 0.5, 0.1, 0.4. A
   seeded script does not reproduce its 0.9-34 numbers. R's own random
   numbers change as well: an unseeded fit draws its chains' seeds from R's
   generator once, when it is created, and uses its own generators after
   that; a fit given `seed` leaves R's generator untouched. Where the two
   releases fit the same model with the same priors, the posteriors agree
   (section 4).
2. **The name `bart` now means a different function.** `bart` is the
   formula-first function 0.9-34 called `bart2`, so a 0.9-34 `bart` script
   runs under new defaults: 75 trees rather than 200, four chains of 500
   kept draws after 500 burn-in rather than one chain of 1000 after 100, the
   chains merged, and the factor, missing-value and binary-prior rules
   below. `yhat.train` comes back with 2000 rows where it had 1000. The
   arguments themselves still land where they were meant; what the user is
   told depends on how the call is written. A call that names a
   BayesTree-style argument (`x.train`, `ntree`, `ndpost`, `nskip`,
   `keeptrees` and the rest) is recognized and forwarded whole to `bartBT`,
   with a once-per-session warning; `bartBT` keeps 0.9-34's 31 arguments
   and their defaults, the tree-move mixture included.
   A call that names none, such as `bart(x.train, y.train, x.test)`, reads
   the same under both versions, so nothing can forward it: it runs under
   the new defaults, and the first such call in a session prints an
   informational message naming the change and `bartBT` (a call from
   another package's code does not). A fourth positional argument is
   refused, since 0.9-34 read it as `sigest` and `bart` would read it as
   `subset`. The forwarding, the message, the refusal and the package
   startup message are removed in 1.1-0.
3. **The binary leaf-scale prior moves.** For a binary response `k` is
   sampled under `chi(1.5, 2)`, a proper prior, where 0.9-34's `bart2` used
   the improper `chi(1.25, Inf)` and its `bart` fixed `k = 2`. `chi()`'s
   defaults move from `(1.25, Inf)` to `(1.5, 2)`, and with the corrected
   degrees of freedom even an explicit `chi(1.25, Inf)` is a different prior.
   `k = chi(1.5, Inf)` restores `bart2`'s old prior. `bartBT`, and a binary
   fit with monotone constraints or several forests, keep `k = 2`. Every
   other probit posterior moves.
4. **`bart2` becomes an alias, and its arguments move.** `bart2` forwards to
   `bart` with a once-per-session warning. `combineChains` now
   defaults to `TRUE`, so `yhat.train` and the other draw arrays come back
   with chains and samples merged. In the merged `sigma` and `k` vectors all
   of chain 1's draws come first, then chain 2's; 0.9-34 alternated chains
   draw by draw. Six arguments move onto objects:
   `sigdf` and `sigquant` to `family = gaussian(sigma = chisq(df, quant))`,
   `power` and `base` to `tree.prior = cgm(power, base)`, `split.probs` to
   `tree.prior = cgm(split.probs = )`, and `proposal.probs` to
   `control = dbartsControl(proposal.probs = )`. The old names still work
   until 1.1-0, with a once-per-session warning. New arguments include
   `family`, `factors`, `na.action`, `tree.prior`, `leaf.prior` and
   `control`. `rngSeed` is spelled `seed`; the old name still works, with a
   once-per-session warning, but a package that passes on only the names
   `dbartsControl` itself accepts drops it and runs unseeded.
5. **Factor predictors enter as one column.** An unordered factor is split
   on subsets of its levels and an ordered factor is split at thresholds
   between its levels, where 0.9-34 expanded both into indicator columns.
   The design, the `varcount` names and the draws all change.
   `factors = "indicators"` restores the expansion on `bart`, `dbarts`,
   `dbartsData` and `xbart`; `bartBT` expands as before.
6. **Rows with missing predictors are kept.** 0.9-34 silently dropped them.
   The default `na.action = na.keepPredictors` drops only rows with a
   missing response and models missing predictors, so the number of rows
   and the length of fitted values grow. `na.action = na.omit` restores the
   old rule, which `bartBT` keeps. A missing value in test data, in a column
   that was complete in training, is now an error by default.
7. **A factor response of three or more levels picks its own family.** Under
   the default `family = "auto"`, `bart` fits an unordered one as
   multinomial and an ordered one as ordinal, and says so in one line.
   `dbarts` also fits the ordered case; otherwise `dbarts`, `xbart` and
   `bartBT` refuse, naming the `bart` family to use. On the matrix
   interface 0.9-34 fit a continuous model to the integer level codes.
8. **Some misplaced arguments are refused.** Arguments that belong to a
   neighboring method - `sample` passed to `predict`; `newdata`, `offset`,
   `weights` or `n.threads` passed to `extract`, `fitted` or `residuals` -
   are refused by name, where 0.9-34 dropped them silently. Other unknown
   names still pass silently, except on `predict`, which warns. A fractional
   count (`n.trees = 2.5`) is refused rather than truncated. A `weights`
   vector of the wrong length is an error rather than recycled. `fitted`'s
   third positional argument is `sample`, as in 0.9-x (restored); `fitted`'s
   `ci.level` is the fourth.
9. **Weights.** A probit fit refuses a weighted likelihood, which 0.9-34 fit
   incorrectly; a 0/1 vector marks rows in or out, and integer counts belong
   on `family = "logistic"`. On a gaussian fit, rows at weight zero no
   longer count toward the residual variance's degrees of freedom; on the
   comparison design in section 4 the posterior mean of `sigma` moves from
   0.29 to 0.72. Such a row also takes no part in the response's scale, which
   the leaf prior is stated against, and has `NA` posterior predictive draws
   where 0.9-34 drew a training row at `sigma`.
10. **Saved objects.** A fit or sampler state saved by 0.9-x is refused by
    name at restore and at `predict`; refit. A saved `dbartsData` keeps its
    old design and fits differently from a fresh one; rebuild it.

Less common: the sampler's `setResponse(y, TRUE)` now sets `updateScale`
(its mutators refresh `$state` under `control@updateState`, as `run` does,
restoring 0.9-x); `run` takes no thread count (either spelling, or a fourth positional argument,
is ignored with a warning; `setControl` sets the count). `xbart` renames
`sigma` to `sigest`, takes a two-element `n.burn`, and no longer carries a
chain across folds, so reported losses rise. `rbart_vi` and its methods
still run, with a once-per-session deprecation warning naming stan4bart (a
binary fit takes 1.0-0's defaults for `k` and the tree moves), and are
removed in 1.1-0. `dbarts`'s `node.prior` is spelled `leaf.prior`, and the
sampler's `sampleNodeParametersFromPrior` is `sampleLeafParametersFromPrior`;
the old names work until 1.1-0 with a once-per-session warning. `extract`, `predict` and `survivalProbabilities`
with `combineChains = FALSE` keep a chain dimension of length 1 on a
one-chain fit. The sampler's `getTrees` reads every forest, and a sampler of
several forests leads its table with a `forest` column (a position); a
single-forest sampler's table has none, as in 0.9-34. `extract(type = "trees")`
carries the same column as a factor of the forests' labels. The sampler's
`$setState` installs a state only where it fits the sampler as it stands and
returns `TRUE`, or `FALSE` with the sampler left as it was (0.9-34 installed
whatever it was given and returned `NULL`), and no longer brings back the cut
points the state was stored on. `$setData` keeps the cut points and response
range of a data object that came from a sampler, and with `$setPredictor`
refuses a column name that is not the sampler's, where 0.9-34 read columns by
position. R 4.2.0 and a C++20 compiler are required.

## 3. Breaking changes for linked packages

A package that compiled against 0.9-34 used `R_C_interface.hpp`: C++ types
(`dbarts::BARTFit` and the rest), creation from `SEXP`s, and `void`
setters. All of it is gone. Instead:

- **One C header, no R types.** `dbarts.h` compiles as plain C and includes
  no R header; a consumer includes `Rinternals.h` (and anything else the old
  header pulled in, such as `Rversion.h`) itself.
- **No creation in C.** The sampler is built in R - `dbarts()`, or
  `methods::new("dbartsSampler", control, model, data)` from a
  `dbartsSpec()` triple - and the handle is `R_ExternalPtrAddr` of the
  object's `$getPointer()`. The handle dies with the R object and changes
  whenever the object re-creates its engine from a stored state, so keep the
  object reachable and re-read the handle after any R-side restore.
  Predictor and test-data updates, weights, active rows, per-forest
  settings, state save and restore, and tree extraction are R methods on
  that object. The C surface is 24 sampler entries plus three version
  queries ([`DBARTS_C_API_LIST`](../../inst/include/dbarts/dbarts.h)). A C
  creation entry is scheduled before 1.0-0 (section 6).
- **Setters copy.** `dbarts_sampler_setResponse` and `_setOffset` copy into
  buffers the sampler owns. Writing through the caller's array afterwards
  has no effect; call the setter again.
- **Five entries say whether the sampler supports the call.**
  `setResponse`, `setOffset`, `setSigma`, `getLatents` and `predict` return
  `int`: 1 means the call did its work, 0 means this kind of sampler cannot
  do it at all and nothing changed - `setSigma` on a probit sampler, say. A
  bad argument still raises. The answer is fixed per sampler, so probe once
  at setup; a caller that ignores a 0 runs on, conditioned on the old
  value. `setResponse` and `setOffset` can also return 2: the swap was made,
  but `updateScale` was asked for and found too little to derive a scale from,
  so the one in force was kept. That answer belongs to the call, so test for
  nonzero rather than for 1.
- **Changed signatures.** `dbarts_sampler_predict` takes a
  `dbarts_predictor_source` struct (`dbarts_dense_predictor_source()` builds
  the dense case) and a per-call thread count. `numTrees` and `printTrees`
  take a forest index, 0 for a single forest. `dbarts_sampler_run` fills a
  caller-owned `dbarts_results` rather than returning a `Results*`.
- **Random numbers and threads.** Each chain has its own generator, seeded
  from R's stream when the sampler is created; a run never touches R's
  stream, so a consumer needs no `GetRNGstate` bracket, and
  `dbarts_setRNGState` is gone. `setNumThreads` replaces the thread start
  and stop entries.
- **Errors.** A refusal raises an R error, which long-jumps through the
  caller's frames; a consumer holding C++ objects across a call wraps it in
  `R_UnwindProtect`. Failures inside the engine unwind as C++ exceptions
  first, so nothing dbarts owns leaks. The new per-draw callback
  ([`dbarts_draw_callback`](../../inst/include/dbarts/dbarts.h)) runs on the
  thread running its chain - a worker thread on a multithreaded run, the
  caller's thread otherwise - and must not allocate R memory. It may raise
  an R error or throw a C++ exception only on the caller's thread; on a
  worker it returns nonzero to stop.
- **Loading and versions.** The consumer's `NAMESPACE` must import from
  dbarts; `Imports:` alone compiles and then fails at load. With
  `DBARTS_USE_STUBS` defined, the first call checks the major and minor
  version. Those read 1.0 and become the contract at the release; after it,
  CI fails an ABI change without a minor bump.

The four packages we maintain that use dbarts. Their full test suites
passed on 2026-09-23 against dbarts as of 2026-09-14. Since then the C header
has gained two entries and a status enum, renamed result fields and
re-baked its hash, and R code has changed, including `run`'s thread count and
the fit object's components; a search of their R code finds none that passes a
thread count to `run` or reads a fit component that changed. stan4bart's
suite, grown to 1651 results, passed against dbarts as of 2026-10-24.
bartCause's has seven failing expectations in five tests - three compare
against results saved from earlier builds, one is a grouped predict and one a
stan4bart predict - the same as before the latest changes.

| consumer, branch | how it uses dbarts | state |
|---|---|---|
| stan4bart, `bartcore` | flat C API through the stubs, sampler built in R | ported, 1651 of 1651 results pass (559 of 559 on 2026-09-23); its CRAN release links the deleted headers, so 0.0-14 ships with dbarts 1.0-0 |
| treatSens, `dbarts-1.0` | flat C API through the stubs; calls `bartBT`; reads two dbarts internals, `parsePriors` and `estimateSigmaFromLinearModel`, through `asNamespace` | ported, 186 of 186; its main branch links the deleted headers; not on CRAN |
| bartCause, `dbarts-1.0` | R functions only | 790 of 790 on 2026-09-23, seven expectations failing since (above); releases from this branch |
| bairrtt, `main` | R functions only | 206 of 206 unchanged; its posteriors move with item 1 of section 2 |

All four are re-run against the final header after the interface work
scheduled in section 6.

## 4. What is checked

| workflow | runs | what a pass shows |
|---|---|---|
| `check-standard` | every push | `R CMD check` clean on macOS, Windows and Linux (R devel, release, previous release and 4.2); on Windows arm64 the NEON kernels agree bitwise with scalar; once a 1.x release tag exists, an ABI change without a minor bump fails |
| `cpp-tests` | every push | the C++ component tests pass on macOS arm64, and the build fails if code that handles response families leaves one out. Then, on the reference build - a configure option that runs every sum in a fixed order - the four seeded snapshot test files and the three equivalence baselines (55 main-corpus, 19 BCF and 11 multinomial scenarios) reproduce bitwise |
| `sanitizers` | every push | the whole test suite, about 30,000 results, passes under clang and gcc address and undefined-behavior sanitizers with no finding |
| `exact-gates` | every push | 29 scripts in quick mode: 5 detailed-balance checks (birth/death, change, swap, perturb, rule_gibbs), with extra arms for zero-weight rows and for degenerate and weighted cut grids; 19 checks against an exact or independently computed posterior on a small design, the logistic one also compared with the independent BART package; a check that each tree's leaf draw is exact given the rest of a full-size forest; a recovery and calibration check for aft with a variance forest; a mixing check for the negative binomial's shape; and 2 draw-for-draw reductions (hazard to binary, hurdle to its parts). A second job checks monotone trees against the exact one-tree posterior under both priors. Then the BCF and multinomial baselines are compared across hosts |
| `lint`, `doc-freshness`, `pkgdown` | every push | style, citations in the docs resolve, the site builds; nothing about results |
| `equivalence` | weekly, from main | the 55 main-corpus scenarios agree statistically on Linux with the shipped build |
| `exact-gates-weekly` | weekly, from main | the gates of `exact-gates` in full mode on longer limits, the monotone enumeration in full beside them; the BCF latent gate stays quick; the test files' `at_home()` blocks |
| `sbc` | weekly, from main | simulation-based calibration over eleven arms - gaussian, probit with `k` drawn, ordinal, nbinom, Student-t, multinomial, aft, heteroscedastic gaussian, heteroscedastic aft, and the two monotone priors - and 84 functionals, Bonferroni-corrected, no functional waived; a twelfth job checks the rank test on discrete functionals |
| `rchk` | weekly, from main | PROTECT balance in all compiled code |
| `valgrind` | nightly (listed files) and weekly (whole suite), from main | the bridge-reaching test files nightly, the whole suite on Saturdays, under memcheck, with no leak or invalid access |
| `revdep-smoke` | monthly, from main | stan4bart, bartCause and treatSens pass `R CMD check` from their compat branches |

Reproducibility. On one host a seed gives bitwise-identical draws at every
SIMD dispatch level and every thread count
([Reproducibility contract](../architecture.md#reproducibility-contract)).
Across hosts, the BCF and multinomial baselines must match the draws to a
relative deviation of `1e-8`, and a scenario outside that bound still passes
if a weak statistical comparison cannot tell the runs apart; the main
corpus is compared across hosts statistically only.

Agreement with 0.9-34. One script in 0.9-34's vocabulary ran under both
releases, installed side by side, on 26 scenarios spanning continuous and
probit responses, weights, offsets, factors, one to 200 trees, 5000 rows,
four chains, a Gibbs loop, a predictor swap and crossvalidation, with every
moved default pinned and 20 seeds a side. 21 agree within Monte Carlo
error; the others differ through five decided changes - zero-weight rows in
the variance's degrees of freedom, the change move under unequal cut
counts, crossvalidation no longer carrying a chain across folds, the
quantile cut grid spread over the whole column, and the default cut grid on
a column with fewer distinct values than cut points, whose figures are taken
at the release-candidate run
([What differs, and why](classic-compare.md#what-differs-and-why)). The
comparison resolves about a third of a posterior standard deviation.

## 5. What is not checked

The six scheduled workflows have never run on schedule: GitHub runs
schedules only from the default branch, so on bartcore each has run only
when dispatched by hand or when a push touched its own file. `equivalence`,
`sbc`, `rchk`, `exact-gates-weekly`, `revdep-smoke` and `valgrind` last
ran green; a `valgrind` run before that found two leaks in the bridge's
error paths, which the green run's commit fixes. rchk reads all compiled code except the bridge's state-restore
entry, too large for it to analyze (as it will be for CRAN's run); valgrind
runs the whole suite weekly and a listed subset nightly (`docs/plans/valgrind-xbart.md`).

Things that could be wrong and would not be caught:

- **Calibration has gaps.** No SBC arm covers BCF, which scales each forest
  by a multiplier drawn with the trees. With a gaussian response, `sigma`
  and the prognostic forest's multiplier trade off and mix too slowly for
  SBC to judge; with a probit or logistic response, the multipliers stay
  correlated past lag 200 when the prognostic multiplier is large
  (`docs/plans/bcf-latent-evidence.md`). BCF has exact checks and bitwise
  baselines instead. Ordered-factor predictors have no SBC arm.
  Logistic, DART, linear and GP leaves have SBC records made by hand in
  August (`docs/plans/sbc-calibration.md`) that no workflow re-runs. Hazard
  and hurdle are covered by exact checks and by reducing draw for draw to the
  binary and gaussian fits they expand into.
- **Mixing at scale is measured, not guaranteed.** On the He and Hahn design
  at n = 10000, a single chain's minimum pointwise effective sample size is
  2 of 2500 draws and its 95 percent interval coverage is 0.82. The shipped
  four pooled chains reach 0.96 and 0.90 on the two mean functions, because
  the chains disagree and pooling widens the interval
  ([10.4 C1, the He and Hahn factorial](../design/benchmark-surfaces.md#104-c1-the-he-and-hahn-factorial)).
  Apart from the negative binomial's shape, nothing in CI scores mixing.
- **The 0.9-34 comparison is run by hand**, against a hand-installed 0.9-34,
  so a later engine change could separate a scenario unnoticed. It does not
  reach the sampler's accessors, saved state, or prediction from a saved
  sampler.
- **Warm starts at two or more forests.** Growing the initial forest from
  the root works there and is tested, but no equivalence scenario or
  calibration arm reaches it; a donor warm start is refused there
  ([`refuseMultiForestWarmStart`](../../R/bartcore.R)).
- **Two settings live outside saved state.** A per-forest weight and an
  active-row mask are re-applied by the R sampler object, but a state
  installed from a donor into a fresh sampler silently starts without them,
  and comparing the saved states will not reveal it
  ([3. What engine state does not carry, and who reinstalls it](../design/bart-as-a-component.md#3-what-engine-state-does-not-carry-and-who-reinstalls-it)).
- **Mutation records are old.** The C++ tests caught 63 of 80 planted
  engine mutations when last measured, in August. The package-level mutation
  battery, now 83 sites, planted 62 new ones on 2026-10-01: the tests or an
  exact gate caught 46, 12 more exposed test gaps that were then closed, and
  4 were equivalent or dropped; the battery also documents three
  malformed-state refusals that no test catches. Both records predate the
  changes since: warm starts, the cut grid and scale a data object records,
  and the forest multiplier. Each of those slices had its own reviewer's
  mutants. `benchmarks/R/composition-matrix.R`, which checks the feature
  matrix's cells, runs in no workflow.

## 6. Open and scheduled work

Open before the merge:

- **The release-candidate declaration** (`TODO`'s `rc-gate`), which the
  maintainer holds. It waits on the entries `TODO` marks before 1.0-0 and on
  going over every entry of `docs/decisions.md` with the maintainer.
- **Agent-made decisions not yet ruled on**: 31 unmarked entries in
  section A of `docs/decisions.md`; the maintainer was told of 27 of them
  that they need no ruling. Those that fix user-visible surface, and would
  cost a deprecation cycle to change after release:
  - what a forest's basis may be, and what a missing level or value in one
    does (dec-A210, dec-A212)
  - how a forest's `sd` is stated in the response's units, and refused on a
    response with no spread (dec-A208)
  - which rows a leaf covariate's center and scale are read over, and the
    row setters' `updateScale` and `updateStandardization` (dec-A207,
    dec-A226, dec-A227)
  - how `setData` and `setPredictor` treat a matrix that carries column
    names (dec-A228)
- **Five CRAN packages outside ours.** lorax's examples fit a three-level
  factor response, which 0.9-34 coded as 0, 1, 2 and 1.0-0 refuses; its
  maintainer is to be asked to change them. WeightIt and MatchIt fit
  through `bart2`; their BART tests and examples pass under 1.0-0 with the
  alias warning, and their maintainer is to be told that `bart2` goes in
  1.1-0 if no CRAN package still calls it. tmle's default learners call
  `bart` with BayesTree's argument names, which 1.0-0 forwards to `bartBT`
  with a warning and 1.1-0 stops forwarding; countSTAR calls
  `dbarts(node.prior = )`, which works with a warning until 1.1-0. Their
  maintainers are to be asked to change them.
- **GitHub issue #80**, answered by `setResponse`'s `updateScale` switch,
  is still open.

Decided for after the merge and before 1.0-0, with the sister packages
re-verified against the final header afterwards:

- **A host-neutral engine.** The engine's density functions and printing
  will be chosen when the package is built: R's own routines and console under
  R, so draws are unchanged, and a copy of R's routines and standard
  output elsewhere. The C interface gains an entry that creates a sampler
  from a plain-C specification, with an error contract that does not
  assume R, and a getter for each chain's current `sigma`; today a compiled
  consumer creates its sampler through R, and a host without R cannot
  create one at all. The specification's predictor part is the struct
  `dbarts_sampler_predict` already takes, which gains a per-column
  statement of whether a column's values are doubles or integer codes. It lands before 1.0-0 because the sister packages build
  against the interface it changes, which becomes the 1.0 contract.
- **Frequency weights**, where a row stands for w identical observations,
  as an explicit choice beside the precision weights a gaussian fit takes
  today, on the families where they make a coherent model. Precision
  stays the default, so no existing fit moves.
- **A `plot` method in stan4bart**, the one 0.9-x `rbart` method with no
  counterpart there; its ported branch already has `residuals()`.
- **Forest settings.** Several forests with no basis sharing one prior
  total; `setForestBasis` re-deriving a default sd from a replaced column
  during burn-in, and the long form `leaf.prior = normal(sd = )` on
  `forest()`; an opt-in heavy-tailed prior on a drawn coefficient; and what
  a variance forest created without its own tree prior inherits.
- **Defaults under study.** Whether the binary and negative binomial `k`
  must mix quickly for intervals of the function and of effects, and a
  redesigned study of the negative binomial's default prior; a change of
  either default would come back to the maintainer. Also whether a factor's
  split probability should be weighted by its level count, which the
  indicator encoding gave implicitly.

Decided, and scheduled after 1.0-0: real-valued nbinom dispersion and
weighted binary responses, which share one open question about approximate
Polya-Gamma draws; formal interaction heredity, with no fixed position; an
absolute scale for the residual prior, `chisq(df, scale = )`; a revisit of
the binary `k` prior once the sampler's mixing improves; C entries that
move a constant between the forest and a host's intercepts, which
stan4bart needs, as a minor header addition; and a size threshold for the
fused residual pass, which loses up to 8 percent on small fits. The mixing
research may also give the rule-Gibbs tree move a nonzero default weight,
before or after 1.0-0.

Costlier to change after the release, because the release fixes them:

- **R names** lock at the CRAN submission; after it, a rename costs a
  deprecation cycle. The names deprecated now expire in 1.1-0.
- **The C interface.** Version 1.0 becomes the contract; after the
  release, entries and struct fields can only be appended.
- **Saved state.** Fits saved under 1.0-0 carry a format version, and a
  later format change must keep reading them.
- **Defaults.** Changing a default prior or the tree-move mixture after
  release, the rule-Gibbs weight included, moves users' posteriors a second
  time.

## Appendix A. Reading order

For a reviewer who opens the code after sections 1 to 6. The stops follow
what a linked package can be broken by. In the four design documents only
the sections named describe the current design - about 4,700 of their
18,700 words; the rest can be skipped.

### A.1 Orientation

Read `docs/architecture.md` (about 5,400 words) whole before any code; it
states the current design, and outranks any paraphrase.

### A.2 The C interface

Open `inst/include/dbarts/dbarts.h`, the head comment's contract list and
then the entry table
[`DBARTS_C_API_LIST`](../../inst/include/dbarts/dbarts.h); then
`src/C_interface.cpp`, where
[`dbarts_sampler_run`](../../src/C_interface.cpp) shows the error path.
Then `docs/plans/pure-c-header.md`, its Goal and Decision.

Judge: whether every non-void entry says whether it returns a value or a
status (a capability status, or for the two swap entries a swap status), and
whether a discarded capability 0 is an acceptable failure mode - it leaves
the sampler unchanged and the run conditioned on what it held before.

### A.3 The engine

Open `src/bartcore/facade.hpp`, `sampler.hpp` and `chain.hpp`:
[`SamplerBase`](../../src/bartcore/facade.hpp) and its pure virtuals,
[`createSampler`](../../src/bartcore/factory.hpp) and its siblings;
[`Sampler`](../../src/bartcore/sampler.hpp),
[`predictColumns`](../../src/bartcore/sampler.hpp) fanning out through
[`fanOutPredictSlabs`](../../src/bartcore/sampler.hpp);
[`Chain`](../../src/bartcore/chain.hpp),
[`setActiveRows`](../../src/bartcore/chain.hpp),
[`donorTreesStage`](../../src/bartcore/chain.hpp). On random
numbers and threads, prefer `docs/architecture.md`.

The leaf model - the prior on a terminal node's value and its draw - is
fixed when the code is compiled, so the per-node sums run at full speed;
`SamplerBase` gives the bridge one interface over every compiled variant.
The response family is chosen when a chain is built
([`ResponseModel`](../../src/bartcore/model.hpp)).

Judge: the `ResponseFamily` switches, which carry no `default:` arm, and
that restoring a state is semantic, not bitwise.

### A.4 Multiple forests

Read the legality table first, then the code that enforces it, then the
weight it does not save.

- `docs/design/bart-as-a-component.md`,
  [2. Which mutations are legal between sweeps](../design/bart-as-a-component.md#2-which-mutations-are-legal-between-sweeps),
  [The mutation-legality table](../design/bart-as-a-component.md#the-mutation-legality-table)
  and
  [3. What engine state does not carry, and who reinstalls it](../design/bart-as-a-component.md#3-what-engine-state-does-not-carry-and-who-reinstalls-it),
  about 1,500 words: which mutations a multi-forest sampler admits, and
  the two settings saved state does not carry.
- `docs/design/multiplier-combiner.md`, the preamble's first paragraph, then
  [The model](../design/multiplier-combiner.md#the-model),
  [The amplitude layout](../design/multiplier-combiner.md#the-amplitude-layout),
  [The reparameterization](../design/multiplier-combiner.md#the-reparameterization),
  [The amplitude conditional](../design/multiplier-combiner.md#the-amplitude-conditional),
  [bcf as the K = 2 instance](../design/multiplier-combiner.md#bcf-as-the-k--2-instance),
  [Surfaces](../design/multiplier-combiner.md#surfaces) and
  [What this family does not do](../design/multiplier-combiner.md#what-this-family-does-not-do),
  about 1,560 words: the basis-and-amplitude family and where BCF sits in
  it.
- `src/bartcore/combiner.hpp`:
  [`ForestCombiner`](../../src/bartcore/combiner.hpp),
  [`AmplitudeForestCombiner`](../../src/bartcore/combiner.hpp), which saves
  the per-forest multipliers under the key `"glue"`, and
  [`MultinomialForestCombiner`](../../src/bartcore/combiner.hpp).
- `docs/design/bcf.md`, the preamble's model equation and
  [The multiplier snap and the per-forest weight (2026-08-10)](../design/bcf.md#the-multiplier-snap-and-the-per-forest-weight-2026-08-10),
  about 340 words: why a row can carry an exact-zero weight in one forest,
  and why that weight is not saved state.

Judge: which mutations the combiner refuses, and why.

### A.5 The R bridge

Open `src/R_interface_bartcore.cpp`:
[`bartcore_create`](../../src/R_interface_bartcore.cpp),
[`bartcore_run`](../../src/R_interface_bartcore.cpp), the setters,
[`bartcore_storeState`](../../src/R_interface_bartcore.cpp),
[`bartcore_setState`](../../src/R_interface_bartcore.cpp),
[`bartcore_installForests`](../../src/R_interface_bartcore.cpp),
[`bartcore_predict`](../../src/R_interface_bartcore.cpp),
[`bartcore_predictPerForest`](../../src/R_interface_bartcore.cpp),
[`bartcore_getTrees`](../../src/R_interface_bartcore.cpp); then the shared
guards [`refusedAmplitudeKindReason`](../../src/sampler_build.cpp),
[`refuseMultiForestMutation`](../../src/R_interface_bartcore.cpp),
retired: [`refuseUndefinedTestFits`](../../src/R_interface_bartcore.cpp),
[`refusePinnedSigmaChange`](../../src/R_interface_bartcore.cpp) and
[`refuseNonBinaryMask`](../../src/R_interface_bartcore.cpp).
[`testReadsAnswerForTheNamed`](../../tests/cpp/test_sampler.cpp) and
[`testInstallsReachBothChains`](../../tests/cpp/test_sampler.cpp) hold the chain,
forest and slot arguments of the reads and the installs.

Judge: the comment on `refusePinnedSigmaChange`, the clearest statement in
the source of why a guard keys on the family rather than an internal flag.

### A.6 Tree moves and data

Open `docs/design/empty-leaf-veto.md`,
[Where the constant is read](../design/empty-leaf-veto.md#where-the-constant-is-read),
[Is vetoed-vs-vetoed reachable? No](../design/empty-leaf-veto.md#is-vetoed-vs-vetoed-reachable-no),
[What counts as empty: membership](../design/empty-leaf-veto.md#what-counts-as-empty-membership)
and
[One predicate on every path](../design/empty-leaf-veto.md#one-predicate-on-every-path):
why a leaf with no members vetoes a move outright while
a leaf with members but no weight is an ordinary leaf. Then the code:
[`metropolisJumpForTree`](../../src/bartcore/moves.hpp) and
[`resolveEmptyLeafVeto`](../../src/bartcore/moves.hpp);
[`Tree`](../../src/bartcore/tree.hpp),
[`Tree::leafIsEmpty`](../../src/bartcore/tree.hpp),
[`columnMaskSubtreeIsValid`](../../src/bartcore/tree.hpp);
[`scanOrdinalCuts`](../../src/bartcore/scan.hpp);
[`growTreeFromRoot`](../../src/bartcore/grow.hpp);
[`ColumnStore`](../../src/bartcore/data.hpp),
[`ScopedCutGrid`](../../src/bartcore/data.hpp),
[`ColumnKind`](../../src/bartcore/data.hpp) and the derived
[`kindSplitsBySubset`](../../src/bartcore/data.hpp).

Judge: detailed balance in the change move; the veto ranking; whether a
column's type (unordered, ordered, numeric) is kept apart from the rule for
how it splits, so that only the code that builds cut grids, checks input
and reports results looks at the type; and the doubled entry layout
`scanOrdinalCuts` uses for a node holding missing values.

### A.7 The capability grid

`docs/design/feature-matrix.md`, the one deep read: what each model can and
cannot do, and a Gaps section listing every missing cell. Judge the cell
values; only the citations are machine-checked.

### A.8 Build support

`configure`, `tools/`, `src/misc/` and `src/external/` are skim-only, except
`src/misc/simd.c`'s `cpuid`, which asks for subleaf 0 explicitly so AVX2 is
never read from a stale subleaf, as 0.9-34 allowed.

### A.9 Reference, as questions arise

`docs/design/INDEX.md` and `docs/plans/INDEX.md` list every design and plan
document; `docs/decisions.md` every decision and who made it;
`docs/plans/classic-compare.md` the 0.9-34 comparison; `TODO` the open
backlog, whose `release` item is the one ordered procedure.
