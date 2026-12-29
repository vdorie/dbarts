# approximate-draws: Polya-Gamma latents whose exact cost grows with their shape

Status: S1 landed on main (merge commit 5360145, dec-A561); S2a, S2 and S3 built, reviewed and landed on main by the merge of branch approximate-draws-s3 (dec-B993, [Landing](#landing)); S4, S5 and the defaults study open, for a fresh branch from main. On the board S4 also takes S5's choice of a method by name, and S5 keeps the warning in place of the count limit. DESIGN, re-planned 2026-11-03 under dec-B583, dec-B584 and dec-B585; amended 2026-11-05 from the sizing
study and its independent review, and for dec-B586 (augmentation variables drawn at the start of each sweep);
amended 2026-11-06 for the proof dec-B591 asked for and for the rulings dec-B590 to dec-B593, dec-B606 and
dec-B607; amended again 2026-11-06 from a blind critique of that amendment, and from a conformance check of the
result (dec-B590's twice-speed threshold, S1's design for its builder). The three open calls are ruled. The
build starts with S1, whose two gates (the close-call floor and the timing) decide whether S2 proceeds as planned;
the per-row threshold's dependence on |psi| comes back to the maintainer with S1's timings. S1 is built on the
branch, 2026-11-07, its referee's fixes taken and its timing gate read: b* 645 at |psi| 0 and 628 at 8, the
cache material, the step never at half the sum's cost at |psi| 50 and 150 ([S1 as built](#s1-as-built)); its
review's fixes are in ([The review's fix round](#the-reviews-fix-round)), and its review returned LAND at e50e1145a. The defaults come from a study run before 1.0-0, right after the build (dec-B592).
Amended 2026-12-11 for what was ruled or landed since ([The amendment of 2026-12-11](#the-amendment-of-2026-12-11)):
dec-B636 (the threshold at break-even, timed in S2 with the cache built), dec-B740 (a one-time count-time warning in
place of the count cap), the latent-freshness rule (dec-A472) and the frequency-weights landing on main. Open to the
maintainer before S2: calls 28 and 29 (rows stuck under the route) and how the collapsed scale move meets the route,
which waits on k-move-pricing (dec-B623), S2 building the option that narrows no ruling as the interim. Revised the
same day from a blind critique ([The blind critique of 2026-12-11](#the-blind-critique-of-2026-12-11)): the marks
split off as S2a.

agent: opus for each engine slice; one opus review that runs mutants per engine slice; sonnet for the R-surface
slice and its review.
rng: the density, neutral; the exact accept-or-keep route, shifting where it is selected; real-shape weights, a
new capability; approximate settings, posterior-changing where selected. Until the defaults study a fit draws by
the per-row rule of dec-B590 as revised by dec-B636, the step where it costs less than the sum, timed in S2 and never
below 64 ([The per-row rule](#the-per-row-rule)); a fit whose shapes are all whole numbers of 64 or less draws as the
build before it. The latents-first engine slices landed on main on 2026-11-05 and frequency-weights on 2026-11-08
(dec-A276), so S2 and S3 wait on nothing but the branch's rebase onto main, which comes before S2a.
window: everything built here ships in 1.0-0, the approximate settings opt-in (dec-B592); the defaults study runs
before 1.0-0, right after the build.
budget: the sizing ran at 970 lines in a scratch build and 1.6 core-hours. S1 as built, about 3,620 written lines
against its 2,130 planned (1.7 times). S2a (the marks, split off) to S5 as re-sized on 2026-12-11, about 3,840
written lines and 65 agent-hours, about 6,500 lines if they overrun as S1 did, besides 3 to 5 hours for call 28's
bound and its referee if ruled; about 17 to 20 core-hours of local gates and about 20 of scheduled CI ([What is
built](#what-is-built)); before the proof, 2,350 lines and 40 agent-hours.

## Summary for the maintainer

The problem. Each row of a logistic, binomial, logistic-hazard or negative binomial fit carries a hidden value
that is redrawn every sweep. Today it is drawn exactly as one small draw per trial, 130 to 160 nanoseconds each.
Everything else a sweep does costs 0.13 to 1 microsecond a row at 75 to 200 trees, so from a few dozen trials a
row the hidden values are most of the sweep, and at 10,000 trials a fit is hundreds of times slower than it need
be. Real-valued weights and shapes have no exact draw today and are refused.

What you ruled. An accept-or-keep step whose long-run distribution is correct is exact, and, being our own
construction, it is proven mathematically by independent agents before it is built. Samplers beaten on both
accuracy and cost are dropped and the rest sized by effective draws per second. Until a defaults study, a row
draws by the accept-or-keep route above a shape threshold or at a fractional shape, and by the exact sum
otherwise. Everything built ships in 1.0-0, the approximate sampler only when a user asks, and the study runs
before 1.0-0. A user names the method, and the approximate one's accuracy is a separate tolerance. The step's
close calls are kept, counted, and warned about, never silent. At fractional weights every change between sweeps
is taken, and the help says which larger samplers stay exact there, with an example.

The candidates. Today's exact sum; the exact accept-or-keep route, which proposes from a close approximation and
keeps or refuses against the exact density, at a cost that does not grow with the trials; an approximation that
draws the first few terms of the hidden value's exact series and one gamma for the rest; and a plain normal. The
saddle-point sampler and BayesLogit's truncated sums were dropped as beaten on both counts.

What the sizing measured. On a scratch copy of the engine, each candidate was timed on 39 fits shaped like users'
(200 and 2,000 rows, 75 and 200 trees, 16 to 100,000 trials, negative binomial counts with fixed and estimated
shape, fractional weights, a 3-category multinomial) on one core of an x86 Linux machine, and its effective draws
per sweep measured on 8 of them. Effective draws per sweep did not differ between candidates beyond noise, so
speed per sweep decides. The approximation with 10 exact terms was 3 to 7 times faster than the route at 64 trials
and up, and 173 times faster than the sum in the multinomial fit, which has no exact route. Built: the sum, the
route and the approximation; dropped: the gamma alone and the normal, for 75 trees and up. The route's costs there
(3 to 9 microseconds a row) were measured with a density whose error was estimated, not bounded.

What the proof found. The route is exact under the standard every sampler in the package meets. But a density
with a proven error bound costs far more than the sizing's. With the bound as first specified, a step's density
work alone costs about 30 to 110 microseconds a row at log-odds up to 8 and shapes to 10,000, 90 to 350 at log-odds 50 for shapes to
1,000, and 320 and up at log-odds 150. So the route beats the sum only from a few hundred trials at log-odds up to
8, from several thousand at log-odds 50, and never at log-odds 150; it reaches twice the sum's speed, the measure
your 64 was set by, only from about 500 to 800 trials at log-odds up to 8 and 16,000 to 24,000 at log-odds 50. At
fractional weights, where there is no sum, a step costs 40 to 90 microseconds, and about 320 at log-odds 150,
against the sizing's 7. A cheaper bound, proven but not yet built, might bring the route to twice the sum's speed
from about 1,000 trials at log-odds up to 50. So the first slice builds that bound and times the route. Built and
timed (2026-11-07), the route costs less than the sum from about 300 to 330 trials at log-odds up to 8, only between about
6,400 and 11,600 trials at log-odds 50, and never at 150. You ruled the threshold at break-even, where the route
costs less than the sum, by log-odds as well as by shape, never below your 64, timed again in the second slice with
the cache built and on a finer grid (dec-B636). A close call, too close to decide
within the bound, came at most about once in 160 billion steps where tested.

What it builds. The certified density; the exact route for logistic, binomial, logistic hazard and negative
binomial; fractional weights under the route; the approximation as a setting, for every Polya-Gamma family
including multinomial; and the setting at the doors users reach.

What comes back to you: before the second slice, what a row does when the route cannot move it (calls 28 and 29),
and how the collapsed scale move on k meets the route, with k-move-pricing's results; whether the C header packages
build against gains a reader of the close-call count; and, with the setting's names, which your ruling left to the
build, five smaller calls on what a user is told, warned or refused. The count cap's message is no longer one of them: you
ruled a one-time warning naming the projected cost in its place (dec-B740), built in the last slice.

## Goal

Every Polya-Gamma family draws exactly at a cost that does not grow with the shape wherever the exact route
holds and pays; real weights reach those families where the draw is exact (dec-B568), with every between-sweep
setter taken (dec-B607); and the approximate samplers that change what a user gets per second exist as settings,
for the defaults study to choose from before 1.0-0.

## Context

Rulings, quoted, not reopened:

- dec-B583, revised by dec-B591: an accept-or-keep latent is exact if the chain's long-run distribution is the
  posterior; the maintainer, 2026-11-03: "As far as a ruling goes, exact is exact, right? It either has the
  correct distribution or it doesn't." dec-B591, 2026-11-05: "I want it validated heavily, and not just
  empirical. I want it proven mathematically. Use independent agents." It also asks for a "teensy" vignette with
  the proof's math and a plain-R comparison of the samplers "if you think your contribution to Bayesian
  statistics is significant enough".
- dec-B584, revised by dec-B585: "Maybe size that to see what we actually need for ESS / sec". A dominated
  sampler is dropped, the rest sized by effective draws per second of whole fits, only those that change what a
  user gets per second built, each chosen by a setting, until a study sets the defaults.
- dec-B586: augmentation variables, the Polya-Gamma precisions among them, are drawn at the start of each sweep,
  after the per-sweep hook and before the trees; an accept-or-keep latent "still needs one exact draw at the next
  sweep for each row a setter moved". Built by the latents-first plan, landed 2026-11-05 (dec-A263).
- dec-B589: setData keeps the ordinal cutpoints, Student-t degrees of freedom and negative binomial shape; the next
  sweep draws the latents from the kept values.
- dec-B590: until the study, the route where a row's shape is above 64 or not a whole number, the exact sum
  otherwise; "And yes, you can use your recommendation." The 64 was where the route measured twice the sum's speed
  on one x86 machine, erring toward the sum. Its criterion is revised by dec-B636; its 64 stays as the floor.
- dec-B636, revising dec-B590's criterion and this plan's twice-speed rule: at a whole-number row the step is taken
  where it costs less than the sum, the crossover b*(|psi|) read on the x86 box in S2 with the cache in place, on a
  grid finer than S1's between 64 and 1,000 trials, fixed as constants in the code, never below 64; fractional rows
  take the step. The maintainer, 2026-11-07: "Why not the break even? I'm now skeptical of criterion you're
  citing. Was that wrong?", then "Use (a)." ([The per-row rule](#the-per-row-rule)).
- dec-B592: every sampler built ships in 1.0-0, the approximate ones opt-in, revising dec-B14's 1.0 clause and
  dec-B143's "for 1.0-0"; the defaults study runs before 1.0-0, right after the build: "Sure, we can do that."
- dec-B593: the method by name, NULL the automatic rule, and a separate tolerance, the target total variation
  per draw, read only by an approximate method; "OK, use (d)." The names are settled at the build.
- dec-B606: the route is built as the proof's option A (densities in double precision with rigorous error
  bounds, the lead term and the cached density in double-double, no new dependency); a close call keeps the row's
  old value and is counted; the count is reported on the fit and a nonzero count warns; the documentation quotes
  the floor the engine measures in S1; if S1's gate of 2.3e-11 a step fails, the build tightens the rounding or
  comes back to the maintainer before taking B'. The maintainer, 2026-11-06: "I don't want error silently
  accumulating and biasing the sampler. So I think that argues for A, within reason."
- dec-B607: at fractional shapes every between-sweep setter, and setState, is taken as at whole-number shapes,
  the rows it marks served by the step from their installed values (for setData, which cold-starts every row on
  main, S3 makes that true at persisting rows; since dec-A581 call 1, ratified by the maintainer 2026-12-16, the rows it marks are drawn fresh by
  dec-B954's rule with the step removed, as S2 builds); the help of the setters and of getLatents says when that is exact;
  the documentation carries a short example. The maintainer, 2026-11-06: "Yes, as long
  as there is a way of doing it correctly with the tools we have (or are cheap to build) and we can document it,
  that seems enough for me."
- dec-B740, revising dec-B202 in part: the time cap on counts, weights, trials, their products, a fixed shape and
  multinomial totals becomes a one-time warning naming the projected sweep time when it is long, the interrupt
  kept, built at this plan's slice so the projection reads the route's cost; the limit on a negative
  binomial count, spared then for the table it sized, goes too, that table being gone (dec-B1068). The maintainer, 2026-11-10: "(b), and I thought we were evaluating approximate samplers which would make
  this obsolete. (b) is fine for now, and we'll likely replace it later." Built in S5 (board item
  count-time-warning).
- The latent-freshness rule (the k-move-pricing plan's amendment of 2026-12-02, recorded in dec-A472, an agent
  call kept by both lenses, not a ruling): a step that moves a row's conditional between latent draws owes that
  row an exact fresh draw before anything reads its latent. On main the collapsed scale move on k, landed
  2026-11-11 (dec-A442) and run in every logistic fit that draws k, comes before the sweep's
  [`drawAugmentation`](../../src/bartcore/chain.hpp), so it holds; under the route it would fail at unmarked rows.
  How the move meets the route is the maintainer's, with dec-B623's look at the move's pricing
  ([Setters and marked rows](#setters-and-marked-rows), the move). dec-B619 puts count-weighted logistic and
  hazard.logistic fits in the move's reach.
- dec-B14: "Every draw in 1.0 stays exact: an approximate Polya-Gamma draw ... is declined", revised by dec-B592
  for opt-in settings.
- dec-B568: real frequency weights where the draw is exact; the Polya-Gamma families whole numbers "until a
  real-shape draw exists". dec-B607 reads "where the draw is exact" at the setters as exact for a larger sampler
  that reads the latents.
- dec-B567 (the binomial response, shape n w per row), dec-B563 (frequency weights as shape times w on the
  Polya-Gamma families), dec-B143, dec-B15 (integer dispersion), dec-B202 (the one-million cap, its time cap
  replaced by dec-B740's warning).

Engine: the seam [`simulatePolyaGammaShape`](../../tests/cpp/common.hpp) (in the engine then; only the tests'
reference since S3's fix round) sums round(b) draws of [`ext_rng_simulatePolyaGamma`](../../src/external/random.c). [`LogisticResponse::refreshLatents`](../../src/bartcore/model.hpp)
(logistic, binomial, hazard.logistic) and [`MultinomialForestCombiner::drawForestGlue`](../../src/bartcore/combiner.hpp)
sum in their own loops. Main has moved under these since the branch's base (980bc50f9), and the cites here are the
branch's until the rebase before S2: on main LogisticResponse carries a binomial response's trials beside the
weights and draws numUnitDraws(i) units a row (the count times the trials), NBResponse takes whole count weights
(shape w (y + r)) through the polling seam, a row of count 0 is out of the likelihood and consumes no variate as a
masked row does, and every log-gamma goes through misc_logGamma, the C library's reentrant lgamma_r, a dbarts.so
calling lgamma being refused by a check target (commit 17ec03908 on main). [`NBResponse::refreshLatents`](../../src/bartcore/model.hpp) draws r collapsed over omega
([`NBShapePrior`](../../src/bartcore/model.hpp)), then [`NBResponse::drawOmega`](../../src/bartcore/model.hpp) at the
new r. Since latents-first the setters draw nothing and every active row's latent is drawn at the sweep's start;
no per-row mark exists (the latents-first plan's section on accept-or-keep latents: "Not built here"), so S2a builds
the marks. [`dbartsDrawLatents`](../../R/augmentation.R) is a fresh draw; it refused fractional weights while none
existed, and since dec-B568's draw was built takes them, each logistic and nbinom row drawn as a marked row is
([`PolyaGammaRows::drawFresh`](../../src/bartcore/pgrows.hpp)).

The proof (dec-B591): "The accept-or-keep Polya-Gamma step: where it keeps the posterior exact, and where it does
not", 2026-11-06, checked by two independent referees, the second confirming every point of its last round. Its
sections are cited below by name; its section "Changes the design needs" is taken in item by item ([The proof's
changes](#the-proofs-changes)). Its source is scratch/apx-fix1/proof.tex, assembled from
scratch/apx-fix1/texparts/p1.tex to p4.tex (the 17-item version this plan cites; scratch/apx-proof/proof.tex is an
earlier draft and does not move). The scripts its appendix "Numerical verification" lists are in
scratch/apx-fix1/scripts (with bench/ and the .out files they print), and import pgref.py and kd.py from
scratch/apx-proof/scripts, which move with them, as do exact_toys.py and explicit_m.py there, used unchanged. Their
environment is rebuilt from a requirements list that lands beside them, not from the scratch venv: Python 3,
mpmath 1.4.1 and python-flint 0.9.0 (Arb), and a C compiler for bench/*.c against the package's
src/external/random.c. The referee reports that land with it: on the note's last rounds, scratch/apx-ref1/report3.md and
scratch/apx-ref2/report4.md (the second's confirmation), and on rows that re-enter the fit, the source of the pseudo-prior route,
scratch/apx-ref2/report5.md and scratch/apx-ref1/report-chk4.md with its toy scratch/apx-ref1/chk4/pseudo.R. All
land in docs/design/approximate-draws-proof/ with S1, with a short README saying how to build the PDF and run
the scripts (no PDF is checked in; docs/ holds none); S1 moved them there, the reports renamed
([S1 as built](#s1-as-built)). On the move S1 also brings the note's setter passages up to
the rulings ([The proof's changes](#the-proofs-changes), item 12). A design note, docs/design/approximate-draws.md,
lands beside it, as
[RNG classes and their gates](README.md#rng-classes-and-their-gates) asks of the posterior-changing class (S4);
Verification cites both there. dec-B591's teensy vignette stays S5's.

Order with frequency-weights: landed on main 2026-11-08 (dec-A276), so S3's precondition (weights.type, the
binomial row, that plan's Refusal 5) is met and the binomial arms of S2's gates no longer wait for S3. That plan's
interaction paragraph still quotes 3 to 9 us a row and a plain 64; it is a landed record and is not edited (this
plan's earlier call to edit it in S3 is withdrawn); the design note and the help carry the current rule.

Background: [nbinom-large-shape-pg.md](nbinom-large-shape-pg.md), the exact construction designed in September
(saddle-point envelope, certified density, WPS Conjecture 15), not built. Probes: scratch/apx-design/probes
(this design), scratch/apx-crit (the critique), scratch/apx-check (the independent check), scratch/apx-size (the
sizing: report, results, probes; scratch build on branch apx-size, never lands), scratch/apx-rev/probes (the
sizing's review), scratch/apx-amend/probes (the first amendment).

### Where large or real shape arises, and today's cost

Measured 2026-11-03 on the laptop (arm64, load 5 to 9, per-round minima), shipped build of main.

| source | shape per row | example users meet | cost today |
|---|---|---|---|
| binomial trials (dec-B567) | n w | NC SIDS: births per county 248 to 21,600; schools: 101 to 4,120 pupils | 160 ns per trial |
| logistic, hazard.logistic frequency weights | w | collapsed identical rows: Titanic's cells to 670 | the same |
| nbinom | (y + r) w | Migration (carData): counts to 99,400 | the same |
| multinomial trials | n_i per category | votes over parties | 480 ns per trial over 3 categories |
| real shape | real w: power priors, fractional counts; real r | five of the nbinom study's twelve datasets have a shape below 1 | refused |

Logistic fit, 200 rows, 75 trees, one chain: 2 us a row per sweep at w = 1, 18 at 100, 166 at 1,000, 1,630 at
10,000; nbinom fixed r 160 at 1,000, 1,590 at 10,000; multinomial, 3 categories, 480 at 1,000 trials. On the
x86 box under the scratch build the sum costs about 0.13 us per trial and everything but the latent 0.13 to
1.0 us a row (below).

## The dominance screen

TV is total variation distance to PG(b, psi), computed against the exact density by Fourier inversion
(probes laterr.R and screen.R, accurate to about 1e-13), the larger of psi 0 and 8 (2 where shown). psi is the
row's linear predictor (the log-odds for logistic). Per-draw costs on the laptop: a Devroye PG(1) 146 to 170 ns,
a gamma about 41 ns, a normal with its moments 35 ns. The series is PG(b, psi) = sum_k g_k / d_k,
g_k ~ Gamma(b, 1), d_k = 2 pi^2 (k - 1/2)^2 + psi^2 / 2 (Polson, Scott and Windle 2013); "series K" draws the
first K terms exactly and the rest as one gamma with the rest's exact mean and variance (the PG moments less the
first K terms'). Series 0 is the moment-matched gamma.

| candidate | TV, b = 16 | 64 | 1e3 | 1e4 | cost per draw | verdict |
|---|---|---|---|---|---|---|
| exact sum | 0 | 0 | 0 | 0 | 160 ns times b | survives (exact) |
| exact accept-or-keep route (below) | 0 | 0 | 0 | 0 | measured 3 to 9 us a row uncertified (the sizing); 30 us and up certified (the proof) | survives (exact) |
| series 10 | 2.5e-7 | 1.2e-7 | 2.9e-8 | 9.1e-9 | about 450 ns | survives |
| series 5 | 7.1e-6 (psi 8, b = 16) | 3.2e-6 | 8.0e-7 | 2.5e-7 | about 250 ns | survives |
| series 1 | 2.2e-3 | 1.0e-3 | 2.6e-4 | 8.2e-5 | about 80 ns | survives |
| series 0, moment-matched gamma | 1.5e-2 | 7.7e-3 | 1.9e-3 | 6.1e-4 | about 41 ns | survives with the normal |
| moment-matched normal (WPS 2014 sec 6; BayesLogit above 170; Python polyagamma above 50) | 6.3e-2 | 3.1e-2 | 7.8e-3 | 2.5e-3 | 35 ns | survives on cost by 6 ns |
| saddle-point sampler (WPS 2014 sec 5) | - | 2.2e-5 | 3.5e-7 | 1.1e-8 | about 1.5 us (WPS Table 1: about 9 Devroye draws at n = 100; not run here) | dropped: series 10 is more accurate at every b measured, at under a third of the cost |
| truncated sum, 1,000 gammas, no remainder (BayesLogit's default from 3 to 13, per the critique's reading of its source) | 2.6e-3 | 5.2e-3 | 2.1e-2 | 6.5e-2 | about 41 us | dropped: series 1 is more accurate everywhere measured at 1/500 of the cost |
| truncated sum, 200 gammas, no remainder | - | 2.6e-2 | 0.10 | 0.32 | 8 to 13 us | dropped, as above |
| WPS alternate sampler (sec 4) | 0 | 0 | 0 | 0 | linear in b, faster than the sum by 1.2 to 2.7 for n 3 to 16 (WPS Table 1) | dropped for whole b: the exact route is flat in b; exact only if WPS Conjecture 8 holds (verified on h in [1, 4]) |
| the September exact construction | 0 | 0 | 0 | 0 | estimated 2 to 4 us | dropped: rests on WPS Conjecture 15, and gives independent draws only where the accept-or-keep route already serves |

The series' accuracy falls at small shapes and large |psi|, by far more than the columns above show
(scratch/apx-rev/probes tv-small.R, re-run 2026-11-05; the b = 16, psi 8 row reproduces the table above):

| b | psi | series 1 | series 5 | series 10 | series 20 |
|---|---|---|---|---|---|
| 0.3 | 0 | 5.0e-2 | 1.5e-3 | 9.5e-5 | 3.5e-6 |
| 0.3 | 8 | 7.0e-2 | 3.4e-3 | 2.3e-4 | 8.8e-6 |
| 0.3 | 50 | 4.3e-2 | 1.9e-2 | 4.9e-3 | 4.0e-4 |
| 2 | 0 | 8.3e-4 | 8.6e-7 | 2.8e-8 | 8.9e-10 |
| 2 | 8 | 1.1e-2 | 4.6e-5 | 1.7e-6 | 5.4e-8 |
| 2 | 50 | 1.5e-2 | 5.1e-3 | 9.7e-4 | 6.7e-5 |
| 16 | 0 | 3.9e-5 | 3.1e-8 | 1.0e-9 | 3.2e-11 |
| 16 | 8 | 2.2e-3 | 7.1e-6 | 2.6e-7 | 8.3e-9 |
| 16 | 50 | 5.2e-3 | 1.7e-3 | 3.0e-4 | 2.1e-5 |

So a fixed number of terms means accuracies more than 10,000 times apart across rows (series 10: 1e-9 at b 16,
psi 0; 5e-3 at b 0.3, psi 50), which is why the approximate method takes a tolerance and chooses its terms per row
(dec-B593). The normal is worse than its TV column suggests at small shapes: its mean is off by 150 standard
errors at b 0.2 in 1e5 draws (series-check.R), and it was dropped (below).

## The exact accept-or-keep route

At the start of each sweep, before the trees (dec-B586), each row proposes omega' from series K re-matched at its
current psi, and keeps omega' with probability min(1, r), r = f(omega') q(omega) / (f(omega) q(omega')),
otherwise keeps omega. f is PG(b, psi); q is the density of what the sampler actually draws: its rates the doubles
fl(c_k + fl(psi^2 / 2)), the first rate rounded down so that r_1 <= d_1, and the remainder's (alpha, beta) the
doubles formed from the tail sums. Rounding r_1 down buys uniform ergodicity, not invariance: rounded up, the
weight f/q is unbounded (the proof, "The row kernel"). The proof shows the step leaves PG(b, psi) invariant for
every b > 0, psi and K >= 1, and the sweep the joint posterior ("The sweep").

What S1 builds and what S2 wires. S1 builds every piece its pins and its timing need, as functions on one row with
no sampler around them: the proposal's rates fl(c_k + fl(psi^2 / 2)) with r_1 rounded down; the tail sums and the
remainder's (alpha, beta); K from D's closed form (the K rule below); the K + 1 gamma draws from an ext_rng; the
saddle solve; f and q with their enclosures; the ratio's enclosure; and a step on one row, proposal to decision,
which the timing harness times. S2 wires that step into the sampler: called at the sweep's start from
LogisticResponse::refreshLatents and NBResponse::drawOmega, the per-row rule and the marks deciding which rows
take it, the interval uniform drawn from the chain's own generator, the close-call count, the cache, the
cancel between rows, the moved-r rule, the internal switch, and the R pieces.

The ratio (S1 forms it, S2 uses it). It is evaluated in the tilted, cancellation-free form: log f and log q
directly, each node's exponent formed from the node's offset Delta from the vertex, and the lead x t_0 + log L(t_0)
in double-double ("The tilted, cancellation-free form and its rounding floor"). The untilted form, from PG(b, 0)
and the untilted proposal, put the close-call floor at up to 1e-7 a step at the largest shapes; in plain double
the lead alone reaches 1e-10 far from the mean. q is evaluated at both points each sweep: re-matching the
remainder at psi changes its shape, and matching it once at psi = 0 and tilting is poor (probe tiltq.R: at
b = 64, psi = 20, acceptance 0.66 tilted against 0.9993 re-matched). f is evaluated fresh at the proposal only; the
current point's log f is the cached value moved to the new psi by the exact update

    log f_{b,psi'}(x) = log f_{b,psi}(x) + b [lambda(|psi'|/2) - lambda(|psi|/2)] - (x/2)(psi' - psi)(psi' + psi),

lambda = log cosh, carried in double-double (two double-double exponentials and log1p's, about ten double-double
operations). So a step makes three density evaluations and one update when the row's previous step left a valid
cache entry, and four otherwise; without the cache, always four, which the proof allows ("equivalent").

The cache (S2, built). It saves one of four evaluations, and it costs the double-double update, about 56 bytes a
row per chain, and a broken build and a mutant of its own. It was to be built only if S1's three- and
four-evaluation timings moved b* materially, by a threshold committed in 438de939d before any timing ran (at |psi|
0 or 8, the three-evaluation b* at least 10 percent below the four-evaluation one). S1 read it material (22.9 and
26.0 percent; the saved evaluation is 23 to 33 percent of c_R, log f costing more than log q at small K), and
dec-B636 has the threshold timed with the cache built, so S2 builds it. The lead needs four double-double functions
(exp, log, log1p, sine); S1 also builds and gates the square root, which nothing calls ([S1 as
built](#s1-as-built), call 13). The cache adds only double-double arithmetic over them, and is dec-B606's "cached
density in double-double". The cache is allocated for a chain at its first step, not at creation: 56 bytes a row per
chain is 3.5 times omega and the working response (224 MB at 1e6 rows and 4 chains), and a fit whose rows never step
(whole shapes below the region's shape projection, the route not forced) should pay nothing, so the guarantee for
whole shapes of 64 or less holds in memory too (an agent call; the alternative, allocation where some row could step,
reads the setters' flag at every setter). A cache whose key never matches would draw exactly and cost 23 to 33 percent
of c_R silently, and the constants would be timed on a path the sampler never takes; so a tests/cpp pin, through a
test-only hit counter, checks that a row kept on the route uses the cache on every step after its first. As specified: per row: log f at a point, in double-double, with its enclosure, its refinement level, the point
as an exact double and the (b, psi) it was computed at. It is used only when the point equals the row's omega_i
bit for bit and b is unchanged, and is then moved to the current psi; otherwise it is ignored and the step makes
four evaluations. Keying on (b, psi) alone would be wrong: setData with only the response changed, setState, a
fresh draw by the sum and a larger sampler writing the latents each replace omega_i with (b, psi) unchanged, and a
stale entry would give a wrong ratio silently. The key replaces the invalidation list this plan had (restores,
installShape, setData, cold starts): every read is a valid enclosure whatever the history. It does not hold
log q(omega). After a fresh draw (a marked row, the first sweep, a row the per-row rule moved from the sum, every
negative binomial row after r moved: about 38 percent of steps in the estimated-r cell) a step makes four. The
cache is scratch, never state.

The density (S1). One rule serves f and q at every shape and every x > 0: the trapezoid rule on the parabolic
contour through the saddle point, with an a priori bound proven in the proof ("Density bounds"): the
discretization bound from two edge lines (a few a_+ in (0, rho) and a_- > 0 tried, the line integrals bounded by
cells), truncation by each dropped node's majorant plus a monotone tail, and, for q, the tail from the combined
majorant, since at large K the per-term minima do not decay within reach. rho^2 = max(T_1 - pi^2/4, T_1/2); the
step ladder h in {2^-j, (3/4) 2^-j}, so nodes are exact; evaluation stops when the mathematical bound is below the
rounding radius or stops improving. The split at b = 12, the Talbot contour and its error estimate go. (The
scratch build's Talbot estimate was not a bound: for q at b 8, |psi| 100 to 150 it was wrong by 100 to 200 in log
while estimating 0.04 to 1.) The left series is optional at small x under its start condition; the vertical line
through the saddle is valid at every b but its cost grows like b^-2 at small b, and it is not used.

Rounding is carried rigorously in double precision (absolute plus relative radii, every operation charged, no
first-order step), as the proof's appendix "Rounding" states the rules; the lead and the cached value are in
double-double, with five double-double functions carrying stated error bounds (exp, log, log1p, sine, square
root): dec-B606's option A, no new dependency. Enclosures are intersected across refinement levels, so refining
never widens a value, which subsumes this plan's earlier "refinement never raises the floor". A non-finite value
is undecided, never decided on.

The cheaper certificate (S1). The certificate as first specified (cells with per-term majorants, dropped nodes one
by one, h found by walking the ladder) costs far more than the main sum. The proof ("A cheaper certificate")
proves the pieces of a cheaper one: an aggregated majorant on the edge lines with O(1) work per cell, in closed
form for f; a monotone tail in place of node-by-node truncation; and the step chosen from the bound instead of by
walking the ladder. Not built or measured. S1 builds it with its cell settings fixed before any evaluation,
proves the pieces the proof leaves open (how many cells, how large a J_0) before timing, checks it at the pins,
and then times it.

The cost of a certified step. Term evaluations per row step counted under the certificate as first specified
(the a-priori cascade, which stopped at its first setting everywhere), priced at kernel times in plain double
without the radius bookkeeping (116 ns an f node, 12.6 ns a q node term), so lower estimates; the gammas and saddle
solves are not included. Today's sum timed from the package's own sampler on the same machine. The density part
of a step in microseconds at the mean, in parentheses the main sum alone at the coarsest certified step, which no
certificate can go below:

| b | sum | psi 0 | \|psi\| 8 | \|psi\| 50 | \|psi\| 150 |
|---|---|---|---|---|---|
| 0.2 | none | 62 (35) | 53 (18) | 91 (37) | 323 (189) |
| 1 | 0.14 to 0.16 | 42 (16) | 43 (11) | 88 (23) | 323 (117) |
| 16 | 2.2 to 2.5 | 33 (5.7) | 35 (4.1) | 112 (13) | 358 (51) |
| 64 | 8.7 to 10 | 31 (3.6) | 38 (4.6) | 146 (22) | 535 (67) |
| 1e3 | 136 to 157 | 41 (3.0) | 57 (6.5) | 347 (27) | 1,660 (115) |
| 1e4 | 1,360 to 1,570 | 109 (3.7) | 100 (7.1) | 951 (72) | 5,120 (305) |
| 1e5 | 13,600 to 15,700 | 874 (9.4) | 299 (24) | 3,910 (276) | 24,000 (1,760) |

So the route as first specified breaks even with the sum near b 230 to 270 at psi 0 and 300 to 360 at |psi| 8,
and near 4,100 to 5,300 at |psi| 50, and loses at every shape tested at |psi| 150, where the K + 1 terms of each q
node decide it. Twice the sum's speed, dec-B590's criterion, comes later: near b 490 to 580 at psi 0, 690 to 810 at
|psi| 8 and 16,000 to 24,000 at |psi| 50, never at 150 (log-log interpolation of the table, the sum at 0.136 to
0.157 us a trial; lower estimates, since the table leaves out the gammas, the saddle solves and the bookkeeping).
The main sum alone would reach twice the sum's speed at every whole shape from 1e3 up at |psi| to 50 and from 1e4
at 150: the certificate, not the method, decides where the route pays. The sizing's 3.1 to 3.9 us
at 64 and up, 8.8 at 16 and 7.0 at fractional weights were measured with the uncertified density.

The decision (S2). The enclosure of log r is formed from all four density enclosures plus the rounding of their sum.
The uniform has at least 53 bits, held as the interval [U_-, U_+) its drawn bits determine, with more bits drawn
when the interval meets the enclosure; a 32-bit uniform alone puts a grid of 2.3e-10 under every decision, above the
floor. The bits are formed from the Mersenne-Twister words of the chain's generator, the algorithm every chain is
created with. The step accepts when l_- >= min(0, log U_+), keeps when l_+ <= log U_-, and otherwise refines,
re-evaluating f(omega) only when its cached enclosure is too wide. At the top level a close call keeps the row's old
value and is counted (dec-B606): the count is kept per chain and summed, with the count of route steps beside it,
both read by a sampler accessor, getLatentStepCounts(), on dbartsSampler (R/dbarts.R, through a bridge entry in
src/R_interface_bartcore.cpp), as built a chains-by-four matrix of doubles (steps, rejections, rejection.splits,
close.calls), NULL off logistic and nbinom, and since dec-A665 off multinomial too. It is warned about once. run() warns when its own run's close-call count
is nonzero; bart and bart2, which call run() for burn-in and draws, catch run()'s warning in a calling handler that
adds its count and muffles it, then warn once from the sum and carry the count on the fit, leaving the sampler as it
was, so a user running the kept sampler further is warned by run(); xbart warns per cell. rbart has no Polya-Gamma
family and does neither. No gate can provoke a close call at
the real floor, so a test-only setting inflates every enclosure until close calls occur; the count, report and
warning tests and the count's mutant use it. It is an inflation factor on every radius, a per-chain engine member
set only through an unexported R function, dbarts:::setCloseCallInflation(sampler, factor), over its own bridge
entry, and documented only in the tests that call it. Whether the shipped C header gains a reader of the count, for
packages that build against it, is an ABI event, as dec-B601's accessor was, and an open call to the maintainer at
S2 ([Calls left open](#calls-left-open)). A fresh exact draw in place of an undecided decision stays declined: it
does not keep PG(b, psi) (the proof's exact counterexample, a stationary distribution 0.0108 from the target),
whether a decision resolves depending on the current value, and none exists at fractional shapes.

The floor. At the proof's pins (b 0.2 to 1e5, |psi| to 150, x from 4 standard deviations below the mean to 12
above), in ball arithmetic with the lead in double-double, each log-density's enclosure has radius at most 1.4e-12
and a step is a close call with probability at most 6.2e-12 + 2^(1 - beta), beta the uniform's bits: about one fit
in 1,600 of 10,000 rows by 10,000 sweeps would see one. That is a maximum over the pins, not a bound over every
reachable point, and it is Arb's radius, which an engine following the rounding rules exceeds by a factor not
measured. So S1 measures the engine's own floor at the pins, next to Arb's; the documentation quotes the engine's
measured maximum and nothing before it, and, as recommended ([Calls left open](#calls-left-open)), says the floor
is unmeasured above |psi| 150, outside the pins, where the count still runs (a fractional row can reach there; a
whole-number one takes the sum); S1 does not pass if the floor gives a close-call probability above 2.3e-11
a step, a tenth of a 32-bit grid step (about one fit in 430 of that size). If the gate fails, the build tightens
the evaluator's rounding (compensated node sums, the slack in the rounding bounds) or comes back to the maintainer
before taking B', a second precision level for close calls (dec-B606). The standard is the package's: exact under
perfect arithmetic, as today's sum is; each of the sum's comparisons against a 32-bit uniform can flip with
probability up to about 2^-32, about one draw in 20 to 30 million at a shape of 64, uncounted ("Floating point: the
standard every sampler in the package meets").

The K rule (S1 builds it, S2 applies it per row). A cost choice: with r_1 rounded down every K >= 1 is exact and
uniformly ergodic. The weight f/q has right-tail limit exp(b D(psi, K)), D > 0 in closed form; K is chosen per row
as the smallest with b D <= 0.01. That bounds the tail limit only, not sup f/q, which the rule does not control:
certified lower bounds on sup f/q exceed exp(b D) at small b (1.263 against 1.010 at b 0.3, psi 8, K 1; 35.6 against
28.7 at b 0.2,
|psi| 150). The smallest K, from D in 40-digit arithmetic:

| \|psi\| | b = 0.2 | 1 | 16 | 100 | 1e3 | 1e4 | 1e5 |
|---|---|---|---|---|---|---|---|
| 0 | 1 | 1 | 1 | 2 | 3 | 4 | 6 |
| 8 | 1 | 2 | 3 | 5 | 8 | 12 | 19 |
| 50 | 10 | 14 | 26 | 38 | 60 | 95 | 150 |
| 64 | 13 | 19 | 35 | 51 | 80 | 128 | 202 |
| 100 | 23 | 33 | 59 | 86 | 137 | 217 | 344 |
| 150 | 37 | 54 | 96 | 140 | 223 | 353 | 560 |

The first amendment's 110 to 120 at |psi| 150 came from a truncated sum that underestimated D. At 41 ns a gamma the
proposal's draws alone cost about 23 us a row at the extreme, and q at two points with K + 1 terms per node and
cell adds more (the cost table). The scratch build's cap at 48 broke the rule above b 81 at |psi| 64, 6.1 at 100
and 0.63 at 150. Such |psi| arise in fits near separation, not ordinary ones. S1's tests/cpp pins the rule's K at
every cell of the table above, from D in double against the 40-digit values, so the rule is tested directly and
not only through the cap mutant.

The cancel (S2). Polled between rows only, never inside a row's refinement: a refinement's length depends on
omega_i, so a cancel landing inside it would leave the row unchanged by a rule read from omega_i. Main's RefreshPoll
counts unit draws and polls every 2^16 of them; a stepped row costs 40 to 300 us, about 300 to 2,000 unit draws, so
counted as one it would leave a fit of stepped rows uninterruptible for seconds (about 20 s at fractional rows at
|psi| 150). A stepped row is therefore charged to the poll at its cost in unit-draw equivalents, a constant per
cell of the timing table (an agent call; the alternative, a poll after every stepped row, also costs nothing
measurable on workers, where the poll is a relaxed atomic load, but more on the main thread). On a refresh that
puts rows back one by one, a tests/cpp test cancels from the poll at row j and checks that rows before j hold their
stepped values, rows from j on their old ones bit for bit, with their marks still set.

Two paths on main put every row's latent back at once on a cancel: NBResponse::refreshLatents with r estimated
(previousOmega_ swapped back with r) and the collapsed scale move's undo in chain.hpp (keepCollapsedUndo and
undoCollapsedRescale, on main only). Each then holds rows drawn early in the refresh, marks cleared, given back
their pre-refresh omega. So the marks are snapshotted with the latents on both paths (beside previousOmega_ and in
the move's undo record) and restored with them; the cancel test gains an estimated-r nbinom arm and a move-sweep
arm: every row's omega and mark as before the refresh.

Rejection from the same proposal with a certified bound M on f/q would give independent exact draws, which would
also serve multinomial and fractional-shape rows a setter changed. The proof's explicit bound is finite but useless
(about 1e18 at b 1, psi 0, K 1, against a certified lower bound of 1.07), and no certified sharp bound exists.
Recorded as research, not built.

Where the route keeps the posterior (the proof's sweep, negative binomial, per-row rule, starting values and
multinomial sections, with exact finite-state examples):

- Within a sweep it holds: rows are independent given the trees, and a row's step reads only that row's omega and
  psi.
- Estimated-r nbinom holds under this design's rule: on a sweep where r moved, every row draws fresh and exactly;
  where r stayed, the step applies. psi_i = eta_i - log r, so a moved r changes both the shape and the tilt. r's
  draw never reads omega, so on the event that r stayed the old omega is a draw from its conditional at that r.
  Checked exactly: the rule exact, always applying the step 0.039 from the target in total variation. Its cost: r
  moved on 38 to 49 percent of sweeps at 200 rows and 0.3 to 0.6 percent at 2,000 in the sizing, and each move draws
  every row by the sum. The remedy is an r step that reads omega (a Metropolis step on r given omega), which never
  forces fresh draws; it is also what real dispersion needs, and is recorded for that plan, not built here.
- The per-row choice between the sum and the step keeps each row's conditional when it depends on anything but the
  row's own omega_i; a choice read from omega_i can break it (an exact four-state example: 0.258 in total
  variation, each kernel alone exact). The rule below reads b_i and psi_i, not omega_i.
- Any starting value is valid: a start needs no exact draw, only a chain that converges from it, with convergence
  from a fixed start assumed as for today's sampler.
- A move inside a sweep that integrates the latents out, the collapsed scale move on k, does not hold at a row it
  moves that then takes the step from its pre-move omega: the freshness rule owes that row a fresh draw, and how
  the move meets the route is open ([Setters and marked rows](#setters-and-marked-rows), the move).
- Multinomial does not hold: [`MultinomialForestCombiner::drawForestGlue`](../../src/bartcore/combiner.hpp) draws
  each category's omega as a temporary latent against the current margins just before that category's forest,
  and with persistent latents the forest steps are not invariant for the target the step needs (an exact example:
  0.0061 in total variation). Multinomial keeps the exact sum under every exact setting; an approximate setting,
  being a fresh draw, can serve it. What a forced route on multinomial does is an open call at S5: refuse naming
  the method (recommended) or draw by the sum ([Calls left open](#calls-left-open)).

### The per-row rule

dec-B590 ruled the route at a row whose shape is above 64 or not a whole number, the sum otherwise, the 64 where the
sizing's uncertified route measured twice the sum's speed. This plan then kept twice-speed and timed it by |psi| in
S1. dec-B636 revises the criterion to break-even: at a whole-number row the step is taken where it costs less than
the sum, read on the x86 box in S2 with the cache in place, on a grid finer than S1's between 64 and 1,000 trials,
fixed as constants in the code, never below 64; a fractional row always takes the step. The guarantee stands: a
fit whose shapes are all whole numbers of 64 or less draws as the build before it.

The rule's shape (an agent call under dec-B636's words "where it costs less"). S1's timings show the step cheaper
than the sum above a crossover at |psi| 0 and 8 (log-interpolated, about 327 and 300 trials) but only in a band at
|psi| 50 (c_R / c_S 1.44 at 1e3, 0.92 at 1e4 and 3.60 at 1e5, so cheaper between about 6,400 and 11,600), and
nowhere at 150, the proposal's K + 1 terms entering every cell bound as b grows. So the rule is a region, not one
threshold per |psi|, read as the literal break-even: log(c_R / c_S) is interpolated bilinearly in (log b, |psi|)
between the timed grid points, and at a whole-number row the step is taken if and only if b_i > 64 and the
interpolated value at (b_i, |psi_i|) is negative; the sum otherwise. The interpolation's coefficients are fixed
constants in the code, so the rule is machine-independent. Alternatives: requiring every bracketing grid corner to
agree, a margin dec-B636 dropped (on S2's grid it gives up a whole cell at every edge, costs not near equal across a
cell, up to about 1.7 times across one 2.5-fold cell at |psi| 50, and it would erase the |psi| 50 band, which holds
one grid point); or a single b* per |psi| with the step everywhere above it, which would send rows at |psi| 50 and
b 1e5 to a step 3.6 times dearer than the sum. At |psi_i| above the grid (150) a whole row takes the sum; at b_i
above the measured shapes, see below. The rule reads b_i and psi_i, never omega_i, with psi_i from this sweep's fits
after the collapsed scale move and the per-sweep hook (a stale psi correlates with omega beyond the current trees)
([The exact accept-or-keep route](#the-exact-accept-or-keep-route), where the route keeps the posterior). When S2
lands, the maintainer is told that the region has an upper edge (the step dearer again at large b for moderate
|psi|), since dec-B636 was shown one crossover per |psi|.

Shapes above the measured range (an agent call). Main caps counts, trials and their products at 1e6 (dec-B202), so a
whole row at b in (1e5, 1e6] is reachable in S2, and S1's pins, floor and timing stop at 1e5. The floor grows with
b: 1.37e-12, 3.25e-12 and 9.52e-12 at b 1e3, 1e4 and 1e5 (psi 0), 2.4 to 2.9 times a decade, which extrapolates to
about 2.8e-11 at 1e6, past the 2.3e-11 gate (extrapolated, not run). So S2 extends the reference script, the pins,
the floor gate and the timing grid to b 1e6, main's reach; if the floor gate fails there, dec-B606's path applies:
tighten the rounding (the likely first remedy) or come back to the maintainer before B'. Above the measured range a
whole row takes the sum and a fractional row (which has no sum; reachable after S3 as a real weight times trials)
takes the step with its close calls counted. S5's removal of the cap (dec-B740) keeps that rule, the projection
warning covering the sum's cost, and the help's caveat on the floor reads "unmeasured above |psi| 150 or above
shape 1e6". The alternative, the sum at every whole b above 1e5 with nothing extended, gives up the route where it
pays most (c_R / c_S 0.007 at b 1e5, psi 0) for every count between 1e5 and main's cap.

S2's timing (dec-B636). The harness S1 built ([S1 as built](#s1-as-built)), on the x86 box, quiet, one core, at S2's
tip with the cache built, with the shipped flags (-O2, no -march=native), since the constants serve every user. c_R
is now the stationary mean: the time per step of a running chain of steps at fixed (b, psi), started from an exact
draw (at a fractional b, from the end of a burn-in of steps), so it carries the real mix of accepts, keeps, cache
hits and refinement levels; per-z costs at z in {-3, 0, 3} and the four-evaluation cost of a row's first step after
a sum draw are reported beside it, as is the acceptance per cell (dec-B585 sizes by effective draws per second, and
the step's acceptance fell to 0.86 in S1's cases). Agent calls; the alternatives, the maximum over three fixed z and
the four-evaluation cost as in S1, each lean the crossover toward the sum, which dec-B636 dropped. The grid: b in
{64, 96, 128, 192, 256, 384, 512, 768, 1e3} as ruled, and, where S1 found the band and beyond, b in {2e3, 5e3, 1e4,
2e4, 5e4, 1e5, 2e5, 5e5, 1e6}; |psi| in {0, 2, 4, 8, 16, 32, 50, 75, 100, 150}; about 2 core-hours (a running
chain per cell; the cells at |psi| 100 and 150 above 1e5 short, a step costing up to seconds). The table and the
region go to benchmarks/README.md with the commit timed, and the constants into the code. If a fix round touches
the step or the wiring, the timing is rerun. What S1's grid showed is no longer a gate: S1's timing gate passed and
the threshold is ruled.

S1's timing gate, as planned (a record; it passed on 2026-11-07 and dec-B636 replaced its criterion). S1 times, on the x86 bench box, quiet, one core (arm64 reported, not used: the constants are fixed
in the code for every user, and dec-B590's 64 was set on that box), the route's per-row cost c_R(b, psi) and the
sum's c_S(b) at |psi| in {0, 8, 50, 150} and b in {0.2, 1, 2.5, 16, 64, 1e3, 1e4, 1e5} (0.2 and 2.5 for the
fractional-shape budget). c_R is the four-evaluation cost of a step (no valid cache entry): the density part with
its bookkeeping, the saddle solves and the K + 1 gammas, the maximum over z in {-3, 0, 3}; the three-evaluation
figure, with the update, is reported beside it and decides only whether the cache is built. So b* is decided from
S1's timings alone, with no share of steps or of rows the rule moves to estimate from fits, and errs toward the sum,
as dec-B590 did. The timed b*(|psi|) is the smallest whole b where the route measures at least twice the sum's
speed, c_R <= c_S / 2, log-interpolated between grid points and rounded up, and the rule's b* is the larger of that
and 64; at each |psi_i| the rule takes the larger b* of the bracketing grid points; b* is infinite where the route
never reaches twice the sum's speed and at every |psi_i| above 150, so a whole-number row takes the sum there (a
fractional row has no sum and takes the step at any |psi_i|; the proof's note gave
break-even, c_R <= c_S, its item 8; this plan keeps the ruling's criterion). The gate passes if the timed b* <= 1e3
at |psi| <= 8, where the sizing's binomial and negative binomial cells lie. Under twice-speed the proof's counts
give about 490 to 580 at psi 0 and 690 to 810 at |psi| 8 (break-even, 230 to 360): the gate passes on them by a
factor of about 1.2 to 2, a thinner margin than break-even's 3 to 4, and the counts are lower estimates, so whether
the gate passes likely turns on the cheaper certificate. If it fails, the step has no case at whole-number shapes
and S1 goes back to the maintainer before S2. Fractional shapes have no sum to fall back on and keep the route
whatever it costs; no inexact fallback is introduced. If c_R there exceeds 70 us a row step, ten times the sizing's
figure, S1 reports the cells that do (in the proof's counts, |psi| >= 50) for the help of real weights.

psi_i moves every sweep, so a row near the region's edge moves between the sum and the step, starting each stepped
sweep after a sum draw with no valid cache entry, at the four-evaluation cost reported beside c_R; the rule's table
is fixed constants in the code, so which draws a seed produces does not depend on the machine.

### Setters and marked rows

The latents-first constraint: an accept-or-keep latent is exact for a larger sampler that integrates it out only
where it is a fresh draw from its current conditional, so every row whose conditional a setter or a restore moved
since the last sweep is marked and drawn at the start of the next sweep, its mark cleared only after that draw. The
rows marked: every row for setOffset, setForestBasis, setResponse, setData, setModel's shape and setState; the
moved rows for setPredictor; the changed rows for setWeights and setActiveRows; rows changed inside the per-sweep
hook included; every row of a chain whose offset the C API's chain view sets. The setters themselves draw nothing. setSigma, in the latents-first list, is left out: sigma is
fixed at 1 on these families, so it moves no row's conditional.

The marks do not exist on main, where every active row is drawn every sweep; S2a builds them (split from S2 after the critique). Per row, per chain:
set by setOffset, setForestBasis, setResponse, setData, setModel's shape and setState (every row), setPredictor
(the moved rows), setWeights and setActiveRows (the changed rows), inside the per-sweep hook included; the C API's
per-chain setOffset on the sweep hook's chain view (threaded-chains, landed on main 2026-12-09: it copies a new
offset into that chain's own, on the worker that owns the chain, without passing through the sampler's setOffset)
marks every row of its chain, and a sampler-wide offset that puts every chain back on one offset marks every row of
every chain; copied with the sampler; in its state only where a draw can read them (dec-B980); each cleared only after the row's draw, so a cancel leaves it
set, and restored with the latents where a cancel restores them all (the cancel, above). Tests in tests/cpp pin
each of these: after each setter, the set of marked rows equals the list above for it (every row, the moved rows,
the changed rows), inside the per-sweep hook as well; a copied sampler carries its original's marks; a cancel
before a marked row's draw leaves its mark set, and the next sweep draws it. Because a list-equality test is blind
to a setter missing from the list, one test also checks behavior: on a threaded run with whole shapes in the step's
reach and the route forced, after the chain view's setOffset every row of that chain is drawn by the sum at the next
sweep (its route-step count zero for that sweep) while another chain's rows step.

So the separate exact path this plan had for setters is one branch at the sweep's start (S2): a marked row at any
shape takes dec-B954's rule with the step removed, a fresh draw: the mean draw or region (I)'s rejection draw where
they apply, else the sum of floor(b) units plus the fraction's rejection draw (dec-A581 call 1, ratified by the maintainer 2026-12-16; dec-B607's
first form stepped a marked fractional row from its installed value). The order changes no sizing number. A larger
sampler that changes the offset every sweep marks every row every sweep, so its fit draws fresh at every row
throughout and the route's speed does not reach it; an approximate setting does.

The proof ("Setters, marked rows and the two contracts") separates two kinds of larger sampler. One updates its
own unknowns from their conditional given the latents, reading getLatents: every setter is then exact where the
choice between a fresh draw and the step at each row does not depend on that row's latent. The rows such a
sampler changes, or whether it changes any, can depend on the latents, and then the rows left to the step are a
selection on their own latent, which two referees found not exact where the step runs (dec-B962). So a sampler
changed between sweeps draws every row fresh at every sweep from then on, by default; a setting turns this off,
and the marks rule then serves the sampler whose changes do not depend on the latents. The other integrates the latents out and does not read them: it
is exact with fresh draws at changed rows, and the step at a changed fractional row leaves a small bias (in the
proof's exact example, a stationary distribution 0.0154 from the target in total variation). Only a fresh draw
corrects that, and every changed row is drawn fresh (dec-A581 call 1, ratified by the maintainer 2026-12-16), so the bias does not arise. A
larger sampler that has updates of both kinds is exact when, between two runs, those that read the latents come
first, and not in general otherwise: S3's engine review measured an intercept's mean of 0.73 to 0.76 where 1.115 is
exact, with membership drawn before an intercept that reads the latents. An update that reads the latents while targeting the
conditional without them is not exact in any order, fresh draws or not.

The freshness rule and the collapsed scale move (S2; the branch open to the maintainer). The rule (Context;
dec-A472's held text, applied here with one correction below): a step that moves a row's conditional between latent
draws, a setter or a move inside a sweep, owes that row an exact fresh draw before anything reads its latent. A
setter meets it by marking the row. The collapsed scale move on k (src/bartcore/chain.hpp on main), run in every
logistic fit that draws k, on a quarter of sweeps (a coin independent of the state), multiplies the occupied leaves
by a factor drawn with the latents integrated out, before the sweep's
[`drawAugmentation`](../../src/bartcore/chain.hpp); it is a step of the second kind above, so a row it moves that
then takes the step from its pre-move omega loses the joint target. Logistic, binomial and hazard.logistic fits
meet it with count weights or trials in the step's reach or fractional weights (dec-B619 keeps those fits in the
move's reach). nbinom does not meet it on main today, but a negative binomial half of the move was built in scratch
for nbinom-default-study, so the mechanism is family-neutral: a move inside a sweep marks rows (or declines) through
the response's marks, not through anything logistic-specific.

Correction to the held text: it says declining "depends on the weights alone". Under dec-B636's region whether a
row takes the step reads |psi_i|, which the move changes, and a decline keeps the posterior only if it reads what
the move leaves invariant (on main every decline of the move reads only such quantities). So a decline reads the
shapes and the method setting, both invariant, never psi or omega: whether a row could take the step at some psi.
That is the route forced (S2's internal switch, S5's door and every S2 exactness gate force it at any shape), a
fractional shape, or a whole shape at or above the region's shape projection, the smallest lower edge of the region
over the |psi| grid (about 300 by S1's timings, S2's grid to fix it); a whole shape below it never takes the step.
"Above 64" would be looser than invariance needs and would take the move from fits whose counts of 65 to about 300
never touch the route. The decline is a guard inside the move's applicability test, consuming no generator draw as
main's guards do, read from a flag the setters keep (rows in the likelihood only), not from a scan of the rows each
sweep.

Options, for the maintainer with dec-B623's look at the move's pricing (k-move-pricing, which decides whether 1.0-0
keeps the move, dec-B624 and dec-B904):

- (a) On a sweep the move takes, every row is marked. Exact: every marked row, whole or fractional, is drawn fresh
  by dec-B954's rule with the step removed on move sweeps, even with the route forced, so the move need not decline
  at fractional shapes (dec-A581 call 1, ratified by the maintainer 2026-12-16; S2 builds it so). Narrows no ruling: every count-weighted,
  binomial, hazard.logistic and fractional-weight fit keeps the move (dec-B619 intact). Cost: at large shapes the
  sum on a quarter of sweeps caps the route's gain near 4 times (at b 1e4, |psi| 0, from about 31 to 3.6 times, S1's
  timings). About 40 lines.
- (b) The move declines in any fit where a row could take the step (the route forced, a fractional shape, or a
  whole shape at or above the region's shape projection). Exact, the route's speed kept whole; count-weighted and
  binomial fits with any count at or above about 300, and fractional-weight fits, lose the move. Revises dec-B619,
  so it needs a ruling. About 20 lines on (a)'s marks.
- (c) A scale move conditional on the latents in place of the collapsed one for such fits: exact with the step and
  needing no fresh draw, as a latent-reading update is; a new kernel, not proven or priced, likely mixing worse
  since the latents pin the scale the collapsed move frees; k-move-pricing's to judge, not sized here.

S2 does not wait on pricing: it builds (a), which narrows no ruling and uses the marks S2a builds anyway, as the
interim, and the branch is put to the maintainer again before the feature merges (an agent call; the alternative,
holding S2's freshness work until pricing reports, has no date, dec-B624's report being open).

Whichever is ruled, S2 carries the rule's gates: a tests/cpp pin that the sweep's draw after the move gives every
row the move reached an exact fresh draw (or that the move declined where the branch says it must), a mutant that
lets an unmarked row keep its pre-move omega and, under (b), a mutant whose decline reads the shapes alone and not
the method setting; and, since a pin checks the build against this specification and cannot find a wrong
specification, main's exact gate for the move (probit-k-scale-exact.R, on main) run under the route (S2's gates).

dec-B607 takes every setter at fractional shapes and documents this (S3). The help of setOffset, setPredictor,
setForestBasis, setResponse, setWeights, setActiveRows, setModel, setData and setState, and of getLatents, says:
changing data mid-chain is exact when the larger sampler updates its own unknowns from their conditional given the
latents or integrates them out (every changed row is drawn fresh, dec-A581 call 1, ratified by the maintainer 2026-12-16, so the first form's small
bias at changed fractional rows goes, and from a change on every row is drawn fresh at every sweep, dec-B962); when it
does both between two runs, the updates that read the latents come first, since after the other kind getLatents
returns old values until the next run (the proof's Theorem setters (d) and (e), which the setting does not replace); and
an update that reads the latents while targeting the conditional without them is not exact in any order. The help
of dbartsSampler's 'Changing data between sweeps' states the setting freshLatentsAfterChange, its cost by shape,
and when off is safe: when nothing the larger sampler draws depends on the latents, or when they play no part in
whether it calls a setter and values drawn using them go only to setOffset, setResponse and setData, which reach every
row (dec-B973; a setState that declines reaches none), the updates in the order above either way. Measured on the laptop
(shipped build, one tree, rows at log-odds near 0): a fresh draw costs 160 ns per unit of shape, 18 times the step at
shape 3,000 and 110 times at 30,000 with the leaf scale fixed; with it drawn, as by default, the collapsed rescaling
move already draws every row fresh on a quarter to a third of sweeps, and a sweep's latents take 2.6 and 4.5 times as
long.

Rows that enter the fit. The proof's result for the latent-reading sampler holds for a fixed set of rows: when the
active set is among the larger sampler's unknowns, the target defines omega only on the active rows, so a move that
brings row j in cannot condition on omega_j. An inactive row keeps its last omega, stale while the trees move (the
engine skips it). At whole-number weights the returning row is marked and drawn fresh, exact for a sampler that
integrates the latents out; for one that reads them, where the step runs, only with every row drawn fresh
(dec-B962). At a
fractional weight, two independent referees found (dec-B591; their reports land with the proof in
docs/design/approximate-draws-proof/, and the second checked by an exact finite-state example and against the
engine on main):

- A row setData adds, and a weight moving from 0 to a value the larger sampler draws, start from a value the step
  forgets only over sweeps: exact under neither kind of larger sampler until then (in the second referee's exact
  example, an activity update with the latents integrated out sits 0.0058 from the target in total variation). The
  help says so, and such a sampler keeps whole-number weights on those rows. A drawn weight would need the ratio of
  two PG(b, 0) densities, a density evaluation. Since dec-A581 call 1 (ratified by the maintainer 2026-12-16) both
  rows are marked (setData marks every row, setWeights the changed ones) and drawn fresh, so this caveat goes.
- Superseded by dec-B962 for the help, kept as the record: setActiveRows reactivating a row was proven exact for a
  latent-reading sampler on a pseudo-prior extension of the target (Carlin and Chib 1995) by the two referees, for
  a chain that steps every active row from its value, a returning row included, and carries no marks. The build
  draws a returning row fresh and steps the rows that stayed, whose staying the update chose from their own omega;
  two later referees found that chain not invariant where the step runs. With every row drawn fresh after a change
  the extension is invariant again, but the route mixes at a rate that falls off exponentially in b_j |psi_j|, and
  the help drops it for membership with the latents integrated out. The route as proven: each inactive row carries omega_j ~ g_j = PG(b_j, 0), b_j its
  shape when active, which does not depend on the trees, so the tree step is unchanged (the empty-leaf rule counts
  rows regardless of the mask), the frozen omega is invariant, and the target is the extension's marginal. Such a
  sampler updates each row's activity from its conditional given every row's omega, the stale ones included, with
  the active factor over the inactive one: for a logistic or hazard.logistic row, 2^(-b_j)
  exp(kappa_j psi_j - omega_j psi_j^2 / 2) with b_j = w_j and kappa_j = w_j (y_j - 1/2), the engine's y_j in
  [0, 1]; for a binomial row the same times the caller's C(n_j, k_j)^(w_j), which the engine never carries; for an
  nbinom row b_j = y_j + r, kappa_j = (y_j - r) / 2, psi_j = eta_j - log r, times
  Gamma(y_j + r) / (Gamma(r) y_j!). psi_j is getFitsWithoutOffset's value (fits are kept at inactive rows) plus the
  caller's offset; omega_j is getLatents' (which returns the stale value at an inactive row). No engine cost while
  inactive omega are never touched, as today; setState carries them. A row inactive from creation holds its cold
  value, not a draw from g_j: a start effect, not a loss of invariance.
- On nbinom the route needs r fixed: with r estimated, g_j depends on r, the r conditional gains a factor from each
  inactive row that the engine's r step ignores, and the route is not exact. With whole-number counts and r every
  shape is whole and fresh draws already make reactivation exact. The help says so.
- A weight toggled between 0 and a fixed w_j takes the same route only if weight 0 skips the latent draw as the
  mask does. On main it does (read 2026-12-11: a row of count 0 is out of the likelihood, consumes no variate and
  keeps its last omega, in LogisticResponse and NBResponse), so the help includes the toggle; S3's pseudo-prior
  tinytest runs one toggled row.

Under dec-B962 the help carries the membership step with the latents integrated out, in a three-line example; a
tinytest checks its log odds against the row's log-likelihood and runs the toggle through weight 0 on a logistic and
an nbinom fit (r fixed). The help adds that membership is drawn after any update that reads the latents, and that a
likelihood of its own for a row that is out is subtracted from the log odds. The proof, when it moves
into the tree in S1, gains the scope note on its result for latent-reading samplers: "for a fixed set of rows; an
activity change at a fractional shape is covered only on the pseudo-prior extension". The setActiveRows help's
sentence that "a caller that draws the mask from the fit with the latents integrated out ... need not call
setResponse" describes the inexact pattern at fractional shapes; S3 rewrites it.

setData (S3). On main, setData calls the response's cold start, which resets every row's omega to w/4 (nbinom
(y + r)/4) and clears the mask, so a step after setData would start from a cold value at every fractional row,
persisting rows included, and dec-B607's "served by the step from their installed values" would not hold. Since
dec-A581 call 1, ratified by the maintainer 2026-12-16, no such step happens: setData marks every row and every marked row is drawn fresh, so the
kept omega below is a starting value only, not needed for exactness. S3
realizes the ruling's words: setData keeps each persisting row's omega when the row count is unchanged (rows
matched by position), and cold-starts only the rows it adds, or every row when the count changes. At whole-number
shapes the marked rows are drawn fresh anyway, so no current draw moves. This revises dec-A263's internal call
that setData starts the latents as creation does, for the latents alone (dec-B589's kept parameters stand). A test
pins it: after setData with the same row count, a fractional row's omega equals the one before, and a whole-number
fit's draws are unchanged.

The example (S3), in the help page on running the sampler inside a larger one (man/dbarts-embedding.Rd), pointed
to from getLatents and the setters: a logistic random-intercept sampler with groups g and intercepts u_g ~ N(0, tau^2), tau fixed. Each
iteration runs one sweep, reads omega = getLatents() and the trees' fit f = getFitsWithoutOffset(), draws each u_g
from its Gaussian conditional given the latents and the fit,

    v_g = 1 / (1 / tau^2 + sum_{i in g} omega_i),   u_g ~ N(v_g sum_{i in g} (kappa_i - omega_i f_i), v_g),

kappa_i = w_i (y_i - 1/2) (w_i (y_i - n_i / 2) for binomial rows), and installs u through setOffset. It runs at
fractional weights. The tools exist on main.

The example's gate (S3). The check that fits is an exact posterior, not a joint-distribution check as
[geweke-mc.R](../../benchmarks/R/geweke-mc.R) runs it: that check draws y from its model given the parameters, and
0/1 responses under fractional weights have no such model (a fractional weight is a power of the likelihood). Nor
is the example's own posterior computable: its intercepts are continuous and cross leaves, so quadrature costs
(grid size)^G times the gate's per-leaf integrals, infeasible past one group. The exact gate for an outer step
through setOffset (benchmarks/R/outer-step-exact.R on main, from the latents-first plan: one tree on an enumerated
tree space, an offset gamma v with gamma on a grid, leaves and k by quadrature, long-run quantities by batch-means
z) already has the example's shape in its logistic-conditional arm, a latent-reading outer step through setOffset,
differing only in the conditional (a discrete grid). Its logistic-conditional and logistic-integrated arms gain
fractional-weight variants, w fixed and uniform on (0.2, 0.8): about 20 changed lines (w times the log-likelihood
in the exact posterior, kappa = w (y - 1/2) in the conditional). The fractional logistic-conditional arm must pass.
Broken arms: a mutant build whose marked fractional rows keep the old omega with probability 1/2 and otherwise take
the step must fail under the outer step that integrates the latents out and must pass under the one that reads
them; and the conditional arm reading latents saved before the sweep must fail. Since dec-A581 call 1, ratified by the maintainer 2026-12-16, the
real build draws every changed row fresh, so both fractional arms must pass (no real step runs under the outer step,
and the arm that reported its |z| for a "small bias" goes). The example itself is run by R CMD check and by a
tinytest at fractional weights that checks it runs with every row drawn fresh (a route-step count of
getLatentStepCounts() of 0 and a positive rejection-and-split count) and reads the close-call count. Its exactness is the
outer-step gate's fractional arms' job, not the tinytest's: at whole-number weights setOffset marks every row every
sweep, so a run forced to the route and one forced to the sum both draw by the sum and a comparison of them has no
power. Compute: 32 rows at 40 to 90 us a row step is 1.3 to 2.9 ms a sweep, 20 to 50 minutes an arm in quick
mode against about 35 seconds today; five arm runs, 1.7 to 4.2 core-hours.

### Real shapes

The route works at any real b > 0 given the density, which S1 supplies at every x > 0. That is the exact draw
dec-B568 waits on, within sweeps and from a starting value. A fresh exact draw at a fractional shape is another
matter: none is published below 1, and WPS's alternate sampler above 1 rests on Conjecture 8. So, under every
exact setting:

- Real weights on logistic, binomial and hazard.logistic are taken at creation, and every between-sweep setter and
  setState is taken (dec-B607), the rows they mark drawn fresh by dec-B954's rule with the step removed
  (dec-A581 call 1, ratified by the maintainer 2026-12-16), and every row drawn fresh at every sweep once the sampler
  is changed between sweeps (dec-B962): exact for either kind of larger sampler, and for one with updates of both kinds
  that takes those that read the latents first ([Setters and marked rows](#setters-and-marked-rows)); with that setting off, for one whose changes do not depend on the latents.
  A starting point is served by the step as a cold start is. A forced sum at fractional weights has no draw; what
  it does is an open call at S5, refusing naming the method (recommended) or quietly taking the route
  ([Calls left open](#calls-left-open)). dbartsDrawLatents takes fractional weights, each row a fresh draw by the
  fit's own rule, and a weight of 0, whose latent is 0 with no draw (dec-B979). The fresh draw at fractional shapes is dec-B954's, which S2 built; no bound on the proposal and
  no transport of the distribution functions was needed.
- At fractional shapes the step is the only exact draw, and costly: under the certificate as first specified, 40 to
  90 us a row step at |psi| <= 50 and about 320 at 150, against the sizing's 7. S1 measures it; its cells above
  70 us go into the help of real weights.
- Integer plus fraction (PG(n + f) is PG(n) plus an independent PG(f)) would send only shapes below 1 to the
  route. Not taken: it is exact only with the fraction's latent kept as its own chain state (saved states,
  restores, copies), and the density must be certified below 1 regardless, which also covers 1 to 12.
- Real negative binomial dispersion (TODO negbin-real-dispersion) needs a fresh draw whenever r moves, so it needs
  either that rejection draw or an r step that reads omega; its own plan decides. Not in this build.

## The sizing, as run

Run 2026-11-03 on a scratch build carrying every survivor behind an environment switch (970 changed lines,
never lands; its density uncertified, with the defects found). Its route costs are those of that density; the
certified costs are above, and S1 retimes them. Timing: an x86-64 Linux box, one core, seconds per sweep, minimum
over 5 alternating rounds; median round-to-round spread 0.4 percent, 95th percentile 2.2; load at or below 1.32.
Effective draws: the laptop, 2 chains of 2,500 kept sweeps, rank-normalized bulk ESS of f(x_i) and of the
probability and tail ESS of a 5 percent quantile (Vehtari et al. 2021), on 8 cells; ten seeds of one arm in three
cells for the spread. Compute 1.6 core-hours.

| family | rows | trees | shape per row | arms |
|---|---|---|---|---|
| logistic with binomial rows | 200, 2,000 | 75, 200 | 16, 64, 256, 1e3, 1e4, 1e5 (the sum to 1e4 at 2,000 rows), and SIDS-like spread (lognormal, median 2,000) | sum, route, series 1, 5, 10, gamma, normal |
| logistic with real weights | 2,000 | 75 | uniform on (0.2, 0.8) and on (1.2, 3) | route, series 1, 5, 10, 20, gamma, normal |
| nbinom, fixed r = 1e3 | 200, 2,000 | 75 | counts mean 10 and 1e3 | sum, route, series 1, 5, 10, gamma, normal |
| nbinom, estimated r | 200, 2,000 | 75 | counts mean 20 and 1e3 | sum, route (fresh on r moves), series 1, 5, 10, gamma, normal |
| multinomial, 3 categories | 200 | 75 | 1e3 trials | sum, series 1, 5, 10, gamma, normal |

Costs measured:

- The sum: about 0.13 us per trial per row.
- The scratch route: 3.1 to 3.9 us a row at shapes of 64 and up (about two density passes a step at 17 to 21
  nodes, the Newton solve and K + 1 gammas); 8.8 at 16; about 7.0 at fractional weights; 6.2 to 7.7 at estimated-r
  nbinom with counts near 20; 48 at 200 rows with counts near 1,000, where r moved on 38 percent of sweeps.
  Acceptance 0.9998 to 1.0000 on every logistic and nbinom cell, 0.9936 and 0.9977 at the two real-weight cells.
- Everything else a sweep does: 0.13 to 0.40 us a row at 75 trees, 0.5 to 1.0 at 200 trees and in multinomial.
- Scratch route against sum: the sum 3.2 to 4.0 times faster at 16 trials; the route 1.9 to 2.1 times faster at
  64, 31 to 38 at 1,000, 300 to 350 at 10,000.

Effective draws per sweep, smallest of the three quantities (always the fitted value's bulk ESS), min to max over
arms: logit 200/75/16 0.30 to 0.34; 200/75/1000 0.010 to 0.016; 200/200/1e4 0.039 to 0.049; 2000/75/256 0.0023
to 0.0047; SIDS-like at 2,000 rows 0.0010 to 0.0013; multinomial 0.013 to 0.018; estimated-r nbinom 200/75/20
0.26 to 0.28; real weights low 0.55 to 0.57. They do not differ between arms beyond Monte Carlo error, so the
rule's ratios are ratios of time per sweep. The limit of that finding: a single run separates two arms only when
they differ by 1.57 to 1.73 times on the smallest quantity (the ten-seed spread), far above the 1.25 bar; the
support is theory (the latent touches the trees' mixing only through its own error) and the two high-ESS cells,
where the arms sit within 14 and 5 percent in no consistent order by accuracy
(scratch/apx-rev/probes ess-power.R).

The rule, stated before the run: a survivor is built if, in at least one cell, its effective draws per second
are at least 1.25 times those of every survivor at least as accurate (exact, series 20, 10, 5, 1, gamma,
normal). Applied per survivor (the review recomputed it; median-of-rounds times change no verdict):

| survivor | largest ratio against every better survivor | cells passing | built |
|---|---|---|---|
| sum | 4.00 against the route (2,000 rows, 75 trees, 16 trials); 1.80 to 2.24 at nbinom counts near 20 | 6 | yes (kept regardless: multinomial, marked rows, the augmentation door) |
| route | 2.0 at 64 trials; 31 to 38 at 1e3; 3,170 at 1e5; the only exact draw at real weights | 28 | yes |
| series 20 | 5.84 to 5.86 against the route (real weights) | 2 of 2 | yes, for real weights |
| series 10 | 2.2 to 6.9 against the exact draw on logistic; 58 at nbinom estimated r, 200 rows, 1e3; 173 against the sum in multinomial | 39 of 39 | yes |
| series 5 | 1.48 (real weights); 1.33 to 1.40 at 2,000 rows, 75 trees; 1.13 to 1.22 at 200 trees | 23 | yes |
| series 1 | 1.64 (real weights high); 1.46 to 1.47 at 2,000 rows, 75 trees; 1.12 to 1.22 at 200 trees | 25 | yes |
| gamma | 1.17 | 0 | no |
| normal | 1.18 | 0 | no |

Under the certified route the route's own row changes (it wins in fewer cells, and only S1's timing says which),
and the approximations' ratios against it grow; no survivor's verdict turns on it, since every approximate
survivor already passed against the uncertified route, and the route stays the only exact draw at real weights.

Limits of the verdict:

- Trees: the grid has 75 and 200. With fewer trees the latent is a larger share of the sweep. Scaling the other
  work by the tree count (arithmetic, not measured), at 2,000 rows the gamma would pass against series 1 below
  about 30 to 50 trees and the normal against the gamma below about 17 to 48 (drop-threshold.R). Dropping them
  holds for 75 trees and up; a timing check at 2,000 rows with 25 and 50 trees precedes S4 (step 13).
- Series 5 and 1 clear the bar by 6 to 18 percent, robust to timing noise, but only at 75 trees (they fail at
  200) and at the cost of R's gamma generator: halving its cost would bring them to about 1.26 (arithmetic).
- ESS at 2,000 rows with large shapes: 5 to 23 effective draws per 5,000 sweeps, BART itself mixing slowly
  there, so those cells rest on the timing and the equality above.
- The real-weights cell with weights 1.2 to 3 on 0/1 responses drifted outward over thousands of sweeps; the
  exact sum at weight 2 and the sum on every row entered twice drift alike, so it is the model (weight 2 is the
  duplicated-rows posterior), not the sampler (drift-rev.R). The first round, before the drift, was used.
- No joint-distribution check at real weights (0/1 responses have no generative model under fractional weights);
  moments, KS against the integrated density and the posterior-mean comparison (0.57027 against 0.57021 to 0.57036
  for the approximations) stand in.
- Not run: arm64 timing, a faster gamma generator, real-r nbinom.
- The scratch route is biased in a band no sizing cell entered (b about 2 to 12 with |psi| of 80 or more: the
  mean 0.6 to 0.9 percent high at b 8 and 11.5, z 11.5 to 22; route-onset.R, route-b2.R, re-run 2026-11-05),
  from its uncertified q. Across 63 cells outside the band (b 0.2 to 1,000, psi 0 to 150) every |z| was 2.62 or
  less and the smallest KS p 0.015 (route-check.R). Its density is replaced by S1's.

## What is built

Tiers by [Process by risk](README.md#process-by-risk). Everything ships in 1.0-0 (dec-B592); the setting's shape is
dec-B593's.

| slice | content | tier | lines | agent-hours |
|---|---|---|---|---|
| S1 | the certified PG density, f and q, at every x > 0 for every reachable (b, psi): the parabolic contour through the saddle with its a priori bound; the tilted, cancellation-free form; the lead in double-double with five double-double functions with bounds (four needed by the lead, cache or not); rounding carried rigorously; the proposal's pieces on one row (rates with r_1 rounded down, tail sums and (alpha, beta), K from D's closed form with its table test, the K + 1 gammas, the saddle solve) and a step on one row, enough for the pins and the timing; q from those rates; the cheaper certificate, its settings fixed before any evaluation and its open pieces proven before timing and checked by an independent referee before the timing gate is read; pins against reference tables generated in Arb and checked in (tests/cpp cannot call Arb); the double-double functions' gate; the floor gate; the timing harness, the timing gate on the x86 box and b*, the cache's materiality read against the threshold this plan fixes; the proof's source, scripts and referee reports moved into docs/design/approximate-draws-proof/ with a README and a requirements list, its setter passages brought up to the rulings, and the design note | engine, neutral | 2,130 planned; about 3,620 built (1.7 times) | 29.5 planned |
| S2a | the per-row marks, family-neutral, at every setter and restore of the list, the C API's per-chain setOffset included; copied with the sampler, never state, cleared only after the row's draw; snapshotted and restored with the latents on the two paths that restore every row; their tests (each setter's mark set, a behavioral test on a threaded run, copies, cancels, the two restore paths). Nothing reads them until S2 wires the step, so no draw moves | engine, neutral (one review that runs mutants, as S1 took), landing first on the branch | 420 | 6.5 |
| S2 | S1's step wired in at the sweep's start through LogisticResponse (logistic, binomial rows and hazard.logistic, on main's count and trials loop) and NBResponse (fixed- and estimated-r nbinom, psi_i = eta_i - log r, count weights); marked rows at whole shapes by the sum; the threaded behavioral test S2a leaves to it (after the chain view's setOffset on one chain, that chain's route-step count zero for the next sweep while another chain's rows step); the cache keyed on the point, allocated at a chain's first step, with its hit-count test (dec-B636); the break-even timing on the x86 box with the cache built, a running chain of steps per cell on the finer grid to b 1e6, and the region's interpolated constants (dec-B636); pins and the floor gate extended to b 1e6; the rule above the measured range; the moved-r rule; the K rule applied per row; the decision on enclosures with an interval uniform of at least 53 bits from the Mersenne-Twister words; close calls kept, counted per chain beside the route steps, read by getLatentStepCounts(), warned once (by run(), or by bart and bart2 from the summed count, run()'s own warnings muffled by a handler) and carried on their fits, with the test-only setting that provokes them; the cancel between rows, a stepped row charged to the poll at its cost, with its test; the setting's engine side and an internal R switch forcing the method, ahead of S5's door; the joint-distribution harnesses for logistic at unit weights, logistic with binomial rows and fixed- and estimated-r nbinom; the single-tree exact posterior with count weights and with binomial rows; the collapsed scale move's exact gate under the route; the automatic rule's arms and table test; simulation-based calibration's logistic and binomial arms, in CI; an equivalence scenario of logistic rows with whole count weights in the region; the freshness rule's pin and mutants and (a) for the collapsed scale move as the interim, re-ruled before merge; the math-library test; the rule for a current point log f cannot decide and the capped-K proposal, as calls 28 and 29 are ruled (in the figures as (b), about 80 lines and 1.5 hours; (b'), recommended, about 20 lines and 0.5 hours more; the bounds' proof and referee besides, 3 to 5 hours before S2) | engine, shifting where selected, with a small R piece for the count, the warning and the switch | 1,960 | 30.5 |
| S3 | real weights under the route on logistic, binomial, hazard.logistic; every setter and setState taken at fractional shapes, marked rows drawn fresh by S2's rule (dec-A581 call 1, ratified by the maintainer 2026-12-16); setData keeping each persisting row's omega at an unchanged row count, with its test; the help passage of the setters and getLatents, with the clause on rows that enter the fit, the pseudo-prior route with its two-line example and the example's tinytest (r fixed on nbinom, one row toggled through weight 0), and the setActiveRows sentence on integrated-out masks rewritten; the example, its tinytest at fractional weights and the outer-step gate's fractional arms; an equivalence scenario at fractional weights; added by dec-B962 (about 450 lines, 6 hours): every row drawn fresh at every sweep once the sampler is changed between sweeps, dbartsControl's freshLatentsAfterChange turning it off, the help's pseudo-prior route replaced by membership with the latents integrated out, the proof's Theorems sweep, rule and setters (a) corrected, and an exact gate of both states | engine plus R surface | 520 | 12 |
| S4 | the series as an approximate method for all PG families including multinomial, its terms chosen per row from the tolerance by a table computed once by inversion (0 terms, the gamma, at the loose end); the normal only if step 13's check passes it; the design note's section for it | engine, posterior-changing where selected | 300 | 6 |
| S5 | the setting at the doors users reach: the method by name, NULL the automatic rule, and a separate tolerance read only by the approximate method (dec-B593), the names put to the maintainer with the three calls below; what a forced route on multinomial and a forced sum at fractional weights do, as those calls are ruled (sized as refusals by name); dec-B740's one-time warning naming the projected sweep time in place of the count cap (board item count-time-warning), read from the route's and the sum's per-row costs, multinomial totals included and the negative binomial count's limit with them, since the table it sized is gone (dec-B1068), with its tests and help; help quoting the engine's measured floor, unmeasured above \|psi\| 150, and the close-call count; NEWS; dec-B591's teensy vignette if S1 leaves the route a case worth motivating | R surface | 640 | 10 |

The sizing, revised 2026-12-11 and again after the blind critique of that amendment. S1 overran: about 3,620
written lines against 2,130 planned, 1.7 times (the engine headers 2,386 alone; the referee's and the review's fix
rounds added tests and charges the plan had not foreseen), besides the 3,174-line generated table. The figures below
are estimates on the same basis as S1's, so read them against that ratio: S2a to S5 come to about 3,840 lines and 65
agent-hours, about 6,500 lines if they overrun as S1 did. Each figure is the sum of its items:

- S2a, the marks, 420 lines and 6.5 hours, split from S2 so a draw-neutral slice lands and is reviewed first: the
  marks (about 250 lines, 4 hours) and their mark, copy and cancel tests (about 80 lines, 1 hour), both moved from
  S2; the snapshot and restore on the two all-row restore paths with their test arms (about 30 lines, 0.5 hours);
  the chain view's setOffset and the sampler-wide reset, with the behavioral test on a threaded run (about 60 lines,
  1 hour).
- S2, 1,960 lines and 30.5 hours (was 1,510 and 21.5 without the cache before 2026-12-11, then 1,930 and 29 with the
  marks). From 1,930 and 29: the marks and their tests to S2a (330 lines, 5 hours less), leaving 1,600 and 24.
  Added: probit-k-scale-exact.R's logistic arms under the route (about 20 lines, 0.5 hours); pins, floor and grid to
  b 1e6 and the rule above the measured range (about 40 lines, 1 hour); the interpolated region (about 10 lines);
  the running-chain timing (about 30 lines, 0.5 hours); the automatic rule's edge scale, arms and table test (about
  80 lines, 1.5 hours); the cache's hit counter and allocation at first step (about 30 lines, 0.5 hours); call 29's
  acceptance and timing report (about 10 lines); the poll's charge for stepped rows (about 20 lines, 0.5 hours); the
  math-library test, unsized before (about 120 lines, 2 hours). 1,600 + 20 + 40 + 10 + 30 + 80 + 30 + 10 + 20 + 120 =
  1,960 lines; 24 + 0.5 + 1 + 0.5 + 1.5 + 0.5 + 0.5 + 2 = 30.5 hours. Its items from the first 2026-12-11 revision
  stand: the cache (100, 1.5), the break-even timing (50, 1), the binomial arms (100, 1), the freshness rule (90,
  1.5; (a) as the interim), calls 28 and 29 under (b) (80, 1.5; (b'), now recommended, about 20 lines and 0.5 hours more; 0 under (a)),
  the rebase's wiring (0, 1).
  Besides S2: call 28's bound below shape 1 and its rounding (and the lower bound, if (b') is ruled), proven and
  refereed before S2 builds it, about 3 to 5 hours.
- S3, 520 lines and 12 hours (was 630 and 13): the binomial arms to S2 (100 lines, 1 hour less); the edit of the
  landed frequency-weights plan withdrawn (about 10 lines). The toggle through weight 0 joins the pseudo-prior
  tinytest within its 30 lines.
- S4, 300 lines and 6 hours, unchanged.
- S5, 640 lines and 10 hours (was 500 and 8): the cap message's correction out (about 10 lines); dec-B740's
  warning in, about 40 to 80 lines of projection and warning by the ruling's estimate, with the bridge's refusals
  removed and their tests and help reworked, about 150 lines and 2 hours in all, a first-sweep measurement included
  if the maintainer rules that basis.

Totals for S2a to S5: 420 + 1,960 + 520 + 300 + 640 = 3,840 lines; 6.5 + 30.5 + 12 + 6 + 10 = 65 hours. With S1 as
built, about 7,460 written lines; at S1's ratio for the rest, about 10,100. Under (a) for calls 28 and 29, 80 lines
and 1.5 hours fewer and no proof.

The sizing as re-audited after the conformance check, kept as the record: about 5,070 written lines and 78 agent-hours without the cache,
5,170 and 79.5 with it, against the second amendment's 5,000 and 76 (with the cache), the critic's 4,450 and 69
and the previous 3,700 and 56. Per slice, each figure the sum of the items it lists:

- S1, 2,130 lines and 29.5 hours (second amendment 1,950 and 27; critic 1,800 and 26; previously 1,500 and 20).
  Added to the previous: the double-double functions' gate against 200-digit references (about 100 lines, 1 hour);
  the reference tables generated in Arb and checked in (about 200 lines, generated, no hours of their own); the
  independent referee of S1's own proofs (3 hours); the design note (about 150 lines) and the proof's move with its
  README, requirements list and the setter passages brought up to the rulings (3 hours with the note; the TeX,
  scripts and reports, about 2,000 lines, copied rather than written, are not counted); the proposal's pieces moved
  from S2 (about 150 lines, 2 hours); the K table test (about 30 lines, 0.5 hours). 1,500 + 100 + 200 + 150 + 150 +
  30 = 2,130 lines; 20 + 1 + 3 + 3 + 2 + 0.5 = 29.5 hours. The timing gate is simpler, its cost decided from S1's
  measurements alone. The critic's figure omits the design note and the move.
- S2, 1,510 lines and 21.5 hours without the cache (second amendment 1,750 and 24 with it, whose items summed to
  1,760 and 24.5; critic 1,450 and 22). From the previous 1,000 lines and 15 hours: the cache out (100 lines, 1.5
  hours, conditional) and the proposal's pieces moved to S1 (150 lines, 2 hours), leaving 750 and 11.5. Added: the
  marks (about 250 lines, 4 hours); the joint-distribution harnesses for logistic at unit weights and the two nbinom
  arms (about 250 lines, 2 hours; the binomial arm moves to S3); the test-only setting, the accessor and the fit
  fields (about 100 lines, 1.5 hours); the internal switch and the equivalence scenario under its oracle (about 60
  lines, 1 hour); the warning-once flag (about 20 lines, 0.5 hours); the mark, copy and cancel tests (about 80
  lines, 1 hour). 750 + 250 + 250 + 100 + 60 + 20 + 80 = 1,510 lines; 11.5 + 4 + 2 + 1.5 + 1 + 0.5 + 1 = 21.5 hours.
- S3, 630 lines and 13 hours (second amendment 500 and 11; previously 450 and 8; the critic gave no figure). From
  the previous 450 lines and 8 hours: the quadrature arms go (about 130 lines, 1.5 hours less); the 20-line
  fractional arms, the mutant arms, the tinytest, the fractional equivalence scenario and the frequency-weights edit
  (about 80 lines, 1 hour); setData keeping omega at persisting rows with its test (about 50 lines, 1.5 hours); the
  pseudo-prior help passage and example and the setActiveRows rewrite (about 50 lines, 1 hour); the outer-step
  gate's longer runs, 20 to 50 minutes an arm against 35 seconds (1 hour); the binomial arms moved from S2 (about
  100 lines, 1 hour); the pseudo-prior example's tinytest (about 30 lines, 0.5 hours). 450 - 130 + 80 + 50 + 50 +
  100 + 30 = 630 lines; 8 - 1.5 + 1 + 1.5 + 1 + 1 + 1 + 0.5 = 13 hours. The two referees' checks are done and not
  counted here.
- S4, 300 lines and 6 hours, unchanged; a tolerance separate from the name costs as the single overloaded setting
  did.
- S5, 500 lines and 8 hours (previously 450 and 7): the two forced-method calls (sized as refusals by name), the
  cap message and the floor's caveat.

Totals: 2,130 + 1,510 + 630 + 300 + 500 = 5,070 lines; 29.5 + 21.5 + 13 + 6 + 8 = 78 hours; with the cache, 5,170
and 79.5.

The defaults study is not sized here.

Compute per gate, one core unless named; about 2.3 core-hours in S1 (spent), minutes in S2a, about 10 in S2, 3.7
to 6.2 in S3 and 0.7 before and in S4, about 17 to 20 locally, and about 20 in CI (revised 2026-12-11: the binomial
arms' 0.7 moved from S3 to S2; S2's break-even timing about 2, not 0.3, its grid being 540 cells of running chains
against S1's 96 points; the move's exact gate under the route about 1; the references to b 1e6 about 1; the
automatic rule's arms about 0.5):

| slice | gate | compute |
|---|---|---|
| S1 | reference tables for the pins and the double-double functions (Arb, offline; q at K up to 560 is the slow part) | about 2 core-hours |
| S1 | pins, floor gate, double-double gate in tests/cpp | minutes |
| S1 | timing gate on the x86 box: 96 points of (b, psi, z), both methods | about 0.3 core-hours |
| S2 | joint-distribution checks, three arms (logistic at unit weights, fixed- and estimated-r nbinom) at quick size (300 chains of 100 refreshes, 3 sweeps between, about 100 rows at 40 us a row step under the forced route): about 10 minutes an arm; the five broken builds again, each a build | about 1.5 core-hours |
| S2 | KS cells, 84 cells of 1e5 steps each, dominated by the 48 cells at \|psi\| 80 and up at 0.3 to 1.7 ms a step | about 1 core-hour |
| S2 | the single-tree exact posterior with logistic rows of whole count weight b under the forced route | about 0.5 core-hours |
| S2 | the binomial arms (moved from S3): the joint-distribution check (about 10 minutes, with its control) and the single-tree exact posterior | about 0.7 core-hours |
| S2 | break-even timing on the x86 box with the cache built, a running chain per cell, the finer grid to b 1e6 (dec-B636) | about 2 core-hours |
| S2 | the collapsed scale move's exact gate, logistic arms under the route | about 1 core-hour |
| S2 | reference tables for the pins and floor at b 2e5 to 1e6 (Arb, offline) | about 1 core-hour |
| S2 | the automatic rule's arms (binomial joint-distribution and single-tree, edge scaled) | about 0.5 core-hours |
| S2 | simulation-based calibration under the forced route, logistic at unit weights and binomial rows: at its default 150 rows, about 6 ms a sweep, some 20 core-hours at the logistic arm's size; CI's scheduled run, not a local gate, its size set in S2 so both arms together stay near that | about 20 core-hours, in CI |
| S2, S3 | the engine tier's battery and the exact gates, quick | about 2 core-hours each |
| S3 | outer-step gate, five arm runs at fractional weights in quick mode, 20 to 50 minutes each | 1.7 to 4.2 core-hours |
| S4 | the table of terms by inversion, and TV per row in tests/cpp | about 0.5 core-hours |
| before S4 | step 13's timing at 25 and 50 trees | about 0.2 core-hours |

S1's design, for its builder (the proof's sections hold the mathematics; what follows fixes what would otherwise
be asked):

- Files. The evaluator is header-only in src/bartcore/pgdensity.hpp, namespace bartcore, beside the other engine
  headers and reached through the same include from src/R_interface_bartcore.cpp; double-double lives in its own
  header, src/bartcore/ddouble.hpp (the type, its arithmetic and the five functions). Header-only, so neither
  src/Makevars.in, the *.win files nor configure change; tests/cpp/Makefile's SOURCES gains test_pgdensity.cpp.
  Nothing in inst/include changes in S1.
- The API, as one row's functions with no sampler around them: a proposal built from (b, psi) holding the rates
  (r_1 rounded down), K, and the remainder's (alpha, beta); its draw from an ext_rng (K + 1 gammas); log f(x) and
  log q(x) each returned as an enclosure at a requested refinement level; and the one-row step, proposal to
  decision, given the current point and a uniform source. Function and member names are build details.
- The enclosure is a midpoint-radius pair of doubles: the value lies in [mid - rad, mid + rad], the radius an
  absolute bound on the log density's error that carries every rounding charged; a non-finite midpoint or radius
  is undecided. Enclosures from successive levels are intersected. The lead is a double-double midpoint with its
  own radius, folded into the enclosure.
- The pin grid, the proof's: log f at b in {0.2, 0.5, 1, 2.5, 8, 16, 64, 1e3, 1e4, 1e5} by |psi| in {0, 8, 50,
  100, 150} by z in {-4, -2, -1, 0, 0.5, 1.5, 3, 5, 8, 12} (500 pins); log q at the rule's K from the sampler's
  own rates at b in {0.2, 2.5, 64, 1e3, 1e4} by |psi| in {8, 150} by z in {-4, 0.5, 12} (30 pins), against the
  reference independent of the contour. z means x = E + z sd, the PG(b, psi) mean and standard deviation in closed
  form; where E + z sd is not positive, x = E / 20. The timing's z in {-3, 0, 3} means the same.
- The reference tables: a script added to docs/design/approximate-draws-proof/scripts, built on refs.py and
  pins2.py and run in the requirements list's environment, writes tests/cpp/pgdensity_refs.inc, C arrays of
  hex-float doubles: per pin (b, psi, x, K) and Arb's midpoint and radius of the log density, and for the
  double-double gate the argument and its 200-digit value rounded to a double-double. The file's header names the
  command that regenerated it; it is checked in, and tests/cpp is not shipped (.Rbuildignore).
- The double-double gate's ranges: the arguments the lead's formula gives its five functions over the pins'
  (b, psi) and x from 4 sd below the mean to 12 above: the square root of W_0 = (psi/2)^2 + t_0/2; exp(-2a) and
  log1p of it, a from 0 to the largest sqrt(W_0); log1p(t_0 / mu_j) over the rates; the sine of pi/2 - v with v in
  (0, pi/2), and the log of it. S1 derives the bounds of each range from the saddle's reach and writes them as
  constants in the test; each function's stated bound is a relative error of at most 2^-100 over its range (the
  proof's assumption A2'), and the test reports the largest error found on a grid of each range.
- The floor's map: per pin (b, psi), the step floor is 2 (2 max_z rad_f + 2 max_z rad_q) + 2^(1 - beta) (the proof's
  "Decisions taken are exact": twice the half-width of log r, the sum of four radii, plus the uniform's grain),
  computed from the engine's own radii; the gate is its maximum over the pins at most 2.3e-11, beta = 53.
- The cheaper certificate's starting settings: the edge lines at L10, one line each side at a_+ = a_- = rho/2 with
  10 to 40 cells and no splitting (the setting the proof's counts reached the floor with at every point), then L32
  (two lines each side, 32 cells, two levels of splitting) and the default only where L10 does not reach the floor;
  J_0 the smallest set containing every term with A_j < 4u^2 (Lemma "Aggregated majorant on a line"), enlarged
  where the monotone tail's condition S < 4x fails, the node-by-node truncation kept where it still fails. What S1
  proves before timing is how many cells and how large a J_0 these need over the reachable (b, psi, x).
- The timing harness lives in benchmarks/kernels (its Makefile gains the target), a C++ driver including the
  engine headers and linking src/external/random.c, timing the one-row step and the sum's
  ext_rng_simulatePolyaGamma loop in one process; its results and the b* table go to benchmarks/README.md with the
  commit timed and the commit of this plan that fixes the materiality threshold.
- The K table test, the pins, the floor and the double-double gates run from tests/cpp/test_pgdensity.cpp.

Gates for S1:
- pins in tests/cpp: at every pin the enclosure contains an independent reference, over b in [0.2, 1e5],
  |psi| <= 150 and x from 4 standard deviations below the mean to 12 above, the far tails the proposal visits, with
  the proposal at the rule's K from the sampler's own rates; for q one reference independent of the parabolic
  contour (the vertical line at large total shape, Moschopoulos's series where the largest rate times x is small);
  the cheaper certificate checked at the same pins; the references are tables generated in Arb and checked in;
- the five double-double functions against checked-in references at 200 digits over their reachable ranges, the
  largest error reported against the stated bound (the proof assumes at most 2^-100, unproven for any library); a
  breach fails S1;
- S1's own proofs (the cheaper certificate's cells and J_0) checked by an independent referee before the timing gate
  is read (dec-B591);
- the floor gate: the engine's radius at every pin reported next to Arb's; the step floor it implies at most
  2.3e-11; on failure the rounding tightened, or back to the maintainer before B';
- the timing gate of [The per-row rule](#the-per-row-rule), on the x86 box: the timed b* <= 1e3 at |psi| <= 8, or
  back to the maintainer before S2; the fractional-shape cells above 70 us reported; the three-evaluation figures
  against the materiality threshold fixed in [The exact accept-or-keep route](#the-exact-accept-or-keep-route) (the
  cache), deciding the cache, the record citing the plan commit that fixes it;
- the K rule's K at every cell of the K table, from D in double against the 40-digit values;
- the engine tier's battery, sanitizers on tests/cpp included; S1 changes no R code, so of the lint and
  doc-freshness workflows' checks it runs tools/check-doc-freshness.R (its docs land), and lintr, air and the
  codoc and Windows-drift checks only if it touches R/, man/ or the *.win files; S2 on run them all.

Gates for S2 and S3 (exactness), each with the exact sum as control, passing first. Every gate but the automatic
rule's arms (below) forces the method to the route through S2's internal switch: at b 16, say, the rule picks the
sum. Main has whole-number count
weights and binomial rows since frequency-weights landed (2026-11-08), and a 0/1 response under a count weight
above 1 has no generative model (weight w is w copies of one outcome), so S2's joint-distribution and calibration
arms run logistic at unit weights with the route forced (the step is exact at every b > 0), logistic with binomial
rows, whose trials give large shapes and a generative model, and nbinom (revised 2026-12-11: the binomial arms
were S3's while frequency-weights was unlanded).
- joint-distribution check (Geweke 2004), extended from [geweke-mc.R](../../benchmarks/R/geweke-mc.R) (gaussian
  only) to logistic at unit weights, logistic with binomial rows and fixed- and estimated-r nbinom (S2):
  the successive-conditional arm runs m >= 3
  sweeps between refreshes of y, with the method forced to the route, so sweeps 2 to m take the step from a
  sum-drawn or stepped omega (a refresh through setResponse marks every row, so with one sweep between refreshes the
  check would never run the step); broken builds, each shown to fail: the step applied after r moved, the point
  match removed (b alone), q tilted from psi = 0, a marked whole-number row taking the step
  in place of a fresh draw, the per-row choice read from omega_i;
- two-sample KS of the route's omega at fixed (b, psi) against the exact sum (an independent reference at
  fractional b), and moments to the third cumulant, on b in {0.2, 0.5, 1, 2, 2.5, 4, 8, 11.5, 12.5, 16, 64, 1e3}
  by |psi| in {0, 8, 50, 80, 100, 120, 150}, with the close-call count zero in every cell; a broken build with q on
  the scratch build's uncertified contour must fail at b 8, |psi| 100 and b 2.5, |psi| 150;
- the exact single-tree posterior of [logistic-reference.R](../../benchmarks/R/logistic-reference.R) part 1
  with logistic rows of whole count weight b, the posterior's log-likelihood w times a row's, and with
  binomial rows (S2);
- the collapsed scale move's exact gate (S2): probit-k-scale-exact.R's logistic arms on main (pure, mixed and
  counts; k ~ chi(1.5, 2), the move on) under the forced route, since geweke-mc.R and logistic-reference.R fix k and
  the move never runs in them; the freshness mutant and, under (b), the decline-on-shapes-only mutant must fail it;
  about 20 lines and 1 core-hour (its logistic arms take 18 minutes on arm64 today, longer under the route);
- the automatic rule (S2): a test-only scale on the region's constants moves its edge into a fixture's (b, psi)
  range; the binomial joint-distribution arm and the single-tree binomial posterior run once under the automatic
  rule with rows straddling the edge, so the rule's psi, the switches between sum and step and the cache's
  invalidation at each switch run against an exact target, and the omega-reading mutant fails there; the move's gate
  above gains one counts arm in the region under the automatic rule; a tests/cpp table test pins the rule: the 64
  floor, each grid point and between, fractional rows always stepping, |psi| above the grid, b above the measured
  range, and non-finite psi;
- simulation-based calibration through [sbc.R](../../benchmarks/R/sbc.R)'s logistic machinery, logistic at unit
  weights and binomial rows (S2), its exact arm passing first; run in CI on its schedule, sized against its
  compute (below); it fixes k, so the move's coverage is the gate above;
- marks, in tests/cpp (S2): after each setter the marked set equals the plan's list for it, inside the per-sweep
  hook as well; a copied sampler carries its marks; a cancel before a marked row's draw leaves the mark set and the
  next sweep draws the row; a cancel at the poll before row j leaves rows j on bit for bit unchanged, and on the two
  paths that restore every row (estimated-r nbinom, a move sweep) every row's omega and mark as before the refresh
  ([The exact accept-or-keep route](#the-exact-accept-or-keep-route), the cancel); the chain view's setOffset on a
  threaded run, checked by behavior as well as by the list ([Setters and marked rows](#setters-and-marked-rows));
  the cache's hit counter (the cache);
- the uniform's words (S2): the route asserts that the chain's generator is the Mersenne Twister before it takes
  words from it, as only that algorithm's uniform is a 32-bit word times 2^-32 (a user-supplied uniform is not),
  with a test that another generator is refused;
- the freshness rule (S2, whichever branch is ruled for the collapsed scale move): in tests/cpp, on a logistic
  fit with drawn k and rows in the route's reach, every row the move reached holds an exact fresh draw after the
  sweep's draw, or the move declined where the branch says it must; a mutant letting an unmarked row keep its
  pre-move omega fails it ([Setters and marked rows](#setters-and-marked-rows), the move);
- no row stuck (S2; calls 28 and 29, under (b) or (b') as ruled): a fractional row whose omega setState puts past
  log f's decided range moves within a few sweeps, at b 0.5 (omega 1e5; keeps there are not certified under either
  option, so its close calls are counted and few) and, under (b'), at b 2.5 (omega 1e5) with no close call; a fractional row whose omega setState puts
  below 1e-6 of its mean, beyond the reach S1 checked, is reported (decided or stuck), since neither bound of call
  28 certifies an accept there; a fractional row at |psi| 1e5 and 1e6 steps on a proposal at the capped K, its close
  calls counted, its acceptance and time per step reported, and the cap (1,024, or smaller if it accepts as well) set
  from them; mutants: the bound's (4/pi)^b factor dropped, the rule off,
  the cap applied to a K the rule found;
- the math library (S2): a cheap test of the S1 note's (A2s) in its weaker form, every function it names: exp,
  expm1, log, log1p, sinh, cosh, tanh and atan2 within 2^-51 relative at normal results, sin and cos within 2^-51
  absolutely at arguments up to the evaluator's, sin on |x| <= 1/2 and cos and tan on [0, pi/2 - 2^-15] within
  2^-51 relative, against references at 200 digits, and, if call 28's bound is built, log-gamma through
  misc_logGamma (on main) within the bound its proof assumes; run on every CI platform, Windows included: the check-standard
  matrix through a tinytest, since tests/cpp does not run on Windows; about 120 lines (a bridge entry, the
  references, the tinytest) and 2 hours. A platform that fails it fails CI and S2 does not land: the charges are
  re-derived for that library's measured error and refereed, or, if no bound can be stated, whether the route is
  refused on that platform goes to the maintainer;
- pins and floor to b 1e6 (S2; [The per-row rule](#the-per-row-rule), shapes above the measured range): the
  reference script's grid extended, the f and q pins and the floor gate at b 2e5 to 1e6, the floor at most 2.3e-11
  or dec-B606's path;
- S3: the outer-step gate's fractional arms and the mutant arms, both fractional arms passing with every changed
  row drawn fresh (these carry the example's exactness); the example's tinytest at fractional weights, the
  route-step count 0, the rejection-and-split count positive and the close-call count read; the pseudo-prior example's tinytest, its log factor
  against an independent computation; setData's test, a fractional row's omega unchanged after setData at the same
  row count and a whole-number fit's draws unchanged ([Setters and marked rows](#setters-and-marked-rows)); a large
  shape drop, a fractional row at b 4e4 + 0.5 run for some sweeps and then set to 0.5 by setWeights, so its omega
  (near 1e4) lands past log f's decided range: the row moves within a few sweeps, its omega then below 10, its
  close calls counted and few (call 28 under (b) or (b'); under (a), the count growing and the row unmoved, as
  built);
- close calls: under the test-only setting that inflates every enclosure, the count, its report on the sampler and
  the fits, and the warning, each tested, the warnings counted with withCallingHandlers: bart2 and bart each warn
  exactly once a fit (rbart has no Polya-Gamma family), and a user's run() of a sampler, a fit's kept one included, warns once a run;
- RNG and baselines: S2 is bitwise on every current baseline (checked 2026-11-06 at the branch's base: no
  scenario's shapes reach 64; logistic weights are 1 to 3, the nbinom counts small; the four snapshot files are
  probit, gaussian and xbart; to be checked again on main at S2's start, which has added frequency-weights'
  scenarios since); S2 adds an equivalence scenario of logistic rows with whole count weights in the region drawn by the route and S3 one at
  fractional weights, each recorded
  with its oracle under the baselines MANIFEST's rule P17;
- the engine tier's battery: tests/cpp, full tinytest, sanitizers on tests/cpp and the R-loaded path, R CMD
  check, the arm64 snapshots, bench-sampler.R compare on a quiet machine (maintainer-run) for the hot path; and,
  since the fit carries the close-call count, the exact gates the workflow lists, quick;
- mutants: the review runs the mutation battery's anchors plus mutants of the accept comparison, the K rule (a
  cap at 48), a non-finite ratio decided on, the cache's point match, the moved-r branch, the
  marked-row branch, a mark cleared before the row's draw, the per-row rule, the freshness rule (above) and the close-call count (with power under the test-only setting).

S4's gates: its TV per row against inversion in tests/cpp, the chosen K meeting the tolerance at every grid cell of
the screen's table and between; the exact gates stay on exact settings.

## The defaults study, after the build (outline)

It runs before 1.0-0, right after the build (dec-B592), and 1.0-0 ships the default it derives; dec-B590's rule
holds only for the development builds between. It measures, on fits shaped like users' and on real covariates
with real trials, each built setting's effective draws per second and, for the approximate ones, their effect on
what users read: coverage and width of 90 and 95 percent intervals for probabilities, rates and contrasts, RMSE and
bias, against exact posteriors (the one-parameter toy by quadrature, the single-tree enumeration) and
semi-synthetic truths, at equal running time. Its fractional-weight cells use fractional counts with proportions,
or weights below 1, never 0/1 responses at weights above 1: weight 2 on a 0/1 row is the posterior of that row
entered twice, which drifts toward separation under any sampler. It covers small shapes and |psi| to 50 at least,
where the approximations are least accurate, and tree counts below 75. Choosing among exact settings changes no
posterior and is a speed finding. Making an approximate setting a default is a change users' results carry, and
comes as a short research report under the studies standard (dec-B559): at most 5 pages, readable alone, two
referees first.

## Decision

The three open calls this plan put are ruled, and the threshold S1 brought back (dec-B636). Their records stay here, in short; the ledger entries carry the
options and the maintainer's words.

### Open call 1: the default until the defaults study

Ruled, dec-B590 (2026-11-05): per row, the route where the shape is above 64 or not a whole number, the sum
otherwise; the route takes this place only once proven (dec-B591) and its gates pass. The options as put: (a) that
rule, recommended; (b) the sum wherever it can draw, the route by setting and for fractional shapes; (c) the
approximation above a shape. Its criterion, twice the sum's speed, was revised by dec-B636 (2026-11-07) to
break-even, timed in S2 with the cache built on a finer grid, by |psi| as well as by shape, never below 64 ([The
per-row rule](#the-per-row-rule)); the per-row form, the guarantee for shapes of 64 or less, the fractional rows
and the forcing setting stand.

### Open call 2: what ships in 1.0-0

Ruled, dec-B592 (2026-11-05): everything, the approximate settings opt-in and documented as approximate, revising
dec-B14's 1.0 clause; the defaults study runs before 1.0-0, right after the build, and 1.0-0 ships its default.
The options as put: (a) the exact pieces in 1.0-0, the approximate settings after; (b) everything, recommended;
(c) nothing from this arc.

### Open call 3: the setting's shape

Ruled, dec-B593 (2026-11-05): the method by name (the exact sum, the exact accept-or-keep route, the approximate
series), NULL the automatic rule, and a separate tolerance, the target total variation per draw, read only by an
approximate method and ignored under the exact ones, as base R ignores approx's f under "linear". The names are
settled at the build. The options as put: (a) names only at one fixed accuracy; (b) names plus the number of terms;
(c) one setting taking a name or a number, first recommended; (d) a name and a tolerance, the revised
recommendation. S5 proposes the names and the tolerance's default (the plan's figure: 1e-6 total variation per
draw, between the 5- and 10-term series at shape 16).

### The proof's two questions

Ruled, dec-B606 (2026-11-06): what exact means in floating point, as the proof's option A
([The exact accept-or-keep route](#the-exact-accept-or-keep-route), the decision and the floor). Ruled, dec-B607
(2026-11-06): what the setters do at fractional shapes, every setter taken with the help passage and the example
([Setters and marked rows](#setters-and-marked-rows)); the planned refusals are dropped.

### Calls left open

To the maintainer, each when its evidence exists:

- Before S2 (the decision message is drafted): calls 28 and 29, what a row does when the route cannot move it
  ([S1 as built](#s1-as-built), the second fix round, calls 28 and 29). Options: (a) keep the row's value, every
  step a counted close call, as built; (b) free both rows exactly, a certified upper bound on f past log f's decided
  range (28; keeps there stay counted close calls) and a proposal at a capped K (29); (b') both freed with a
  two-sided bound for shape 1 and up (the critique's Bernoulli lower bound, f_0(x) >= (4/pi)^b g(x) (1 - max(b - 1,
  1) b / (2 pi^2 x))), certifying keeps as well, so close calls past the edge fall to about the bound's width,
  recommended (it supersedes the earlier recommendation of (b)); (c) the capped K only (29), the row past the edge kept as built (28); (d) accept the proposal
  outright past the edge, inexact. A fresh draw is not an option: none exists at a fractional shape, where the
  stuck rows are. The upper bound is loose only to the left of the mean (by up to 18.5 in log at b 8, 2 to 3 sd
  left) and tight past the right edge where it is consulted (1e-5 in log at b 2, 5.4e-4 at b 16; the critique's
  Monte Carlo on the exact identity, rerun 2026-12-11). Not covered by either bound: an omega setState puts below
  1e-6 of the mean, if log f is undecided there (S2's test reports it).
- With k-move-pricing's results (dec-B623's look at its step 2), before S2 builds the freshness rule: how the
  collapsed scale move meets the route. Options: (a) mark every row on the move's sweeps and decline the move at
  fractional shapes; (b) decline the move wherever a shape is above 64 or not whole, narrowing dec-B619; (c) a scale
  move conditional on the latents for such fits, unproven and unpriced ([Setters and marked rows](#setters-and-marked-rows),
  the move). (a) narrows no ruling and (b) revises dec-B619; S2 builds (a) as the interim and the branch comes back
  before the feature merges. No final recommendation here: it turns on what pricing finds the move is worth.
- At S2: whether the shipped C header, dbarts.h, gains a reader of the close-call count, for packages that build
  against it. An ABI event, as dec-B601's accessor was; level-shift-capi, in flight, also edits dbarts.h, so the
  two events are best taken together. Recommendation: yes, named as the header's other readers are, since a consumer
  running chains through the C API otherwise sees no close call at all.
- At S5, with the setting's names and the tolerance's default (dec-B593), five smaller calls, each with its
  recommendation:
  - a forced route on multinomial, which has no exact route: refuse, naming the method (recommended), against
    quietly drawing by the sum;
  - a forced sum at fractional weights, which has no draw: refuse, naming the method (recommended), against
    quietly taking the route;
  - the help saying the floor is unmeasured above |psi| 150 or above shape 1e6, outside the pins, where the count
    still runs: say so (recommended);
  - dec-B740's warning, its basis: project at the offset (psi from the cold start), project the worst case over
    psi, or measure the first sweep and warn with its projection (recommended: it reads the route's real cost on
    the user's machine, where a row's cost under the region depends on psi, 0.09 ms at b 1e5, |psi| 0 against 15 ms
    at |psi| 50, and the constants are one x86 box's); and its threshold, which the ruling's "when it is long"
    leaves open, proposed at S5 against what other fitters warn at;
  - the names of getLatentStepCounts() and of the fit's close-call field, provisional from S2 until this naming
    call.

Ruled since and closed here: the threshold's dependence on |psi| (dec-B636, break-even); S1's timing gate (passed,
b* 645 and 628 at |psi| 0 and 8) and its floor gate (passed, 9.52e-12 against 2.3e-11), neither failing; dec-B202's
cap message, replaced by dec-B740's warning, which S5 builds.

Left to the build, with the evidence named:

- The cache: built (S1 read it material; dec-B636 times the threshold with it).
- The rule's shape under dec-B636 (a region, log(c_R / c_S) interpolated between timed points), S2's c_R (the
  running chain's mean time per step), its grid, the rule above the measured range, the poll's charge for a stepped
  row and the cache's allocation at first step ([The per-row rule](#the-per-row-rule)): agent calls.
- dec-B591's vignette is the agents' judgment by its own words; decided once S1's timings show where the route
  pays, and written in S5 if it does.

Checks by independent referees (dec-B591), before the step they gate: S1's own proofs, before its timing gate is
read. The pseudo-prior route for rows that re-enter at fractional weights is checked by two referees and proven for
the chain they modeled, which is not the build's (dec-B962). Call 28's bound on f past its decided range, if ruled, before S2 builds it: for shape 1 and up it is
stated and checked by the S1 review; below shape 1 only a direction exists (the remainder split at x / 2), and its
evaluation needs log-gamma (misc_logGamma on main) and an outward rounding, neither yet stated.

The 53-bit uniform formed from the Mersenne-Twister words is a build detail, not a call.

## Constraints

- No package code from the sizing lands; slices follow their tier.
- Until the defaults study, a fit whose shapes are all whole numbers of 64 or less draws as the build before it:
  the step is never taken at a whole shape of 64 or less (dec-B590, dec-B636).
- A decline of the collapsed scale move reads only what the move leaves invariant, the shapes and the method
  setting, never psi or omega, inside the move's applicability test with no generator draw.
- Marks are restored with the latents wherever a cancel restores every row's latent.
- Draws come only from the chain's RNG, the uniform's extra bits included; the cache is scratch, never
  state, and is read only on a bit-for-bit match of the point.
- No new system dependency (dec-B606's option A).
- The cancel is polled between rows, never inside a row's step.
- A close call is never silent: counted per chain, read by an accessor, carried on the fits and warned once, by
  the fit's creator or by a user's run().
- S2a builds the marks and meets the latents-first marked-row constraint; the marks are never state and a cancel
  leaves them set.
- Order: frequency-weights is on main; the branch rebases onto main before S2 and S2 wires the step into main's
  LogisticResponse and NBResponse loops (counts, trials, rows of count 0).
- Nothing from BayesLogit's source (GPL 3; dbarts is GPL 2 or later).
- Out of scope: the probit binomial, real negative binomial dispersion and the r step that reads omega (recorded
  for that plan), B' and a precision ladder.

## Steps

1. Done: the scratch sizing build (970 lines), reviewed before its run.
2. Done: the sizing and its verdict per survivor under the stated rule; the independent review (sound with
   corrections) and the first amendment.
3. Done: the open calls ruled (dec-B590, dec-B592, dec-B593).
4. Done: the latents-first engine slices, landed on main 2026-11-05.
5. Done: the proof of dec-B591, checked by two independent referees; its two questions ruled (dec-B606,
   dec-B607); the amendment for them; the blind critique of that amendment and the second amendment; the proof's
   referee on rows that re-enter the fit; the conformance check and the third amendment.
6. Done: S1 through its tier (2026-11-07): the proof and the design note into docs/design/, its own proofs
   refereed, its double-double, floor and timing gates passed, its review LAND at e50e1145a; the threshold ruled
   (dec-B636).
7. Done: this amendment (2026-12-11), its blind critique (ready after fixes) and the fixes taken here.
8. Calls 28 and 29 to the maintainer; if (b) or (b') is ruled, call 28's bounds below shape 1 (and the lower bound
   for (b')) with their rounding written and checked by an independent referee (dec-B591), before S2 builds them.
9. Bring the branch onto main (three textual conflicts: tests/cpp/Makefile, tests/cpp/main.cpp and the plans index).
   53 branch commits over 859 on main may meet the same files at several commits, so a squash or a merge of the S1
   tip is simpler than a commit-by-commit rebase. After resolving tests/cpp/Makefile, confirm test_pgdensity.o keeps
   -ffp-contract=fast under main's global -ffp-contract=on, which the barrier gate depends on; rerun tests/cpp plain
   and under the sanitizers, verify-anchors and doc-freshness (benchmarks/README.md auto-merges).
10. S2a, the marks, through its tier (draw-neutral), landing first on the branch.
11. S2 through its tier, with the C-header call put at its start and (a) built for the collapsed scale move as the
    interim, re-ruled with k-move-pricing's look (dec-B623) before the feature merges. Order inside S2: build; the
    break-even timing on the x86 box with the cache built; the region's constants; then the new equivalence scenario
    recorded (its draws depend on the constants); then the gates; then the review.
12. S3 through its tier.
13. Before S4: time 2,000 rows at 25 and 50 trees on the scratch build (about 0.2 core-hours); the normal is
    built in S4 if it passes the rule there (about 30 lines).
14. S4, then S5 (with dec-B740's warning), with S5's calls put to the maintainer.
15. The defaults study, planned once the build lands and run before 1.0-0.

## Verification

- The screen's numbers reproduce from scratch/apx-design/probes (laterr.R, screen.R, tiltq.R, supcheck.R),
  scratch/apx-check/probes (tail-ratio.R, pcg-exact.R) and scratch/apx-rev/probes (tv-small.R, series-check.R).
- The sizing's verdict follows from scratch/apx-size/results (tables.txt, analysis.rds) by the rule above,
  mechanically (scratch/apx-rev/probes rule-recompute.R).
- The scratch route's band and the first build's defect reproduce on the scratch library from
  scratch/apx-rev/probes (route-onset.R, route-b2.R, route-b16.R, q-b4.R, q-b8.R, old-refine.R).
- The proof's figures (the cost table, the K table, the floor, the exact examples) reproduce from the scripts its
  appendix "Numerical verification" lists, in docs/design/approximate-draws-proof/; its README says how to build
  the PDF.
- S1's pins hold every reference inside the enclosure; its floor and timing gates report their numbers; S2's and
  S3's broken builds fail their gates; a gate passing one has no power and stops the slice.

## Taken and not taken

- From the critique (September design's revision): the exact-moment remainder and the re-ranking; the
  unbounded weight of the gamma proposal; certified meaning; exact draws at swaps.
- From the independent check: estimated-r nbinom holds under the moved-then-fresh rule; multinomial excluded;
  exact draws for rows a setter changed; f and q both at the current psi; the weight bounded but not uniformly, so
  K grows with b and |psi|; the density's error as a bias floor and the certified decision; real shapes (none exact
  below 1, the alternate's conjecture).
- Added by this design: rejection from the proposal as an independent exact draw, research.
- From the sizing: the verdict per survivor; the costs (the route's replaced by the proof's); the
  integer-plus-fraction split, considered and not taken ([Real shapes](#real-shapes)).
- From the proof: every item of its "Changes the design needs" ([The proof's changes](#the-proofs-changes)),
  with three replaced: its item 12, where dec-B607 takes every setter and setState at fractional shapes, nothing
  refused, the help saying when that is exact and the narrowing for rows that enter the fit stated; its fallback to
  B' on a failed floor gate, which dec-B606 makes a return to the maintainer; and its item 8's break-even
  threshold, where dec-B590's twice the sum's speed bound until dec-B636 ruled break-even, timed in S2 with the
  cache built.
- From the blind critique of the amended plan: all 18 amendments ([The second critique](#the-second-critique)).
- From the conformance check of the second amendment: all 13 items ([The conformance check](#the-conformance-check)).
- From the two referees on rows that re-enter the fit: the critic's claim confirmed for rows setData adds and
  weights drawn from 0, refuted for reactivation, which the pseudo-prior route covers (r fixed on nbinom; a
  fixed-weight toggle only if weight 0 skips the draw); the second's corrections to the factor (kappa, the binomial
  and nbinom constants); and its finding that setData cold-starts every row on main, which S3 changes.

## Review amendments

The sizing's independent review (2026-11-05, sound with corrections) proposed 15 amendments, applied in the first
amendment: q certified as well as f; a true error bound; never deciding on a non-finite or unresolved ratio, the
fallback to a fresh draw declined; the K rule past |psi| 64; gate cells at b 1 to 12 and |psi| to 150, with a
broken build on the uncertified q; small-b and |psi| 50 rows in the screen; Open call 1 (c)'s ratios and the other
work per row; the crossover between 16 and 64; estimated-r nbinom's cap and the r step that reads omega; gamma and
normal dropped for 75 trees and up only; series 5 and 1 only at 75 trees and R's gamma cost; equal ESS per sweep
resting on theory and two high-ESS cells; the integer-plus-fraction split, not taken; no 0/1 responses at weights
above 1 in the defaults study; the first build's defect as the refinement doubling the nodes. The proof revises
three of them: the K figures past |psi| 64, the density by region (now one rule), and the refusals at fractional
setters (dropped by dec-B607).

## The second critique

A blind critique of the plan as amended for the proof (2026-11-06) proposed 18 amendments, all taken, some as the
orchestrator amended them:

1. The joint-distribution check extended to the Polya-Gamma families, m >= 3 sweeps between refreshes, the route
   forced, so the step runs: S2's gates.
2. The example gate's broken arm a mutant keeping the old omega at marked fractional rows half the time; the real
   step under the integrating outer step reported, not gated: [Setters and marked rows](#setters-and-marked-rows).
   Since dec-A581 call 1, ratified by the maintainer 2026-12-16, no real step runs there (marked rows are drawn fresh) and that report goes.
3. The gate simplified to fractional-weight variants of the outer-step gate's logistic arms, the example run by
   R CMD check and a tinytest: the same.
4. The per-row marks built by S2, setSigma left out: the same, and S2.
5. The proof's source and scripts into docs/design/approximate-draws-proof/ with a README, no PDF, and a design
   note beside it, with S1: Context.
6. S1's own proofs checked by an independent referee before the timing gate is read: S1's gates.
7. c_R the four-evaluation cost, the maximum over z; b* from S1's timings alone: [The per-row
   rule](#the-per-row-rule).
8. b* the timed value or 64, whichever is larger: the same, Constraints.
9. Rows that enter the fit at fractional weights: the claim put to the proof's referee, who confirmed it for added
   rows and drawn weights and found the pseudo-prior route for reactivation; a second referee confirmed the route
   (r fixed on nbinom, a fixed-weight toggle only if weight 0 skips the draw), corrected its factor, and found
   setData cold-starting every row, which S3 changes: [Setters and marked rows](#setters-and-marked-rows).
10. The close-call count testable through a test-only setting, read by an accessor, warned by run(), on the fits;
    the C header's reader an open call at S2: the route (the decision), [Calls left open](#calls-left-open).
11. Order with frequency-weights; that plan's paragraph brought up to date in S3; dbartsDrawLatents keeps refusing
    (until S3's fix round, which lets it take them): Context, Constraints.
12. Baselines checked bitwise, new equivalence scenarios under P17, an internal switch forcing the method: S2's and
    S3's gates.
13. The sizing re-audited with compute per gate: [What is built](#what-is-built).
14. The double-double functions' own gate: S1's gates.
15. Timing on the x86 bench box: [The per-row rule](#the-per-row-rule).
16. The cache built only if S1's timings move b* materially, the threshold stated before timing: the route (the
    cache).
17. The broken build renamed: the point match removed (b alone): S2's gates.
18. Four user-visible calls listed with recommendations, for S5; the uniform from the Mersenne-Twister words, a
    build detail: [Calls left open](#calls-left-open).

## The conformance check

A conformance check of the second amendment against the rulings (2026-11-06) found 13 items, all taken as the
orchestrator disposed them:

1. b* at twice the sum's speed, dec-B590's criterion, not the note's break-even; the counts re-derived and the
   pass test re-read: [The per-row rule](#the-per-row-rule).
2. What S1 builds of the proposal and what S2 wires, the lines and hours moved: the route, [What is
   built](#what-is-built).
3. The note's source, scripts, environment and referee reports named by path: Context.
4. The example's tinytest at fractional weights, route-step count and close-call count, exactness left to the
   outer-step arms: [Setters and marked rows](#setters-and-marked-rows).
5. S2's gates on what main has, binomial arms in S3: S2's and S3's gates.
6. Nothing refused at fractional setters; the note's passages brought up to the ruling on its move:
   [The proof's changes](#the-proofs-changes), item 12.
7. Tests for the marks, copies, cancels, the K table, the pseudo-prior example and setData: the gates.
8. The close-call warning once, from the fit creators' summed count, run()'s own warnings muffled by a handler: the
   route (the decision).
9. The sizing's arithmetic, item by item, the cache shown apart: [What is built](#what-is-built).
10. The forced-method refusals worded as open calls: the route, [Real shapes](#real-shapes), S5.
11. The five double-double functions all needed by the lead, cache or not: the route (the cache).
12. The cache's materiality threshold fixed in this plan before timing: the same.
13. S1's design for its builder: [What is built](#what-is-built).

## The proof's changes

Each item of the proof's "Changes the design needs", and where it is built:

1. One density rule, the parabolic contour for f and q at every shape; the split at 12 and the Talbot contour go:
   S1 ([The exact accept-or-keep route](#the-exact-accept-or-keep-route), the density).
2. The ratio in tilted, cancellation-free form; q at both points; f fresh at the proposal, the cached value moved
   by the exact update; three evaluations on a valid entry, four otherwise (always four without the cache): S1
   forms, S2 uses (the ratio).
3. The floor figure: 1.4e-12 a density and 6.2e-12 + 2^(1 - beta) a step at the pins, the engine's own measured
   before it is quoted, exact in the package's standard (dec-B606): S1 and S5 (the floor).
4. The proposal's own numbers, the first rate rounded down: S1 builds them on one row (rates, tail sums, K from D,
   the gamma draws), for q, the pins and the timing; S2 wires them into the sampler (the route, what S1 builds).
5. The decision counts all four densities and the ratio's arithmetic; enclosures intersected; non-finite values
   undecided: S2 (the decision).
6. The uniform, at least 53 bits held as an interval: S2 (the decision).
7. The cache keyed bit for bit on omega_i and b, moved in double-double: S2 (the cache), built (dec-B636; S1's timings
   read it material).
8. The cost figures, the cheaper certificate built and timed in S1, the timing gate and its pass rule, b* infinite
   above |psi| 150: S1 (the cost, [The per-row rule](#the-per-row-rule)), with c_R the four-evaluation cost at the
   worst z and b* never below 64; the note's break-even (c_R <= c_S) replaced by dec-B590's twice the sum's speed
   (c_R <= c_S / 2) through S1, then restored by dec-B636 for S2's timing with the cache built, as a region in
   (b, |psi|).
9. The K rule as a cost choice; the table at |psi| 150 of 140 to 560; about 23 us of gammas at the extreme: S1
   builds it and tests it at the table, S2 applies it per row (the K rule).
10. A fresh draw on an undecided decision stays declined: S2 (the decision).
11. Negative binomial with psi_i = eta_i - log r; the rule stands; real dispersion needs an r step that reads omega:
    S2 (where the route keeps the posterior); out of scope.
12. The setters and the two kinds of larger sampler, the help saying the guarantee covers those two only: S3,
    under dec-B607 ([Setters and marked rows](#setters-and-marked-rows)), with the scope note on a fixed set of
    rows and the pseudo-prior route for rows that re-enter. The note's own item 12, written before the ruling,
    recommends refusing setData and setState at fractional shapes as the other setters were to be refused;
    dec-B607 ruled otherwise, and nothing is refused: every setter and setState is taken at fractional shapes, its
    marked rows served by the step from their installed values (drawn fresh since dec-A581 call 1, ratified by the maintainer 2026-12-16), and the
    help says when that is exact. When S1
    moves the note into the tree it brings every passage that still says so up to the ruling (its summary, the
    setters section, Corollary "Fractional-shape marked rows"' closing sentence, its table of results, item 12 and
    the second question to the maintainer, which gains the ruling's words), and adds the scope note. The narrowing
    for rows that enter the fit stands as written above.
13. The cancel polled between rows: S2 (the cancel).
14. Starts: any starting value valid: S2 and S3 (where the route keeps the posterior).
15. Multinomial keeps the sum: S2 and S4.
16. Pins with the sampler's own rates over the far tails, q against a reference independent of the contour: S1
    (gates).
17. Two S1 gates, the floor and the timing, with their failure paths: S1 (gates), the floor's under dec-B606.

## Not verified

- The route's cost in an engine: the proof counted terms and priced them at kernel times without the radius
  bookkeeping, so its figures are lower estimates; the cheaper certificate is proven but neither built nor
  measured.
- The engine's close-call floor: the proof's is Arb's radius at the pins, and an engine following its rounding
  rules exceeds it by a factor not measured; the double-double functions' error bounds and the math library's
  accuracy are assumed, not proven for a particular library.
- That 53 bits make every enclosure finite and narrow at every reachable point: checked at the pins, not proven.
- A sharp certified bound on f/q, so the rate of convergence has no usable number.
- The break-even region with the cache built and on S2's finer grid (S2 times it); S1's crossovers are
  log-interpolated between grid points 64 and 1e3 and 1e3 to 1e5; every timing on arm64 beyond the fix round's
  check (the edges between draws were timed there on 2026-12-24, dec-A683).
- K past |psi| 64 is from the closed form of D, not from chains at those K.
- Gamma and normal below 75 trees: arithmetic only, until step 13.
- That effective draws per sweep match across arms beyond the two high-ESS cells and theory.
- The cost of the table of terms behind the tolerance, estimated, not built.
- The bias of the marks rule (freshLatentsAfterChange off) under a latent-reading larger sampler at default
  settings: its exact gate raises the test-only stepKeep to see it, and the size at the step's own keep rate is
  not measured. The rule as built (on) draws every row fresh after a change and is exact by the proof's Theorem
  setters (a); the sweeps before the first change are a start.
- The pseudo-prior route left the help (dec-B962); the first two referees proved its extension invariant for a
  chain without marks, Carlin and Chib (1995, Section 2.2) warn that keeping an out quantity's value is not a Gibbs
  sampler in the strict sense, and a third referee outlined its convergence where invariance holds. Its fixed-weight
  toggle is run: S3's tinytest holds a row out through weight 0 and finds its latent kept bitwise.
- That no current equivalence baseline on main reaches a shape above 64 (checked at the branch's base only).
- The k move's interaction: the cost figures for options (a) and (b) are arithmetic from S1's timings, and which
  fits draw k by default is main's today, before k-move-pricing reports.
- The compute figures per gate: arithmetic from the proof's per-step costs and the harnesses' sizes, not runs; the
  simulation-based calibration figure assumes the logistic arm's sizes.
- The saddle-point sampler's cost (WPS Table 1) and BayesLogit's switching points (the critique's reading).

## S1 as built

Built on the branch 2026-11-07. The independent referee of S1's own proofs (dec-B591) found them sound with
fixes; the fixes are in (c0's charge, the double-double derivations, a weaker math-library assumption, the W < 0
guard, underflow scaling, the floor's added terms, the note's wording), the gates below were rerun on the fixed
tip, and the timing gate was read after them ([kernels/pg_step - the accept-or-keep Polya-Gamma step against the exact sum](../../benchmarks/README.md#kernelspg_step---the-accept-or-keep-polya-gamma-step-against-the-exact-sum)).
The RNG class is neutral: nothing is wired into a sampler, and no draw of any existing call moves (the trio
bitwise, below).

What each piece does:

- [ddouble.hpp](../../src/bartcore/ddouble.hpp): the double-double type, the arithmetic of Joldes, Muller and
  Popescu (2017), and exp, log, log1p, sin and sqrt, each with a stated relative error bound of at most 2^-100
  ([`kFunctionRelErrMax`](../../src/bartcore/ddouble.hpp)). The error-free transformations pass their inputs and
  rounded product through [`opaque`](../../src/bartcore/ddouble.hpp), so a compiler that contracts products across
  statements cannot break them.
- [pgdensity.hpp](../../src/bartcore/pgdensity.hpp), header-only and reached through bartcore.hpp: the enclosure
  ([`Enclosure`](../../src/bartcore/pgdensity.hpp)) and binary64 ball arithmetic; f
  ([`TargetDensity`](../../src/bartcore/pgdensity.hpp)) and q, any sum of gammas
  ([`GammaSumDensity`](../../src/bartcore/pgdensity.hpp)), each prepared at x by its saddle solve and evaluated by
  [`logDensity`](../../src/bartcore/pgdensity.hpp) at one of three levels
  ([`kLevelsF`](../../src/bartcore/pgdensity.hpp), [`kLevelsQ`](../../src/bartcore/pgdensity.hpp)); the proposal
  ([`Proposal`](../../src/bartcore/pgdensity.hpp): rates with r_1 rounded down, tail sums, (alpha, beta), K from
  [`ruleK`](../../src/bartcore/pgdensity.hpp) on [`ruleD`](../../src/bartcore/pgdensity.hpp), the K + 1 gammas);
  the uniform as a 53-bit interval ([`drawUniformInterval`](../../src/bartcore/pgbounds.hpp)); the one-row step
  ([`stepRow`](../../src/bartcore/pgstep.hpp)), proposal to decision through the levels, a close call keeping x;
  and the floor ([`stepFloor`](../../src/bartcore/pgstep.hpp)).
- The reference tables: docs/design/approximate-draws-proof/scripts/gen_pgdensity_refs.py writes
  tests/cpp/pgdensity_refs.inc (500 f pins, 30 q pins, the 42-cell K table, 512 double-double cases a function at
  200 digits). The f reference is mpmath quadrature on a parabolic contour other than Arb's and the engine's,
  checked on a second contour and, for b <= 16, by the alternating series (largest disagreement 6.1e-32); the q
  reference is Moschopoulos's series where it converges, else the vertical line through the saddle, checked on two
  parabolic contours (1.4e-17). Arb's 53-bit enclosure is stored beside each.
- The tests, [test_pgdensity.cpp](../../tests/cpp/test_pgdensity.cpp) ([`runPgdensityTests`](../../tests/cpp/test_pgdensity.cpp)):
  the double-double gate; the K table and r_1 < d_1; the f and q pins at every level, each enclosure against the
  reference and overlapping Arb's; the floor per (b, psi); the reach (200 evaluations at x down to 1e-6 of the mean
  and up to 40 sd above it, all decided); the one-row step (5 cases of 4,000 steps, no close call, the mean within
  6 standard errors). The suite is built with products contracted across statements, so the double-double gate
  fails if the barrier goes.
- The timing harness, [pg_step.cpp](../../benchmarks/kernels/pg_step.cpp) (`make pg_step`): c_R, the
  three-evaluation figure, the proposal's build and c_S on the plan's grid, then b* per |psi|.
- The proof moved into docs/design/approximate-draws-proof/ with its README, requirements list, the dec-B607
  passages and the scope note; the S1 note beside it, s1-evaluator.tex, states and proves what the evaluator adds
  to the proof's specification and the cheaper certificate's settings; the design note,
  [Approximate draws: Polya-Gamma latents whose exact cost grows with their shape](../design/approximate-draws.md#approximate-draws-polya-gamma-latents-whose-exact-cost-grows-with-their-shape).

Gates (arm64 macOS unless named), on the fixed tip:

- The double-double gate, largest relative error over 512 cases a function against the stated bound (all stated at
  most 2^-100): exp 2^-105.49 (stated 2^-101.42), log1p 2^-103.74 (2^-100.42), log 2^-105.02 (2^-100.42), sin
  2^-104.96 (2^-102), sqrt 2^-105.03 (2^-103); the same built with contraction across statements, and near 2^-53
  for every function when built so without the barrier.
- The pins: 500 f pins and 30 q pins, every level's enclosure containing its reference, none undecided; largest
  |ref - mid| / rad 0.570 (f) and 0.334 (q); largest radius 2.28e-12 (f, b 1e5, psi 0, z -4) and 5.03e-14 (q); the
  engine's radius at most 12.7 times Arb's (f) and 2.15 (q); K, r_1 and r_K bitwise the script's, alpha and beta
  within 6.7e-16.
- c0's charge, (17 + 3n) u^2 (sum + x), at every q pin (up to 354 terms); the double-double error measured at most
  0.012 of it against 300-bit references on the referee's 48 cases.
- The floor, now with stepRow's rounding of the sum and the thresholds' slack: largest 9.52e-12 (b 1e5, psi 0)
  against 2.3e-11; 3.25e-12 at b 1e4, psi 0, 2.93e-12 at b 1, psi 8 (the |log f| term), 1.37e-12 at b 1e3, psi 0,
  and at most 6.4e-13 at every other (b, psi).
- The K table: 42 cells, none differ; b D in double within 3.2e-7 relative of 40 digits.
- The reach: 200 evaluations, none undecided. The step: 5 cases of 4,000 steps, no close call, none past level 0.
- tests/cpp plain: every suite passes (548 ok lines). The pgdensity suite under -O1 -g
  -fsanitize=address,undefined with container-overflow detection on: passes, no report. On the x86 box under GCC
  13.3 with -march=native (FMA) and the suite's -ffp-contract=fast: the pgdensity suite passes, and with the
  barrier removed (its x86 branch) the q pins fail, b 1e4, psi 8 outside at every level, though the
  double-double gate's own cases still pass.
- The referee's ball check rerun on the fixed header, plain and contracted, with operands below 2^-500 and above
  2^500 added: 47,000 cases, every finite result inside its ball (worst 0.81 of the radius, the product).
- Phase 1, before the fixes: tests/cpp under -O2 -g -fsanitize=address,undefined: every suite passes with no
  report, with one finding not of this slice: the alloc suite's first arm
  reports a container-overflow in [`initializeChains`](../../src/bartcore/sampler.hpp) at the Makefile's link order on arm64 macOS (libc++),
  the same with every object built without the new headers (main's code), and not when test_alloc.o links last; the
  full run took ASAN_OPTIONS=detect_container_overflow=0 for it, and the pgdensity suite passes with the check on.
- A --preclean shipped install and the full tinytest suite once, in one process: 41,993 results, none failed.
- The trio --bitwise on a --preclean reference install: equivalence-38da480c 55 of 55 scenarios identical under
  --strict-coverage (55 compared, 0 skipped), bcf-equivalence-38da480c 19 of 19 and multinomial-equivalence-80b1c8d4
  11 of 11, every channel.
- tools/check-doc-freshness.R: OK. mutation-battery.R verify-anchors: every anchor resolves.
- The timing gate, on the x86 box at the fixed tip (benchmarks/README.md, pg_step): the timed b* 645 at |psi| 0
  and 628 at |psi| 8, so at most 1e3 (passes); from the three-evaluation cost 497 and 465, 22.9 and 26.0 percent
  below, so the cache is material by the threshold of 438de939d; the fractional-shape cells above 70 us are b 0.2
  at every |psi| (122 to 293 us) and b 2.5 at |psi| 8, 50 and 150; at |psi| 50 and 150 the step never reaches half
  the sum's cost (1.4 ms at b 1e4, |psi| 50; 0.79 s at b 1e5, |psi| 150); no close call in any cell.
- Mutants, each failing a gate: the sum's radius not charged in the log density (f pins outside their enclosures, 3
  gates); exp's stated bound loosened to 2^-99 (the bound gate); K one less than the rule's (the K table, 22
  cells); the uniform's grain dropped from the floor (the floor's formula, 2 gates); r_1 rounded up (r_1 < d_1 at
  every psi, and the q pins' bitwise r_1); the barrier removed under contraction (the double-double gate, every
  function); and c0 charged 24 u^2 as before the referee (testResidual: q pins charged short, the gate failing).

Calls made, each with its alternative:

1. The math library (the S1 note's (A2s)) in the referee's weaker form: sin and cos within 2 ulps absolutely
   everywhere, and relative only for sin on |x| <= 1/2 (the complex expm1) and for cos and tan on [0, pi/2 -
   2^-15] (the closed forms for W < 0); the cell bound charges cos absolutely, as (|cos| - u_L)_+^2, and the
   complex exponential (1 + sqrt 2) u_L. Alternative: the relative form everywhere, which the libraries document
   for no argument range and which Windows' is not known to meet.
2. The error-free transformations kept exact under contraction by an empty asm barrier on their inputs and rounded
   product. Alternatives: -ffp-contract=off in src/Makevars.in (a build-wide flag, and the header-only evaluator
   would still depend on every includer's flags), or volatile temporaries (stores and loads on the hot path).
3. The pgdensity test object built with -ffp-contract=fast, so removing the barrier fails the gate on clang as on
   GCC. Alternative: default flags, under which clang never shows the hazard.
4. The rates formed unfused, so they are the same doubles on every build and in the reference script; the q pins
   caught the fused form, one ulp off at some k. Alternative: std::fma in both the engine and the script.
5. The node exponent for f in a lean form at w_0 >= 1 (the first-order term that cancels at the saddle taken out
   exactly), and for q in second-order form with the residual c_0 in double-double. Alternative: the proof's form
   throughout, whose separate roundings of two large, nearly cancelling terms set the floor at large b.
6. J_0 the terms whose line contribution is at most 0 (A_j <= 2 u^2), not the proof's A_j < 4 u^2, with kappa the
   bound over J_1 (proven in the S1 note). Alternative: the proof's J_0, larger, costing more per cell.
7. The monotone tail's Y_1 at delta = x when S < 2x, else half the admissible range; the main sum run to max(1 /
   sqrt(x), y_req), past y_W. Alternative: other splits; any admissible Y_1 is valid.
8. q's far tail by dyadic blocks in y^2 (S1 note, Lemma "Dyadic far tail"), node by node with the tail tried every
   16 nodes where the aggregated tail does not apply. Alternative: the per-term minima, which at large K do not
   decay within reach.
9. log sinh bounded in logs past p = 20, so the line majorants stay finite deep in the left tail. Alternative:
   undecided there, a close call at every step that reaches it.
10. The edge lines' distance capped at 4 / sqrt(x), which binds only deep in the left tail (rho near b / (4x)),
    where rho / 2 gave h near 1e-4 and the node limit. Alternative: rho / 2 always, undecided at b 1e5, |psi| >=
    50, x 1e-6 of the mean.
11. The levels' settings fixed in the header before any evaluation: level 0 the proof's L10, level 1 two lines a
    side with 32 cells and two splittings, level 2 the full default; a line's cells min(max, max(min, 10 Y sqrt
    x)). Alternative: one level, the default, at several times the cost.
12. The uniform's 53 bits from two 32-bit words of the chain's generator (the Mersenne Twister's uniform is a word
    times 2^-32 exactly; S2 asserts that algorithm).
    Alternative: ext_rng_simulateContinuousUniform, a double whose grain is not an interval the proof can use.
13. The double-double square root built and gated as the plan lists, though the lead takes w_0 in double with its
    error charged and never calls it. Alternative: drop it until a caller needs it.
14. References from mpmath quadrature (f) and Moschopoulos or the vertical line (q), Arb's enclosure stored beside
    and checked to overlap. Alternative: Arb's midpoint as the reference, which shares the contour family.
15. The referee reports renamed on the move (referee1-round3, referee2-round4, referee2-reentry, referee1-reentry),
    and certified.py moved with kd.py, which imports it (the plan's file list missed it). Alternative: the scratch
    names.
16. pg_step's three-evaluation figure is c_R less one evaluation of log f at x; the cache's double-double update is
    not built and not charged. Alternative: build the update now to time it, which S2 owns if the cache is built.
17. The proposal's build counted in c_R, since psi moves every sweep and a row builds its proposal at every step;
    also reported alone. Alternative: the build outside c_R, which would understate the step's cost.
18. The closed forms for W < 0 guarded at pi/2 - sqrt(-W) > 2^-11 and the saddle's v capped below it
    (0x1.91ffp0), not the referee's 2^-12: at 2^-12 the rounding of v moves sec^2 v by 2 u v tan v, about 2^-39.4
    relative, past the stated 2^-40 (the referee's figure was tan's, half that). The cap binds past x of about
    320b, where the frame is off the saddle and the radii wider. Alternative: charge the rounding's effect, a
    bound that varies with v through every caller of the sums.
19. The modulus bounds and the quotient scale their operands by powers of two away from underflow and overflow,
    exactly, rather than falling back to |re| + |im|: the quotient needed it too (the referee's ball check rerun
    with operands below 2^-500 found quotients outside their balls, the products' underflow magnified by the
    division), and one mechanism serves both. Alternative: l1 in the moduli and a guard in the quotient.
20. c0's charge gated by formula at every q pin (testResidual), since its error measured at most 0.24 of the old,
    short charge and no pin could fail on it. Alternative: a reference for c0 itself, which needs the saddle to
    more than double-double precision.
21. The floor takes the largest |log f| and |log q| beside the radii (stepFloor's two new arguments), so it carries
    stepRow's 4u sum |mid| and the thresholds' slack. Alternative: call the floor approximate, as the referee
    allowed.

Size: about 3,620 written lines after the referee's fixes (the engine headers 2,386, the tests 395, the timing
harness 177, the reference script 243, the S1 note 329, the design note 90) against the sizing's 2,130, and the
generated table's 3,174.

Not verified in S1: the alloc suite's container-overflow, preexisting and not diagnosed; that level 0 decides at
every reachable point (it matters only for the timing; measured at the pins, the reach and the step's cases); that
the last level is finite at every reachable point, the close-call bound's premise (measured at the pins); the
math library's accuracy (A2s), assumed in its weaker form, Windows' library not sampled (S2's test); the timing
gate's harness run on the x86 box only.

### The review's fix round

The review of S1 at f25386e77 returned FIX FIRST; the fixes, on the branch rebased onto 980bc50f9:

- The accept-or-keep decision moved out of [`stepRow`](../../src/bartcore/pgstep.hpp) into
  `decideLevel` (one level's verdict from the four enclosures) and
  [`decideStep`](../../src/bartcore/pgstep.hpp) (the draw's check, the thresholds, the levels, the close call),
  tested on made-up bounds; logDensity's non-finite rule tested with a family whose truncation has no finite bound.
- `LogSumExpUpper::add` tests NaN before -inf, so a NaN term makes the bound infinite.
- [`ruleK`](../../src/bartcore/pgdensity.hpp) returns -1 at once for a b or psi that is not finite or a b that is not
  positive; a proposal without a K (no K up to 2^20, as at psi 1e5 for b 1e5 and at psi 1e6) is invalid
  (its `valid()` false) and its step a close call before any draw.
- The uniform's log bounds widen by (u_L + u + 2^-98) |l|, which rounds outward under (A2s)
  (`logWidenUp`).
- The long sums charged 1 + (N + 4) u: the main sum's radius and ddErr, q's run sums and the sum over runs, and the
  node-by-node tail.
- cmul's error term 2.25 u (|a| |b|), the product first, so it does not underflow with a subnormal operand.
- New tests in the pgdensity suite: the decision, the thresholds under the worst library, the non-finite rule and
  the log-sum's NaN, the K rule's guard, cmul and cdiv with operands outside [2^-400, 2^400], point balls for cdiv
  and csqrt, log f past the saddle cap, the boundary images of seven ball functions, q's far tail against the node
  sum, the word source against the Mersenne Twister's uniforms, distinct words, and sumsT near its guard.
- The records: the INDEX row; "above |psi| 150" for whole-number rows only (here and in the design note); the cache
  paragraph and the slice table against call 13; S2's math-library test over every function (A2s) names; and
  clog1pMinus's comment at m = 1/4.

What the fixes touch in the S1 note: the floating-point paragraph (the long sums) and the step section (the
widening and the invalid proposal). No lemma's statement changes, and the floor's formula holds as written: the
thresholds' slack, (2 u_L + 2 u) |log U| to first order, is at most 1.84 u_L of U's measure for both against the
2 u_L the floor charges.

Gates on the fixed tip (arm64 macOS):

- The thresholds: the review's 200,000-uniform check on the fixed widening, every bound under the worst library
  (A2s) allows, 392,540 bounds (upper and lower), none on the wrong side, the largest slack 0.9994 of (2 u_L + 2 u)
  |log v|; the same check in the suite (392,446 bounds, none wrong, none wider than the floor allows).
- Mutants (the review's harness, the pgdensity suite built with -ffp-contract=fast): the review's 25 survivors and
  12 new mutants rerun, the baseline passing: 27 killed, 10 surviving. Killed: the seven decision mutants (accept-upper, accept-lowerU,
  nonfinite-keep, nonfinite-Et, nonfinite-y-accept, closecall-uncounted, thresh-no-widen); cmul-mid-0.25
  (small operands), cdiv-mid-1 and csqrt-mid-0.5 (point balls); clog1pm-prop-0 (boundary images); modUp-no-scale and
  cdiv-no-scale (small operands); fartail-wrong-end, fartail-Yend/4 and fartail-cnt (the far tail); words-2^32-1
  (the word source); words-one-word (distinct words); guard-2^-20 (sumsT); vcap-off (log f past the saddle cap);
  and of the new, cmul-left-to-right, thresh-lower-no-widen, thresh-uL-only, thresh-uL+3u, lse-nan-dropped,
  prop-valid-always and rulek-guard-off. Surviving, each with its reason: cexp-2uL and cell-cos-relative (their
  margins are for a library worse than this one, which no test here can supply; S2's math-library test checks the
  assumption, not the margin); fartail-4/7->1/7 (the far tail stays above the node sum with the smaller slope, by
  1.4 at the review's cases: the slope term is not the one that binds there); lean-sigma0-rad0 and lean-c1-rad0
  (radii near u of their values, far inside what the pins' references resolve); thresh-uL+u and step-invalid-draws
  (both reasons given here were wrong, and both are killed in the second fix round: thresh-uL+u's widening falls
  short of u_L |l| / (1 - u_L) at 134 of 280,400 l near powers of two, which an exact check in doubles sees without
  a reference; step-invalid-draws takes two words of the uniform, against call 24's "before any draw");
  sum-gN-1, tot-gTot-1 and lr-run-charge-1 (charges of at most about 1e-13 relative of a radius, which no reference
  resolves).

Calls made in the fix round, each with its alternative:

22. The thresholds widened by (u_L + u + 2^-98) |l|, rounded to nearest: it rounds outward (the u |l| covers the
    sum's rounding, the 2^-98 |l| the second-order terms), and the thresholds' slack, (2 u_L + 2 u) |log U|, keeps
    both under the floor's 2 u_L (1.84 u_L). Alternatives: (u_L + 2u) |l| or a step to the next double with
    nextafter, as the review offered; both round outward, but their slack, (2 u_L + 3 u) |log U|, comes to 2.02
    u_L for both, past the 2 u_L the floor charges, so the floor's statement would change and go to a referee.
23. The decision in two functions, decideLevel (a level's verdict from four enclosures and two thresholds) and
    decideStep (the draw's check, the thresholds from the uniform, the levels, the close call), the levels and
    the preparation passed in as callables, so the tests script made-up enclosures through the whole decision;
    stepRow only draws and wires. Alternative: one function over four enclosures, leaving the draw's check, the
    thresholds and the close call in stepRow, untested.
24. A proposal the K rule cannot build is invalid and its step a close call before any draw, its draw NaN; ruleK
    refuses non-finite input at once rather than searching to 2^20. Alternatives: draw y and the uniform anyway, so
    every step takes the same words (nothing can be drawn from it, and S2 counts the row's close calls either way);
    or build at a capped K, a proposal the rule did not size.
25. logDensity's non-finite rule tested through a family derived from f whose far tail is infinite and whose nodes
    past the main sum are not finite (logDensity is a template, so the hiding members are used). Alternative: a
    test-only family implementing the whole interface, about 200 lines.
26. The long sums charged in place, 1 + (n + 4) u with n the sum's terms. Alternative: widen up() to cover 4e5
    operations (2^-34 relative), which widens every radius.
27. The new tests in the pgdensity suite, so they gate, at about 10 seconds of its 100. Alternative: the review's
    probes outside the suite, which no gate runs.

The rest of the gates, on the fixed tip:

- tests/cpp plain: every suite passes (559 ok lines). Under -O2 -g -fsanitize=address,undefined with
  container-overflow detection on: every suite passes (559), no report; the review's ASan probe (a proposal at
  psi 1e5, b 1e5) builds an invalid proposal, no report.
- The pins: 500 f and 30 q, none outside, none undecided, largest |ref - mid| / rad 0.570 (f) and 0.334 (q); c0
  charged short at none of the 30 q pins. The floor: largest 9.52e-12 against 2.3e-11. The K table: 42 cells, none
  differ. The reach: 200 evaluations, none undecided. The step: 5 cases of 4,000 steps, no close call, none past
  level 0, the acceptances as before the fixes (3,998, 3,816, 4,000, 3,431, 3,949).
- A --preclean shipped install and the full tinytest suite once, in one process: 42,055 results, none failed.
- The trio --bitwise on a --preclean reference install: equivalence-38da480c 55 of 55 identical under
  --strict-coverage (0 skipped), bcf-equivalence-38da480c 19 of 19, multinomial-equivalence-80b1c8d4 11 of 11. The
  four snapshot files on the reference build: 27 results, none failed.
- tools/check-doc-freshness.R, tools/check-rc-codoc.R (53 methods), tools/check-win-drift.R, verify-anchors and
  air: OK.
- The step's cost, the timing harness on arm64 with the pre-fix and fixed headers alternated: the two runs made
  without other load agree within 1.3 percent (geometric mean over 32 cells, each within 5 percent), the two made
  beside a compile both about 14 percent slower. The fixes add a multiply a run to q's node exponent and nothing to
  f's, so the x86 timing was not rerun.

Not verified in the fix round: log f is undecided far to the right, from about 1e4 in x at b <= 2 (11,500 b at b 1),
1,422 b at b 16 and 403 b at b 1e3 (log f there about -5.7e4, -1.1e5 and -2.0e6 at psi 0; the edges are the same at
psi 8), points no draw at a fixed b reaches; an inherited current point does (the second fix round, call 28); the
survivors above.

### The second fix round

The re-check at 8cf3c2a70 returned FIX FIRST, small; call 22 and the lemmas stand. The fixes, all in the
pgdensity suite and these records; no engine code changes, so the trio and the snapshots were not rerun:

- decideLevel's midpoint charge pinned: 2^31 in a plus slot and in a minus slot, each of the four pairings, mid 0 at
  thresholds -1e-6 and -1, undecided, since the charge 8 u 2^31 = 2^-19 passes -1e-6 and a charge missing either
  slot (2^-20) does not (call 30).
- The widening checked exactly in doubles, with no reference: d = logWidenUp(l) - l and l - logWidenDown(l) are
  exact (Sterbenz), and d (1 - u_L) >= u_L |l| is decided by a twoSum, at 280,400 bounds: l at 300 doubles each
  side of -2^k for k from -60 to 6, and 100,000 random l.
- An invalid proposal's step counted with a word source that counts: no word is taken; and a proposal with a
  stated K and b 0, b -1, psi inf or psi NaN is invalid.
- The far-right edges corrected (above, and testFarRight's comment), from the review's probe; the stuck row it
  leads to is S2's (calls 28 and 29) and S3's large shape drop test ([What is built](#what-is-built), the gates).

Mutants (the harness as before, the baseline passing): decide-rad-nomid, decide-drop-eqy, thresh-uL+u,
step-invalid-draws and prop-valid-no-b, all killed. acc-no-min0 survives, accepted by the review (it matters only
at k = 2^53 - 1).

Gates on the fixed tip (arm64 macOS): tests/cpp plain, 559 ok lines, and under -O2 -g -fsanitize=address,undefined
with container-overflow detection on, 559, no report; the pins (500 f and 30 q, none outside or undecided, 0.570
and 0.334; c0 charged short at none), the floor (9.52e-12 against 2.3e-11), the K table (42 cells, none differ),
the reach (200, none undecided) and the step (5 cases of 4,000 steps, no close call, the acceptances as before), all
unchanged; the full tinytest suite once, in one process, on the shipped install the source is unchanged from:
42,055 results, none failed; tools/check-doc-freshness.R, tools/check-rc-codoc.R (53 methods),
tools/check-win-drift.R, verify-anchors and air: OK.

Calls made in the second fix round, each with its alternative:

28. A current point log f cannot decide (S2, once ruled). [Superseded for marked rows by dec-A581 call 1, ratified by the maintainer 2026-12-16: a
    marked row is drawn fresh, so only an unmarked row steps from its installed omega.] A marked fractional row is
    served by the step from its installed omega, so a shape drop of about 4e4 or more (setData, setWeights, setModel) leaves omega near b_old /
    4, past the decided range, and setState can install such an omega; every step is then a close call and the row
    never moves. Candidates:
    (a) keep x, as built: no cost, every step a close call, counted and warned, the row stuck for the chain;
    (b) certify the accept with a closed-form upper bound F(x) >= f(x) wherever log f(x)'s enclosure is undecided:
    f(x) = cosh^b(psi/2) e^(-psi^2 x / 2) f_0(x), and for b >= 1, from PG(b, 0) = (2 / pi^2) G_1 + R with
    E[e^(pi^2 R / 2)] = (4 / pi)^b, f_0(x) <= (4 / pi)^b g(x), g the Gamma(b, pi^2 / 2) density (in doubles it is
    tight at b 1 and loose by 2e-5 to 580 in log at b 2 to 16; it falls short at b 0.2 and 0.5, by 0.32 in log at x
    0.05 and 2e-6 at 5,000, so b < 1 needs its own bound, for instance R split at x / 2); the step stays the same
    Metropolis-Hastings kernel, its accept certified by a looser bound and a keep never certified there (a close
    call, at about the chance that r falls below U, with log f(x) below -4.7e4), so the target stays exact as the
    route is, but for counted close calls; q is decided past the edge (b 0.2 to 1e3 at psi 0, x to 1e6); about 40 lines,
    evaluated only at an undecided x;
    (c) a fresh draw where x is undecided: the sum at a whole-number row, but none exists at a fractional row, where
    the stuck rows are, and the choice reads omega (a broken build in S2's mutant list), moving the stationary
    distribution by up to the target's mass past the edge, below e^(-4.7e4): not exact;
    (d) accept y outright where x is undecided: no cost, inexact by the chance that the exact step keeps x, and our
    own construction too.
    Recommended: (b), exact and costing nothing off the stuck point. It is our own construction, not a fallback to
    an exact sampler (a fractional row has none), so the bound needs a proof by an independent referee, both
    ranges of b, before S2 builds it.
29. A fractional row whose proposal the K rule cannot build (no K to 2^20; |psi| about 1e5 to 1e6): call 24 makes
    each step a close call before any draw, so the row is stuck while psi stays there. Candidates: (a) as built;
    (b) build at a capped K, 1,024, where b and psi are finite and b positive: every K >= 1 is exact and uniformly
    ergodic (the K rule is a cost choice), so the step stays exact, at K + 1 gammas a step (about twice the K
    table's largest, 560 at |psi| 150) and an acceptance below the rule's; whether the evaluator decides at |psi|
    1e5 to 1e6, outside the pins, is S2's test, and the close-call count reads what it does not. (c) a fresh draw:
    none at a fractional shape. Recommended: (b), exact and not a new construction (the proposal family and its
    exactness are the proof's); it revises call 24 for finite input only. A whole-number row at |psi| above 150
    takes the sum (b* is infinite there) and never reaches it.
30. Finding A's test at 2^31 in two slots of opposite sign, mid 0. Alternative: one large mid in a slot alone, as
    the review worded it; then log r is that mid, which cannot lie between thresholds -1e-6 and -1, so a level
    decides with or without the charge and the test pins nothing.

## S2a as built

Built 2026-12-15 on branch approximate-draws-2, from main's f83ea7abc, to the plan's S2a row and its section on
setters and marked rows as revised after its blind critique: the per-row marks, family-neutral, that S2 reads.
Nothing reads them here, so no draw moves (the trio bitwise, below).

What is built:

- [`ResponseModel`](../../src/bartcore/model.hpp) holds a byte per row ([`rowMarks`](../../src/bartcore/model.hpp),
  [`markRow`](../../src/bartcore/model.hpp), [`markEveryRow`](../../src/bartcore/model.hpp),
  [`restoreRowMarks`](../../src/bartcore/model.hpp)), sized with every row marked wherever a family that holds
  latents starts them (creation, setData); the gaussian family holds none. A family clears a row's mark only after
  it draws the row from its conditional in its refresh; a row it does not so draw keeps its mark (an uncensored aft
  row, a row out of the likelihood, Student t's included, and a multinomial row).
- [`Chain`](../../src/bartcore/chain.hpp) marks every row at the offset (the sampler's, the chain view's and so the
  shared level move), the response, the survival status, a forest basis, the binomial counts, the multinomial
  counts and category offset, a negative-binomial shape, a held coefficient prior, a scale move, sigma (the
  sampler's, the chain view's and the flat API's), the Student-t df, the prior draws of trees, leaves,
  hyperparameters and the variance forest, a standardization re-derivation, a forced refresh (setCutPoints and forced
  predictor updates), a warm start, a state install and any settle after a failure; the rows whose weight changes
  at setWeights, told from a copy of the weights the sampler keeps
  ([`Sampler::keepWeights`](../../src/bartcore/sampler.hpp)), since both hosts write new weights into the buffer
  the old ones were read from; the rows a mask leaves out at setActiveRows (a row it brings back in is marked
  already, never drawn while out); and, at an unforced predictor update, the rows whose total fit in some forest
  moves, bit for bit ([`rebuildFitsFromParameters`](../../src/bartcore/chain.hpp)), or whose variance factor moves
  ([`rebuildVarianceFactors`](../../src/bartcore/chain.hpp)).
- Not marked, as moving no row's latent conditional: priors, proposal and run settings, test rows and hooks. For a
  prior this holds while it is fixed or drawn given the leaves. One changed by another rule, a coin say, leaves no joint
  distribution for the step, or for a fresh draw, to keep.
- Forest weights were first left unmarked, as "a forest's working precision, which no latent reads". That is true of
  the setter and false of the sweeps after it. A forest whose weight at some row is not 1 is drawn against a precision
  the latent was not drawn at, so the sweep's updates are not conditionals of one joint distribution of the fits and
  the latents, and after it no row's latent is a draw from its conditional. Rows at weight 1 are no exception: in an
  exact Gaussian analog, and on the engine with the step made lazy, stepping only those rows moves the other rows'
  fits. So [`composeForestWeights`](../../src/bartcore/chain.hpp) marks every row in each sweep that meets a weight
  other than 1, which leaves none to step in the next, whatever `freshLatentsAfterChange` is, and
  [`setForestWeights`](../../src/bartcore/chain.hpp) marks every row as the other setters do. With every weight 1 all
  forests read each latent as drawn, and the step stands
  ([`testForestWeightMarks`](../../tests/cpp/test_marks.cpp); fresh-latents-exact.R's second part).
- Under dart() the step is not exact, and no row is marked for it. The split weights are redrawn as if every column
  were usable at every node (dec-B605), which is not their conditional under the trees' distribution, so there too the
  sweep's updates share no joint distribution. With a step that keeps its value 9 times in 10, a row's log-odds had mean
  -1.5672 and variance 1.537 against -1.5617 and 1.524 drawn fresh (standard errors .0006 and .001; without dart() the
  two agree); the shipped step keeps its value at most about 4 times in 10,000. The mend is the exact update of the
  split weights, the board's dart-split-rule.
- The two all-row restores keep the marks beside the latents: NBResponse's estimated-r refresh
  (`previousMarks_` beside `previousOmega_`) and the collapsed scale move's undo (`CollapsedUndo::rowMarks`).
- A copy is a new sampler with the original's state installed. As S2a built it an install marks every row, so a copy
  held its original's marks and more; since dec-B980 a chain whose own history is undrawn takes the state's
  (below, A changed sampler in the state).
- Left to S2: the plan's threaded behavioral test (after the chain view's setOffset on one chain, that chain's
  route-step count zero for the next sweep while another chain's rows step) needs the route; S2a checks the marks
  themselves on a threaded run, and S2's scope above carries the test.

Tests (tests/cpp, suite marks): each setter's marked set on two chains
([`testSetterMarks`](../../tests/cpp/test_marks.cpp)); the families' (binomial counts, a shape, a basis,
multinomial; [`testFamilyMarks`](../../tests/cpp/test_marks.cpp)); the sampler's copy of the weights at creation
and setData ([`testKeptWeights`](../../tests/cpp/test_marks.cpp)); a scale move, the prior hyperparameter draw, a
warm start, trees sent back to single leaves, a held coefficient prior, a re-derived standardization and an
unforced update on two forests ([`testFitMarks`](../../tests/cpp/test_marks.cpp)); sigma on aft, the Student-t df
and mask (counted rows too), the variance forest's prior draw, a scale move and an unforced update under a variance
forest, and the survival status ([`testScaleMarks`](../../tests/cpp/test_marks.cpp)); inside the hook
([`testHookMarks`](../../tests/cpp/test_marks.cpp)); the level move on a threaded probit run marking its own chain
alone ([`testLevelMoveMarks`](../../tests/cpp/test_marks.cpp)); a copy
([`testCopyMarks`](../../tests/cpp/test_marks.cpp)); a canceled refresh on logistic, fixed and drawn nbinom
([`testCancelMarks`](../../tests/cpp/test_marks.cpp)); and the inventory
([`testInventory`](../../tests/cpp/test_marks.cpp)), which reads the bridge's registration table and expands the
flat C API's and the chain view's lists, so an entry added later fails until it is classified. The collapsed
move's cancel test ([`checkCancelPutsBack`](../../tests/cpp/test_ensemble.cpp)) marks every row first and compares
the marks with the latents.

Calls made in the build, each with its alternative: the marks live on the response model, which draws the rows
(alternative: the chain, handing them to every refresh); setActiveRows marks the rows a mask leaves out, which
gives the changed rows' marks since a row out is never drawn (alternative: a copy of the mask compared row by
row); setWeights tells the changed rows from a copy of n weights per sampler (alternative: every row, which would
draw every row fresh in S2 for a host that toggles one row's weight each sweep). The scale writes, left unmarked
in the first build as the plan had them, mark every row after the review (an aft or Student-t row's latent reads
sigma; alternative: narrow the marks' contract to the conditionals the Polya-Gamma families hold).

Gates at b98cf892a: tests/cpp plain and under ASan+UBSan, every suite passing with no diagnostic; the full tinytest
suite, 47,699 assertions and none failed; on a --preclean reference install the trio bitwise, equivalence 55 of 55
scenarios identical draws with --strict-coverage, bcf 19 of 19 and multinomial 11 of 11 identical in every channel;
the six snapshot files passing; lintr, air, check-rc-codoc, check-win-drift, check-doc-freshness and
verify-anchors clean. Mutants, each killed by a test of the marks suite or the collapsed move's cancel test: no
mark at setOffset, at setWeights, at setActiveRows, at an unforced predictor update or at a state install; a
cancel that clears every mark; a row's mark cleared before its draw; the estimated-r and the collapsed restores
skipping the marks. Size: about 960 lines of code and tests against 460 planned (2.1 times), the inventory's
table and the setter cases most of the excess.

The engine review's fix round (b53a0e12d) added the scale marks, Student t's in-likelihood clear, the asserts and
the tests above. Its gates: tests/cpp plain and under ASan+UBSan passing with no diagnostic; on a --preclean
reference install the trio bitwise, equivalence 55 of 55 identical with --strict-coverage, bcf 19 of 19 and
multinomial 11 of 11; the six snapshot files; lintr, air, check-rc-codoc, check-win-drift, check-doc-freshness and
verify-anchors clean. Of 36 mutants of the mark sites, 34 are killed by a named test; the two at the multinomial
counts and category offset survive, since a multinomial row is never cleared and a missing mark there cannot be
seen. No R-visible path changed, so the tinytest suite was not rerun. Size after the fix round: about 1,330 lines
of code and tests against 460 planned (2.9 times), the marks suite most of it.

## The amendment of 2026-12-11

What was ruled or landed since 2026-11-07, each read from the ledger or main's source, and where it is taken in:

1. dec-B636 (ruled 2026-11-07): the threshold at break-even, timed in S2 with the cache built on a finer grid
   between 64 and 1,000 trials, never below 64: Context, [The per-row rule](#the-per-row-rule), Open call 1, Calls
   left open, The proof's changes item 8, the slice table, S2's sizing and compute.
2. The cache built in S2, since dec-B636 times the threshold with it and S1 read it material: [The exact
   accept-or-keep route](#the-exact-accept-or-keep-route), the cache; S2's figures gain its 100 lines and 1.5 hours.
3. dec-B740 (ruled 2026-11-10): a one-time warning naming the projected sweep time replaces the count cap, built at
   this plan's slice; S5 builds it in place of the cap message's correction, which leaves S5's calls: Context, the
   slice table, Calls left open, Constraints.
4. The latent-freshness rule (the k-move-pricing amendment of 2026-12-02, dec-A472's held text in
   scratch/b8-docs/approximate-draws-S2-text.md, applied here): [Setters and marked rows](#setters-and-marked-rows),
   the move, with S2's pin and mutant; the held text's "depends on the weights alone" corrected, since the region
   reads |psi|, so a decline reads the shapes alone. How the move meets the route is open with three options and
   waits on k-move-pricing (dec-B623).
5. frequency-weights landed on main (2026-11-08, dec-A276): S3's precondition met; the binomial arms of the
   joint-distribution check, the single-tree posterior and calibration move to S2; S3 no longer edits that landed
   plan; the weight-0 toggle reads true on main (a row of count 0 consumes no variate): Context, the gates, the slice
   table, Not verified.
6. Main moved under S2's future paths: LogisticResponse's numUnitDraws and trials, NBResponse's count weights, rows
   of count 0, every log-gamma through misc_logGamma (which call 28's bound would use, and which S2's
   math-library test gains if it is built), and threaded-chains (2026-12-09), whose C API chain view sets one
   chain's offset on its worker; cited in prose until the rebase, since the branch's own files lack them: Context,
   the gates, the marks.
7. Calls 28 and 29 put to the maintainer, the decision message drafted (scratch/apx-amend/decision-28-29.md): Calls
   left open.
8. Sizes: S1 as built 1.7 times its plan; after the critique S2a 420 lines and 6.5 hours, S2 1,960 and 30.5, S3
   520 and 12, S4 300 and 6, S5 640 and 10 ([What is built](#what-is-built)).
9. S1's calls 1 to 30 and its LAND drafted as one ledger entry for a records writer
   (scratch/apx-amend/a-entry-s1.md).

Calls made in this amendment, each with its alternative:

- The per-row rule a region in (b, |psi|), from S1's band at |psi| 50 (as revised after the critique: interpolated,
  not leaning to the sum at its edges).
  Alternative: one b* per |psi|, which would send rows at |psi| 50 and b 1e5 to a step 3.6 times dearer.
- S2's c_R the step with a valid cache entry, the four-evaluation cost reported beside (revised after the critique:
  the running chain's mean, which carries the cache hits). Alternative: the
  four-evaluation cost, as S1 timed, leaning every crossover toward the sum.
- S2's grid finer in |psi| and above 1e3 trials as well as between 64 and 1e3. Alternative: the ruled range alone,
  which cannot place the |psi| 50 band.
- The binomial arms in S2. Alternative: leave them in S3, which no longer has a reason to hold them.
- The landed frequency-weights plan not edited. Alternative: edit its interaction paragraph as planned, rewriting a
  landing record.
- dec-B740's warning in S5. Alternative: S2, where the per-row costs land; S5 holds the surface's messages and
  help, and nothing merges before the end.

### The blind critique of 2026-12-11

A blind critique of this amendment (scratch/apx-critique-1211/critique.md, probes bound28.R and capk.R there)
returned READY AFTER LISTED FIXES. Each finding and what changed:

- B1, a wholesale restore drops marks: the marks snapshotted and restored with the latents on estimated-r nbinom's
  cancel and the move's undo; the cancel test's expectation corrected, with two arms (the cancel; the gates).
- B2, (b)'s decline: reads the shapes and the method setting; its reach from "above 64" to what can take the step
  (the route forced, a fractional shape, a whole shape at or above the region's shape projection, about 300); a
  mutant reading shapes only (Setters and marked rows, the move; Constraints).
- B3, the exactness gates could not see the move: probit-k-scale-exact.R's logistic arms (pure, mixed, counts)
  under the route, the freshness and decline mutants run against them (the gates).
- B4, shapes above 1e5: S2 extends the pins, the floor gate and the timing to b 1e6, the floor's growth stated as
  extrapolated (about 2.8e-11) with dec-B606's path on failure; above the measured range whole rows take the sum and
  fractional rows step; the help's caveat gains "or above shape 1e6" (The per-row rule; the gates; Calls left open).
- B5, the C API's per-chain setOffset: on the marks list, a sampler-wide reset marking every chain, and a behavioral
  test on a threaded run besides the list test (Setters and marked rows; the gates).
- S1, the corner rule: taken, bilinear interpolation of log(c_R / c_S) in (log b, |psi|), the corner rule and the
  single threshold recorded as alternatives (The per-row rule).
- S2, the maximum over z: taken, c_R the time per step of a running chain, per-z costs and acceptance reported.
- S3, the automatic rule ungated: taken, a test-only edge scale, the binomial arms once under the automatic rule,
  one counts arm of the move's gate in the region, and a table test.
- S4, the cache: taken, a hit-count test and allocation at a chain's first step.
- S5, call 28: taken; the looseness located (left side only, tight past the right edge), option (b') added, the
  uncovered case below 1e-6 of the mean put in S2's test (Calls left open; decision-28-29.md).
- S6, call 29: taken; acceptance and time per step at |psi| 1e5 and 1e6 measured in S2 and the cap set from them;
  not measured here (it needs a build of the engine's step), so the decision draft says unmeasured.
- S7, the move's options: taken; (a) narrows no ruling and S2 builds it as the interim, re-ruled before merge;
  the mechanism family-neutral, since a negative binomial half of the move was built in scratch for
  nbinom-default-study.
- S8, the poll: taken, a stepped row charged at its cost in unit-draw equivalents (The exact accept-or-keep route,
  the cancel).
- S9, the warning: its basis and threshold listed as S5 calls, the first-sweep measurement recommended.
- S10, S2's size: taken; the marks split off as S2a, draw-neutral, landing first; the math-library test sized
  (about 120 lines, 2 hours) and what a failing platform means stated.
- N1 (bringing the branch onto main: a squash or merge, the -ffp-contract=fast check, verify-anchors), N2 (2
  core-hours of timing, the shipped flags, retiming after a fix round, acceptance per cell), N3 (the order inside
  S2), N4 (the accessor's and the fit field's names provisional), N5 (the decline in the applicability test from a
  setter-kept flag), N6 (psi from this sweep's fits after the move and the hook), N7 (the region's upper edge told to
  the maintainer when S2 lands): all taken (Steps; The per-row rule; Calls left open; Setters and marked rows).


## S2 as built

Built 2026-12-14 to 2026-12-17 on branch approximate-draws-s2, from S2a's tip, to the S2 row and the ruling of
2026-12-15 (dec-B954) in three parts: the exact draws, uncalled ([pgdraw.hpp](../../src/bartcore/pgdraw.hpp),
[pgbounds.hpp](../../src/bartcore/pgbounds.hpp)); the step completed and timed
([pgstep.hpp](../../src/bartcore/pgstep.hpp), [pgdensity.hpp](../../src/bartcore/pgdensity.hpp)); and the rule
wired into LogisticResponse and NBResponse through one per-row draw,
[`PolyaGammaRows`](../../src/bartcore/pgrows.hpp), with the counts, the warning, the switch and the gates. Marked
rows are drawn fresh by the rule's other cases (dec-A581 call 1, ratified 2026-12-16).

F18 was built with it (e60703ef5): a gp leaf holding a row whose noise variance sigma^2 / omega overflows, an omega
below about 5.6e-309, scores and draws that leaf in precision form, on the rows' square-root precisions, where the
noise form gives NaN; every other leaf scores and draws as before. tests/cpp pins it
(retired: [`testGPLeafOverflowingNoise`](../../tests/cpp/test_model.cpp)), and the battery's m99 and m100 name its suite as
their killer.

### The second-order forms' shape cutoff

dec-A581 call 7, the maintainer's ruling (b) of 2026-12-16: the second-order node forms the floor fix added (for W0 <
1 and for the lean target) are prepared only at shapes of at least 1e5
([`kSecondOrderMinShape`](../../src/bartcore/pgdensity.hpp)); below it every node takes the older forms, as before the
fix. No new proof is claimed: each form carries its own enclosure, so the line is set by cost alone
([nonlean.tex](../design/approximate-draws-proof/nonlean.tex), Ranges). Below the line the older forms' step floor is
at most 9.48e-12 (just below 1e5, |psi| 0), under the gate's 2.3e-11. The cutoff is pinned from both sides in
tests/cpp ([`testSecondOrderShapeGate`](../../tests/cpp/test_pgdensity.cpp)): the literal 1e5; one ulp below it, at
|psi| 0 and 2.01, neither form prepared and the saddle's node in the older form; at it, the second-order form or the
lean one; and the older forms' floor just below it. The node-form test maps its table's forms to the older ones below
the line, and the coefficient tests prepare the forms at any shape through
[`TestPeer`](../../tests/cpp/test_peer.hpp). Mutants, each killed: the gate made strict (killed by the form check at
1e5 and the floor pins), the constant one ulp below 1e5 and moved to 1e4 or 2e5 (the literal pin; 2e5 also the floor
pins), the gate removed (the node-form test and the form check below), and two of the second-order coefficients'
mutants (the coefficient tests at shape 1).

The cost, re-timed on the x86 box on one core (the region kernel's running chain of steps a row, two rounds, the
median ratio of the step's cost to the tree before the floor fix over the 77 cells below shape 1e5):

| tree | step's cost below 1e5, median (largest) | at 1e5 and 2e5 | the evaluator at level 0 / 1 / 2, b 64 and 1e4 |
| --- | --- | --- | --- |
| after the floor fix, forms at every shape | +4.8% and +5.1% (+8.8%) | +6.4% to +6.6% | +3 to +8% / +2% / +1% |
| with the cutoff | +3.2% and +3.2% (+7.1%) | +6.4% to +6.7% | 0% / +1% / +1% |

The cutoff recovers about a third of the floor fix's cost below 1e5: 0.3 to 0.46 of it at shapes 64 to 1,000 (at
shape 96, |psi| 0, 27.21 us a step before, 29.61 after, 27.60 with the cutoff), 0.2 to 0.28 at 2,000 to 20,000 and
0.08 at 50,000. The rest is not the forms' preparation or their branches: the evaluator's cells at level 0 are back
to their time before the fix, and two layout variants (both branches marked unlikely; that and the forms kept out of
line) recover nothing more, at +3.5% and +4.1% against the cutoff's +3.3% in the same session. The box ran another
process on its other cores throughout; the two rounds agree to 0.3 points.

### Simulation-based calibration of the step arms: sizing

No main run in S2; the arms' rows in [sbc.yaml](../../.github/workflows/sbc.yaml) are sized here. Each arm asks one
question: with the step forced at every unmarked row, are the posterior draws of f (its average and five test points)
calibrated against the prior that generated the data? The verdict is the ecdf band at the matrix's level, 0.05/96. Its
power was simulated at L 150 for a posterior shifted by d of its standard deviations or scaled by c, 1,000 Monte Carlo
replications a cell:

| R | band half-width | d 0.2 | d 0.3 | d 0.4 | d 0.5 | c 0.8 | c 1.3 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 100 | 0.198 | 0.04 | 0.18 | 0.46 | 0.77 | 0.01 | 0.00 |
| 150 | 0.157 | 0.09 | 0.36 | 0.76 | 0.97 | 0.01 | 0.01 |
| 200 | 0.139 | 0.16 | 0.55 | 0.93 | 0.99 | 0.02 | 0.01 |
| 300 | 0.115 | 0.25 | 0.81 | 0.99 | 1.00 | 0.03 | 0.03 |
| 400 | 0.098 | 0.44 | 0.96 | 1.00 | 1.00 | 0.10 | 0.13 |

The smallest difference that would change a decision is taken as a shift of 0.4 posterior standard deviations, where a
95% interval covers 93.2% (0.5: 92.1%). R 200 resolves it 93% of the time and R 150 76%, so both arms run at R 200, the
matrix's size. The band almost never sees a scale error of 20 to 30% at any affordable R, and a posterior 20% too
narrow costs a 95% interval more (it covers 88.3%) than the 0.4 shift does. So the two arms flag a functional too
when the share of its ranks in the outer tenth, against its uniform share, fails an exact binomial test at the same
0.05/96, as sbc.R pairs a chi-square with the band for probit-k: at R 200 that flags a posterior 20% too narrow 52%
of the time (83% at R 300) and 30% too wide 41%, with a false alarm rate of 0.0003, at no added cost (the final
review's simulation). Neither arm runs the forced step where the rule steps: their rows' shapes are 1 and 2 to 20,
where the rule steps from about 200 up. Correctness at those shapes rests on tests/cpp's chains of steps at each
shape and psi (the pgfreed suite) and on the exact gates. The burn and thin come from an 8000-sweep ladder over 24 prior-drawn datasets
an arm, on one x86 core: neither shows a transient past the first 400-sweep block (mean signed z by block within 0.6
of zero throughout; mean |z| flat, about 1.3 for logistic and 3.1 for binomial, the block error's inflation at its
lags), so the burn is 4,000 sweeps, ten times that block; the worst first lag under ACF 0.1 is 18 for logistic (f's
average) and 113 for binomial (a test point; median over datasets 10 to 26), cleared by thin 20 and 120.

| arm | R, L, burn, thin | sweeps a replication | seconds a replication, one x86 core | core-hours | jobs |
| --- | --- | --- | --- | --- | --- |
| logistic-step | 200, 150, 4,000, 20 | 7,000 | 61 | 3.4 | 2 chunks of 100 |
| binomial-step | 200, 150, 4,000, 120 | 22,000 | 145 | 8.1 | 5 chunks of 40 |

Together 11.5 core-hours, under the plan's 20; at the earlier default burn of 72,000 sweeps and thin 30 they would have
been 38 and 29. A chunk is about 100 minutes on the x86 core, inside the step's 200-minute limit at a runner 1.6 times
slower. A sequential stop does not fit the gate, whose band needs its R fixed in advance; it applies to the follow-up
of a FLAG by hand (a fresh seed, stopped when the flag either repeats or clears) and to the ladder.

### The per-push Polya-Gamma job

The polya-gamma-latents job of [exact-gates.yaml](../../.github/workflows/exact-gates.yaml) may spend at most 45 minutes
of one x86 core on its arms. Timed one by one on that core at the tip, quick mode:

| arm | minutes | entries of the mutation battery only it kills | where it runs |
| --- | --- | --- | --- |
| probit-k-scale-exact.R logistic route pure | 52.6 | none: its one entry, m101, also fails the pgrows suite | weekly, quick mode, a job of its own |
| probit-k-scale-exact.R logistic route mixed | 8.5 | none | each push; weekly in full mode |
| probit-k-scale-exact.R logistic route counts | 7.5 | none | each push; weekly in full mode |
| probit-k-scale-exact.R logistic counts-rule | 3.0 (full mode 9.7) | none | each push; weekly in full mode |
| logistic-reference.R latent | 2.7 (full mode 29.1) | none | each push; weekly in full mode |

No arm is the only killer of an entry. Of the battery's entries for S2 (m93 to m101) only m101 names one of these arms,
the route's pure arm, and at the tip it also fails the pgrows suite of tests/cpp, which runs on each push; every other
entry names a tests/cpp suite. Moving the costliest arm, the route's pure arm, leaves 21.7 minutes, so it alone moves;
it runs weekly in quick mode, as full mode would take about 3.5 hours. The arms now run one a line, so the weekly
run's limit applies to each: the route's pure, mixed and counts arms as one line would have taken about 4.5 hours in
full mode against its 60-minute limit, now 90.

### Gates at the tip

At the tip, whose src/, R/ and inst/ are those of the cutoff's commit: tests/cpp in full, plain, passed on arm64 (11
minutes) and under ASan and UBSan on the x86 box (40 minutes, no report; run from a copy of the cutoff's tree,
0ff336d7e, whose src/ and tests/cpp are the tip's, so its log names no later sha); the shipped install, the whole tinytest
suite (47,722 results, none failed) and the lint chain passed; the reference install's three equivalence harnesses
are bitwise on their recorded baselines and the six snapshot files pass, so no recorded draw moved; the mutation
battery's anchors resolve. The battery's entries m93 to m98 and m101 were rerun on the box at the tip, every killer
logged in full: m93 to m98 are killed by each killer they name, m96's joint-distribution check by an error (the
mutant's simulator draws counts past the family's limit) rather than by its statistics. m101's pgrows killer fails at
the tip (run apart from the battery); its other killer, the route's pure arm, was still running under the mutant
after three and a half hours, against 53 minutes clean.

## After S3's review

### A changed sampler in the state

dec-B980, with the choice it left open. Each Polya-Gamma chain holds one history in place of two booleans
([`LatentHistory`](../../src/bartcore/combiner.hpp)): undrawn until its first sweep has drawn the latents, unchanged
from then on, changed once a row is marked between two sweeps. The state records it as the chain block
`latents.changed`, absent where undrawn and in a state stored before the block, and counts a change made since the last
sweep. A chain whose history is undrawn, as a new sampler's is until its first sweep or the install of a state that
has one, takes the state's history ([`Chain::continueLatents`](../../src/bartcore/chain.hpp)); in any other an install
is a change, as before, and marks every row. So `setState` is a change on a live sampler and the same on its copy or
reload, which hold a state of their own, and every re-creation of an engine (a copy, a reload, a rebuild) still
continues, since it installs into a new one. An install that has to move a tree is a change too, the latents having
been drawn at other fits.

The state also keeps the marks, so that a sampler's copy, its reload and a new sampler given its state go on as it does:
before, the copy drew every row fresh at its first sweep where the original took the step. They are listed by row
number in the block `marked.rows`, written only where some row's shape is past the step's floor
(retired: [`kStepLeastShape`](../../src/bartcore/pgstep.hpp), 700) and a row is marked; a sweep
leaves none marked but the rows out of the likelihood and a close call's. Nothing is added to a sweep. The alternative
was a byte a row on every such fit, whether or not a row is marked, and the sentence in the help instead of the marks.

The R object puts the mask and the forest weights into a new engine ahead of the state, as a live sampler holds them
([`reapplyMirrors`](../../R/dbarts.R)): put in after it, the mask would count as a change to the copy.

### The help on changing data between sweeps

dec-B981. The section "Changing data between sweeps" of `?dbartsSampler` is the text
the maintainer asked for, one idea a sentence, and the item `freshLatentsAfterChange` of
`?dbartsControl` uses its words. Four sentences of it were corrected against the code: a setter
draws no latents, though it can draw a side for missing values; rows out since before the first run come in without a
change only by clearing the mask, a mask that leaves a row out marking it; only a logistic or binomial sampler draws
every row fresh with its leaf scale, an nbinom one doing so when r moves; and setData keeps a logistic, binomial or
nbinom row's latent where the number of rows is unchanged, which the page had contradicted elsewhere.

### The latent loop at small counts

A logistic sweep was 2 to 4 percent slower than main's, about 14 ns a row on arm64, though no row of such a fit reaches
the step. Callgrind puts it in the loop around the unit draws, not in the draws: 230 instructions a row against main's
55, spent asking the rule for the row's case and entering the split, two calls a row, where main drew the unit. The
draws are the same.

[`PolyaGammaRows::draw`](../../src/bartcore/pgrows.hpp) now sums a row's units at once where the rule's answer can only
be the whole split (`isUnitSum`: a whole shape below the step's least and a log-odds below the rejection draw's region,
or a shape of 0, the empty sum), and the rule's cases stand out of line behind it. The rest is inlined in both
families' loops: 93 instructions. `draw` carries `always_inline`, since clang otherwise keeps it out of line; gcc 13
inlines it without one, and both compilers inline `drawUnits` without one. The test reads the row's own shape at its own draw, so it needs nothing kept when weights, trials, the count
response or r change. The alternative was a decision for the whole fit, kept when the shapes are set and read once a
sweep; it could save the 1 ns a row left on x86, and every route that moves a shape would have to keep it.

Whole sweeps at 50 trees, the median ratio to main over eight alternating rounds at 200, 5,000 and 100,000 rows. On
arm64, logistic 1.042 to 1.072 before and 1.001 to 1.018 after, binomial 1.014 to 1.018 before and 0.996 to 1.002
after, nbinom 1.007 to 1.013 before and 0.986 to 1.000 after, every one after within main's own spread (1.03 to 1.06).
On x86, at the engine review's fixes, 0.997 to 1.005, every one within main's own spread (1.002 to 1.022); callgrind
counts the binomial sweep at fewer instructions than main's.

### The engine review's fixes

An install takes the state's history only into a chain whose own is undrawn, and is a change in any other, as every
install was before dec-B980. The rule first built for dec-B980 let a sampler that had not swept go on from every state
given to it, so a copy or a reload treated `setState` as no change where the original counted one. The tests that
encoded that rule now install once, or give `setState` to both the sampler and its continuation. `latentsCanStep` is one
body on the response base, read through each family's `polyaGammaShape`, and a test with mixed shapes, only the last row
or every row but the first past the step's floor, pins that it reads every row's own. A row of shape 0 is the empty sum
under every method and at any log-odds, so `dbartsDrawLatents` gives a weight of 0 no case of its own.
`dbartsWorkingResponse` refuses a count over the cap as `dbartsDrawLatents` does, and says so. The help's cost figure is
the ratio of mean sweep times over whole runs, on against off, after one change, in a binomial sampler of 200 rows and 5
trees on arm64: 3.2 to 3.8 at 3,000 trials a row (six seeds, 128 or 320 sweeps an arm) and 3.1 to 5.6 at 30,000 (five
seeds, 64 or 160 sweeps an arm). The leaf scale's move draws every row fresh at either setting with probability 0.25 a
sweep, and the spread follows the share of the off arm's sweeps at full cost, 0.17 to 0.32; the median sweep costs about
17 times as much on as off at 3,000 trials and 100 to 112 times at 30,000. A first measurement kept the smallest block
mean, which picks the blocks where the move fired least, and overstated the ratio; a logistic sampler given weights of
3,000 on a 0-1 response fits log-odds in the tens to thousands, its rows near separation, and was dropped as a measure.

## Landing

Lands on main on 2026-12-21 by pull request from branch approximate-draws-s3 (dec-B993): S2a (the marks), S2 (each
Polya-Gamma latent drawn exactly by one rule for its row, with F18's precision-form gp leaf) and S3 (fractional
weights, the setters, the fresh latents after a change, and the fix rounds for dec-B979 to dec-B981 and the latent
loop at small counts). S4, S5 and the defaults study continue on a fresh branch from main. The branch's 102 commits
were rebased from f83ea7abc onto main at c5093e861. After them come a test fix (caf4bb066), the renames (3089783de),
the records (96a378439), a help fix (bd93d3da7), the tests the rebase left behind main (e1881a49a, 8854a11f8,
cfcd67805) and the gate results in these records.

Reviews: S2a, LAND after one fix round (scratch/apx-s2a-review/). S2, READY AFTER FIXES on its parts and CLOSED at its
final review (scratch/apx-s2-final-review/). S3, READY after two small fixes (scratch/apx-s3-review/). The fix round
for dec-B979 to dec-B981, LAND after fixes, one of them changing when an install counts as a change
(scratch/apx-fix2-review/); a fresh reviewer then took its fix round, LAND after fixes, and the next, LAND with the
trio bitwise on the reference build (scratch/apx-fix3-review/). The rebase, LAND after fixes
(scratch/apx-land-review/): a tinytest file read a formula sampler's weights slot, and two of its mutants survived.
8854a11f8 and cfcd67805 fix the file and add a test for each mutant, which fails under it
(scratch/apx-land-gates/logs/review-tests-mutant2.log).

The rebase: 11 commits conflicted (scratch/apx-land/conflicts.md). Each conflict but one kept both sides as written.
The one: main keeps a sampler's mask and forest weights as columns of its data, with no `activeRows` or
`forestWeights` field, and puts them back after a state is installed; the branch puts them into a new engine ahead of
the state, so the mask is not counted as a change. The merge keeps the branch's order and main's storage
([`reapplyMirrors`](../../R/dbarts.R)). Two branch tests read the removed field or the formula data's stand-in
weights slot; they now read the data's accessors (caf4bb066). `git range-diff` leaves 86 of the 102 patches unchanged.
Three more test files still used what main had changed, found by the gates and the rebase review: test_pgrows.cpp set
the rescaling option main renamed `rescaleTrees`, the marks inventory gave no standing to main's four bridge entries
for the C API's flat sets (e1881a49a), and test-logistic-weight-swap.R read a formula sampler's weights slot
(8854a11f8). The help's cost of fresh draws now says the rescaling move that draws every row fresh is off under
`rescaleTrees = FALSE` or a held leaf scale (bd93d3da7).

The three baselines recorded on the branch and every cite of a branch commit (the MANIFEST, the workflows, the
mutation battery, the feature matrix, this plan, the ledger, the bench README, the proof scripts) take the rebased
hashes, each `meta.rev` with its file and the values untouched; the map from the branch's hashes is
scratch/apx-land/hashmap.txt. The baselines are now `equivalence-1bef85f4.rds` (current, 57 scenarios),
`equivalence-b46c63c1.rds` (historical) and `bcf-equivalence-b46c63c1.rds` (current, 19).

Gates at the rebased tip, cfcd67805, on the reference machine (arm64 macOS), all passing; logs in
scratch/apx-land-gates/logs/. tests/cpp at e1881a49a, whose tests/cpp and src/ are cfcd67805's: plain, the marks suite
after the inventory fix (the full run before it failed only that check), and under ASan and UBSan, 676 checks with no
diagnostic. The full suite once in one process on the shipped build: 50,353 assertions, 0 failures. The exact gates
of `exact-gates.yaml` in quick, the 60 runs its four jobs list, on the shipped build. On the reference build: the
four snapshot files (27 assertions), the code-path pins (test-simd, test-linear-leaves, test-gp-leaves), and the
trio bitwise against the renamed baselines, 57 of 57, 19 of 19 and 11 of 11 identical, none skipped. lintr, air,
check-rc-codoc, check-win-drift, check-lint-rule, check-doc-freshness and verify-anchors. The records commit after
cfcd67805 changes only docs/; doc freshness passes on it.

The pull request's R-CMD-check failed on every x86 job: test-sweep-check.R stopped where a natural case it expects
to stop ran to the end. The cause was the test, not the engine: its leaf-value cases at an offset of 1e154, and the
logistic ones under k's default prior, stop only on some seeds, on main as on the branch (on x86, probit at 1e154 ran
to the end on 33 of 360 seeds on each; the file's block of natural cases, run under seeds 1 to
60, aborted on 6 seeds on x86 on main and on the branch, and on 5 on arm64). 03267df65 takes offsets of 1e155 and
1e300 and gives the logistic fits a k prior of scale 1e-160; each new case stopped on 300 of 300 seeds on x86 and on
arm64, and a case that does not stop now fails its expectation instead of aborting the file. No draw moves; src/ is
unchanged. Gates at 03267df65: the full suite once on x86 under Ubuntu 24.04 (50,387 assertions) and under Ubuntu
26.04 with CI's gcc 15.2 (50,379), and on arm64 on the reference build with the four snapshot files (50,381), each
with 0 failures; tests/cpp on arm64, plain and under ASan and UBSan. CI on the pull request is the R CMD check
gate.

c7fa2f7ac corrects the help and one message, with no change to src/ and no draw moved. The help says when a logistic or
binomial sampler rescales its trees and what fresh latents cost a run where it does not. Its whole-run figure is
now at the default 75 trees and replaces the one at 5: on against off, after one change, in a binomial sampler of 200
rows and 3,000 trials a row, the ratio of mean sweep times over 320 sweeps an arm was 3.16, 3.23 and 3.99 at three
seeds, the off arm's share of sweeps at full cost 0.28, 0.26 and 0.20. With `rescaleTrees = FALSE` it was 17.3 (one
seed), with no such sweep. The arms alternated on a loaded laptop (load average 25 to 31). Gates at c7fa2f7ac on the
shipped build: test-offset-rows.R and test-capi-frame.R, lint_package, air, check-rc-codoc, check-win-drift,
check-lint-rule and check-doc-freshness.

0996a3f66 answers the review of 03267df65 to 4e2175281. Two later checks in test-sweep-check.R, which read the message
of a natural case, still aborted the file where that case ran to the end; they now fail instead, and a copy of the file
with both cases made to run on finishes with 4 failed expectations, where the file before the fix aborts. Three help
sentences are reworded. Gates at 0996a3f66 on the shipped build: test-sweep-check.R (219 assertions, 0 failures),
lint_package, air, check-rc-codoc, check-win-drift, check-lint-rule, check-doc-freshness and checkRd on both pages.

b7ff323f2 answers the pull request's one failing check, test-math-library.R on x86 Windows: cos(-0x1.47p+29) was off
by 2^-40, where the bounds assume 2^-51. mingw-w64 11.0.1, which Rtools45 links, computes sin and cos by the x87
instructions (its math/x86/sinl_internal.S and cosl_internal.S), whose 66-bit pi is 2^-67.7 below pi, so their error
grows as 2^-69.4 |x| and passes 2^-51 at |x| about 2^18; the formula gives the failing row's error to four digits. Its
tan, sinh, cosh and tanh are Microsoft's, and passed. The largest arguments, by use:

- tan and cos in the closed forms at W < 0: at most pi/2 - 2^-11, by their guard; sin and cos in the small complex
  expm1: at most 1/2, by its branch. Neither is near the limit.
- cos and sin of Im w and 2 Im w, in the complex exponential and the cell bound: they grow with the largest y an
  evaluation takes, at least x^(-1/2), as x falls. Measured at |psi| 0, they first pass 2^16 at 6e-8 of the shape at
  shape 1, falling to about 3.7e-9 from shape 64 up (the same at 193 and 1e6).
- the node's phase Im E: at most about 14 up to x = 25 b in the target and 2.5 b in the proposal, by measurement; past
  the saddle's cap, x about 320 b, it grows with x, to 2e4 at x = 2,500 b.

A row's x is its last latent, and nothing bounds it: `setState` takes any positive one, and a latent drawn at |psi| p is
about b / (2p), so one drawn at |psi| above about 1e7 at shapes near 1, and 1.4e8 from shape 64 up, is small enough. So
the arguments are not bounded where the library is accurate, and the evaluator no longer calls sin or cos past 2^16
([`kTrigLimit`](../../src/bartcore/pgdensity.hpp)): the exponential's ball is then the disk about 0 that holds every
value of that modulus, and a cell's bound leaves cos^2 out. The proof note's (A2s) is stated up to that limit. Where the
limit is passed at a small x the exponential enters times 1 / (1 + e^(2 w_0)), 0 in a double there. No draw should move
on any platform: over 1,634 enclosures at b from 1.001 to 1e9 and 4x/b from 1e-12 to 1e9, the old and new evaluators
agree bitwise on arm64, 299 of them finite with the limit passed; below the limit the calls are the same. Over 16,400
more at 4x/b from 1e-3 to 200, all below the limit, 10 differ, by the last bit of the radius: clang fuses another
multiply and add there, and none differ with -ffp-contract=off. Such a bit can change which level settles a draw, not
the draw, as every level's decision is certified; except that a draw no level settles, a close call, keeps the row's
value, and such a bit could make or undo one, with a negligible chance. (The message of b7ff323f2 says no enclosure
changed, which is wrong by those.) The enclosures do widen at shapes below about 1e-6, which no fit evaluates: the step
takes shapes from 700 (retired: [`kStepLeastShape`](../../src/bartcore/pgstep.hpp)) and the rejection draw calls the evaluator
above 1. The test's references for sin and cos end at the limit, 18 more of them in the last octave, where the x87 error
is at most 2^-52.2, and a failure now names every row that fails. The windows-latest job is the check that they pass
there.

Gates at b7ff323f2 on arm64: the full suite once on the shipped build (50,352 assertions, 0 failures); on the
reference build the four snapshot files, the code-path pins and the trio bitwise (57, 19 and 11, none skipped);
tests/cpp plain and under ASan and UBSan (676 ok lines, no failure, no diagnostic), each of five mutants failing one
of its new checks; and the lint chain with verify-anchors. The evaluator's level 0 takes 10.5 us where it took 10.3.
Logs in scratch/apx-win-trig/logs/.

The review of that commit led to a batch of tests, with no change to the evaluator. The references for sin and cos take
the doubles nearest their last four zeros below 2^16, where the x87 error reaches the result whole. testTrigLimit gains
a cell with the limit inside it, a phase that is not a number and the charge on the disk's radius. tests/cpp takes 158
CPU seconds on arm64, not about 680, and every mutant of the earlier reviews that the cut tests caught still fails: past
128 terms the step floor takes log q's level 2 alone, log f's level 2 at 1e-4 of the mean runs at two shapes and tilts,
not twenty, and the step's chains run 10 steps. Of the 158, 48 are the q pins, the proof's own references, which are not
cut. Two faults the longer tests caught now pass, neither able to change a fit: a cache entry dropped after 2,000 moves,
which costs time, and a cap on nodes times terms that only a shape past any fit's meets. exact-gates-weekly.yaml runs
the tests that run only at home.

Calls: dec-A625, besides dec-A580, dec-A581, dec-A607, dec-A617 and dec-A624. Left open: the mutant that moves the
step's floor by one (shapes in (192, 193]) survives; board items logistic-heavy-weights-k-collapse and
latent-loops-audit (dec-B989).
