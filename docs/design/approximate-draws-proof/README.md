# The accept-or-keep Polya-Gamma step: proof

"The accept-or-keep Polya-Gamma step: where it keeps the posterior exact, and where it does not" (2026-11-06),
checked by two independent referees. Its source is `texparts/p1.tex` to `p4.tex`; `build.py` joins them, fills
the numbers from `scripts/fill.txt` and the tables it names, and runs pdflatex twice. No PDF is checked in.

```sh
python3 build.py OUTDIR    # writes OUTDIR/proof.tex and OUTDIR/proof.pdf; needs pdflatex on PATH
```

## The engine's evaluator

`s1-evaluator.tex` is a standalone note: what the engine's certified evaluator (src/bartcore/pgdensity.hpp) adds
to the proof's specification, each departure proven, and the cheaper certificate's settings.

```sh
cd OUTDIR && pdflatex s1-evaluator.tex && pdflatex s1-evaluator.tex
```

`nonlean.tex` is a section for that note: the target's node in second-order form, for W0 < 1 and for the lean
target (w0 >= 1), which removes the first-order term exactly so the node's rounding no longer grows as sqrt(b). It
builds the same way. `scripts/second-order/` holds its checks: `target.py` and `balls.py`, a binary64 model of the
evaluator with the new forms; `run.py`, `reach.py`, `stress.py` and `summarize.py`, which wrote the `*_table.txt`
files; and `referee/`, the independent referee's checks of the note and of the build specification.

## The unit draw

`unit-draw.tex`, "The Polya-Gamma unit draw and the exponential it shares: a proof that the draws have the right
distributions" (2026-12-24), is a standalone note. It proves the draw of one unit, PG(1, psi), as
src/external/random.c makes it, with the standard normal of src/external/randomNorm.c, the sum of whole units, the
exponential as -log of a uniform with every draw that takes it, the normal past a bound, and the size of rounding's
part. An independent referee checked the note of 2026-12-23 (`reports/referee5-unit-draw.md`), whose normal was by
inversion, and another the ziggurat, the strips and what rests on them (`reports/referee6-unit-draw.md`). Its list
of what must stay together holds for anyone who changes a constant of that draw. It builds as s1-evaluator.tex does.

`scripts/unit-draw/` holds the checks its appendix names, with their `.out` files. The two that simulate build the
package's C source as it was before the draw went in and put the note's draw into it, one program for the draw and one
for each planted error, so they need a checkout of dbarts at 324dfc7c4 with `./configure` run in it:

```sh
U=docs/design/approximate-draws-proof/scripts/unit-draw
bash $U/build.sh BUILD CHECKOUT                    # BUILD an absolute path; a C compiler and python3
bash $U/run.sh BUILD OUT                           # the simulations: a few minutes on one core
cd $U && BUILD/sim-NONE tail > tail-grid.txt       # the computed tail probabilities, which checks.py reads
VENV/bin/python checks.py
```

`shipped.sh` simulates the draws as the checkout it is in has them, and wrote the `*-shipped.out` files; `normal.py`
checks the tables of the normal draws in src/external:

```sh
bash $U/shipped.sh OUT                             # a few minutes on one core; needs ./configure run in the checkout
VENV/bin/python $U/normal.py
```

`cells.py` wrote `cells.txt`, the cells' exact bounds. `scripts/unit-draw/referee/` holds the referee's
own programs; `PLAN.md` there says what each was for.

## The density's bounds and the rejection draw

`bounds.tex`, "Bounds on the Polya-Gamma density, and the exact draws and decisions that rest on them" (2026-12-26),
is a standalone note: the closed-form bounds and the left series of src/bartcore/pgbounds.hpp, why a decision made
through them is exact with its rounding, the rejection draw from an inverse Gaussian, a row's draw as a sum of
independent parts and the mean draw of src/bartcore/pgdraw.hpp. Whoever changes a constant or an edge of those bounds
starts there. Two independent referees checked it over ten rounds (`reports/referee7-bounds.md`,
`reports/referee8-bounds.md`). A third checked the sum of parts (`reports/referee10-parts.md`) and wrote its proposition
and proof as they stand. Summing draws of smaller shape is published (Windle, Polson and Scott); the size of the parts and
the bound on what their close calls change are the project's own.

`quick-test.tex`, "A test in plain doubles ahead of the Polya-Gamma rejection draw's decision: a proof that no draw
changes" (2026-12-26), rests on it: the test (`decideQuickly`) settles a try only as the enclosures settle it. Its last
section says what each of the test's constants must satisfy and which only cost time. An independent referee checked the
argument (`reports/referee9-quick-test.md`), and a reviewer the note against the code, with the two proofs in bounds.tex
that are newer than its referees' last round: the widening of a library's value and the bias a close call leaves
(`reports/review-quick-test.md`).

Both build as s1-evaluator.tex does.

## Scripts

`scripts/` holds the checks the proof's appendix "Numerical verification" lists, each with the `.out` file it
printed. They need Python 3 and the packages in `requirements.txt` (mpmath and python-flint, for Arb):

```sh
python3 -m venv VENV && VENV/bin/pip install -r requirements.txt
cd scripts && ../VENV/bin/python exact_toys.py
```

Each script's docstring gives its usage; the scripts import one another from `scripts/`, so run them from there.

`scripts/gen_pgdensity_refs.py` writes the engine tests' reference tables, tests/cpp/pgdensity_refs.inc (about
twenty minutes on two processes):

```sh
cd scripts && ../VENV/bin/python -B gen_pgdensity_refs.py ../../../../tests/cpp/pgdensity_refs.inc 2
```

`scripts/gen_pgsecond_refs.py` writes the second-order forms' tables into src/bartcore/pgdensity.hpp, between its
two "generated tables" lines, and the engine tests' references for those forms, tests/cpp/pgsecond_refs.inc (about
ten seconds each):

```sh
cd scripts && ../VENV/bin/python -B gen_pgsecond_refs.py tables ../../../../src/bartcore/pgdensity.hpp
cd scripts && ../VENV/bin/python -B gen_pgsecond_refs.py refs ../../../../tests/cpp/pgsecond_refs.inc
```

`scripts/gen_pgdraw_refs.py` writes those of the stateless draws and their bounds, tests/cpp/pgdraw_refs.inc (about
eight minutes on two processes):

```sh
cd scripts && ../VENV/bin/python -B gen_pgdraw_refs.py ../../../../tests/cpp/pgdraw_refs.inc 2
```

`scripts/gen_pgunit_refs.py` writes the unit draw's quantiles, tests/cpp/pgunit_refs.inc (about ten seconds):

```sh
cd scripts && ../VENV/bin/python -B gen_pgunit_refs.py ../../../../tests/cpp/pgunit_refs.inc 2
```

`scripts/bench/` times today's exact sum and the kernels' per-term costs. From the package root, with R's headers
and library:

```sh
B=docs/design/approximate-draws-proof/scripts/bench; RH=$(R RHOME)
cc -O2 -Isrc/include -Isrc -I$RH/include -o pgbench $B/pgbench.c $B/stubs.c src/external/random.c \
  src/external/randomBase.c src/external/randomNorm.c src/external/pnorm.c -L$RH/lib -lR -lm
cc -O2 -o termbench $B/termbench.c -lm
```

## Referee reports

- `reports/referee1-round3.md`: the first referee's last round on the note.
- `reports/referee2-round4.md`: the second referee's confirmation of every point of that round.
- `reports/referee2-reentry.md`: rows that re-enter the fit, the source of the pseudo-prior route.
- `reports/referee1-reentry.md`, with its exact toy `reports/referee1-reentry-pseudo.R`: the first referee's
  check of it. Both proved the extension invariant for a chain that steps every active row, a returning row
  included, and carries no marks; two later referees (2026-12-18, dec-B962) found the built chain, which draws
  marked rows fresh and steps the rest, not invariant where the step runs when a larger sampler's changes depend
  on the latents, which led to the rule that draws every row fresh after a change (p3, Theorem setters).
- `reports/referee3-marks.md` and `reports/referee4-marks.md`: those two referees' reports of 2026-12-18, the
  second checking the first, each with its base-R toys beside it (`referee3-*.R`, `referee4-*.R`).
- `reports/membership.md`, with `membership-order-*.R`: an independent proof (2026-12-18) that membership drawn with
  the latents integrated out is exact, and the counterexamples to drawing it before an update that reads them, which
  led to the ordering condition of Theorem setters (d) and (e).
- `reports/referee5-unit-draw.md`: the referee's report on unit-draw.tex and, at its end, on the repairs. The two
  changes it still asks for there are in the note.
- `reports/referee6-unit-draw.md`: a second referee's report (2026-12-25), on the note with the ziggurat and the
  strips. Its repairs are in the note; its line numbers are those of the note before them.
- `reports/referee7-bounds.md` and `reports/referee8-bounds.md`: the two referees of bounds.tex, each with the first
  round on its theorems (the second report also the repairs after it) and the last two, on the split, the left series
  from any term and the rule for a try. The rounds between them, not kept, checked the mean draw, f_0 <= a_0, the
  inverse Gaussian draw, the exact rejection and the row at a vanishing latent, and found each sound after repairs.
  Line numbers and section names are those of the versions they read, which also held a use of the inverse Gaussian
  in the step and the choice between the draws.
- `reports/referee9-quick-test.md`: the referee's report on the argument of quick-test.tex. Its six corrections are in the
  note and the tests, and two of its proofs replace longer ones.
- `reports/referee10-parts.md`: the referee's report (2026-12-28) on drawing a row as a sum of rejection draws. Its proposition
  replaces the one first written. Of what it lists under "What else changes", 1 to 5 are in bounds.tex, 6 is in p1.tex
  and 7 in the comment of `drawPieces`. Its option of redrawing only the undecided part is not taken: a row redraws whole.
  The limit of 400 + b/30 pieces in its tables was measured, not built.
- `reports/review-quick-test.md`: the review of the test, its code and both notes as built. Its repairs are in them, but
  for a timed test of the cost (its F4), left out because a build without the quick test draws the same and only
  takes longer.

The reports are the referees' own text, with paths shortened, scripts renamed to those here and lines on housekeeping
cut; where one names `scratch/` or a probe not listed, it was not kept.
