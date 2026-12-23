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
  src/external/randomBase.c src/external/randomNorm.c -L$RH/lib -lR -lm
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

The reports are the referees' own text, with paths shortened and scripts renamed to those here; where one names
`scratch/` or a probe not listed, it was not kept.
