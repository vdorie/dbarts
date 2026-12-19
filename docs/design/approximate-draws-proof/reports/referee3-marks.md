**Verdict: the route fails as the package uses it, for rows whose shape reaches the accept-or-keep step's region.** That is shape above about 200 at moderate |psi|: logistic weights or binomial trials in the hundreds, or nbinom counts in the hundreds. There the extended target is not invariant, so the chain cannot converge to it.

Below that region, the engine draws every row that is in afresh at every sweep. There the route does converge: the target is invariant, and the chain is irreducible and aperiodic. It is Harris recurrent too, given the plain BART sampler's own properties and the condition that every row eventually comes in. But the membership mixes at a rate that falls off exponentially in shape times |psi|, which is Carlin and Chib's own warning about poor pseudo-priors. The help states neither limit.

The kept latent is not the problem. The problem is the fresh draw on re-entry (dec-A581 call 1, ratified 2026-12-16), which came after both earlier referees' proofs.

## The chain

- **State:** (theta, a, omega). Theta is the trees and the outer unknowns, a in {0,1}^n is membership, and omega holds every row's latent, including the kept latents of rows that are out.
- **Target:** prior(theta, a) times, for each row that is in, L_i(theta) PG(omega_i | b_i, psi_i); for each row that is out, PG(omega_i | b_i, 0).
- **One cycle, as built:**
  - L (the latent step, at sweep start): a row that is out is frozen. A marked row that is in gets a fresh exact draw. An unmarked row that is in follows pgrows.hpp's rule, which takes the accept-or-keep step where `stepCostsLess` (b > 64, from the timing table) and not in region (I).
  - T: the trees.
  - M: the help's membership draw given theta and every row's omega.
- **Marks** (chain.hpp `setActiveRows`, `setWeights`; model.hpp `refreshLatents`): a row leaving is marked, and the mark is cleared only when the row is drawn while in. So a row coming back is drawn fresh, and a row staying in is stepped.

## Invariance

**The kept latent is fine.** While a row is out, its kernel is the identity, chosen by the current a, which that kernel does not change. On each slice of fixed a it leaves PG(b, 0) invariant, so the referees' argument holds for the chain they modeled. Their toy (referee1-reentry-pseudo.R, `Klat`) has no marks: a row coming back is stepped from its kept value.

I also re-derived the odds factor for each family: 2^-b exp(kappa psi - omega psi^2/2) with the stated b and kappa, and the C(n,k)^w and Gamma factors. All are correct.

**The fresh draw on re-entry breaks it.** Fix theta and condition on the row being in after M:
- Rows that stayed in have omega with density proportional to c(omega) h(omega). Here c = PG(b, psi), and h is M's probability of keeping the row in, which depends on omega.
- Rows that came back have density proportional to g(omega) h(omega), with g = PG(b, 0).

Under invariance the two mix to p1 c. The build steps the first group with kernel P and replaces the second with c. The result is Z1 (mu P) + (p1 - Z1) c, with mu proportional to c h. That equals p1 c only if mu P = c, which fails unless P is itself a fresh draw.

This is the Carlin and Chib (1995, p. 477) case of "a transition kernel that depends on the M^(g)-values generated": the kernel chosen for omega depends on the previous membership, which the current state does not hold.

**The same flaw is in the proof.** Theorems thm:sweep and thm:rule (p3.tex) list "the marks" among the things the fresh-or-step choice may depend on. Thm:setters(a) rests on that ("whatever the marks choose"). But marks record the past. When the outer step reads omega, the set of rows it changes depends on omega_i given the current state. Thm:setters(b), where the outer step does not read omega, is unaffected.

**Exact finite-state evidence.** I wrote and ran these myself (`Rscript --vanilla`, base R only); the scripts are in scratch/apx-conv-ref/.

| Script | Chain | Result (distance from target, total variation) |
|---|---|---|
| referee3-toy-marks.R | Referee toy with the build's marks | 0.0027 on (theta, a, omega); 0.00087 on (theta, a) |
| referee3-toy-marks.R | Step at every row that is in, or fresh draws at every row that is in | about 1e-14 (exact) |
| referee3-toy-marks-random.R | 2,000 random toys | median 0.0089, max 0.495 |
| referee3-toy-marks-random.R | A step that keeps its value with probability eps | about linear in eps (2e-5 at eps 0.01, 2e-7 at 1e-4) |
| referee3-toy-setter.R | Fixed set of rows; outer step is a Gibbs draw given omega; marks on changed rows only (as `setPredictor` and `setWeights` do) | median 0.017, max 0.357 over 2,000 random toys, so thm:setters(a) fails |
| referee3-toy-int.R | Membership with the latents integrated out, with the build's marks | 1e-16 (exact); 0.0062 without the marks |

So the help's two membership routes need opposite rules for a row coming back, where the step runs. The build serves the integrated-out route.

**The engine probe.** probe-rule.R ran against the existing library scratch/libs/apx-s3 (shipped mode; I used it, I did not build it). Under the default rule at weights 250 and 400, the pseudo-prior loop stepped the rows that stayed in at every sweep, so the case arises without forcing any setting. I did not measure the bias in the engine. At the step's measured acceptance of 0.9998 or more it is likely tiny, but under dec-B583 ("exact is exact") it is still a failure.

## Convergence where invariance holds

This covers shapes at or below 64, fractional shapes below the step's region, and a caller whose setters mark every row each iteration.

- **Irreducible.** For p.in in (0,1), M's conditional is strictly between 0 and 1 at every state. From any state the chain can bring every row in, draw every latent from a density that is positive on (0, inf), and then take any membership a*. The rows that go out then carry kept latents with positive densities. The plain BART sampler, run at a*, then reaches any set of positive mass. Multiplying a kernel by a "stays at a*" probability that is positive everywhere keeps its null sets.
- **No unreachable set.** A kept latent leaves nothing out of reach: every value of an out row's latent is reached through a fresh draw while the row was in. There is no Gelfand-Sahu-style trap.
- **Aperiodic** wherever the plain sampler is, since a is kept with positive probability.
- **Harris recurrent, outlined only.** The package starts at a point of zero mass: a row that has never been in holds w/4. So convergence from almost every start is not enough. It holds if every such row comes in almost surely, which follows from the plain sampler being positive recurrent while the row is out, plus conditional Borel-Cantelli.

**Mixing.** referee3-flip-rate.R (Monte Carlo) gives the per-iteration membership flip rate at a membership probability of 1/2. The integrated-out route flips at 0.5.

| Shape b | psi 2 | psi 4 |
|---|---|---|
| 1 | 0.49 | 0.41 |
| 20 | 0.31 | 0.021 |
| 50 | 0.17 | 3.9e-4 |
| 200 | 0.010 | 4e-19 |

## Findings, ranked

1. **Fatal: the pseudo-prior route is not exact in the step's region.**
   - Where: the second paragraph of "Changing data between sweeps" in man/dbartsSampler-class.Rd; the plan's pseudo-prior bullet; the scope paragraph in p3.tex.
   - The help sentence to change: "is drawn afresh when it comes back in, so a larger sampler that draws the rows' membership with the latents integrated out needs nothing more. One that draws membership given the Polya-Gamma latents ...". The second sentence is what is wrong where the step runs.
   - Fix I'd recommend: drop the pseudo-prior route from the help and point callers to membership with the latents integrated out, which is exact with the build at every shape (referee3-toy-int.R) and mixes at the marginal rate.
   - Alternative: keep the route but require every row that is in to be drawn afresh each iteration. Callers can do that today by calling `setOffset` each iteration, which marks every row (chain.hpp 3194), at the cost of the step's speed.
2. **Fatal for the claim as written: thm:rule, thm:sweep and thm:setters(a) count marks as an allowed selector.**
   - Help sentence to change: "So a larger sampler that changes data between sweeps is exact when it updates its own unknowns from their conditional given the latents". It is false in the step's region whenever the rows a setter changes depend on what the outer step drew. That covers `setPredictor`'s moved rows, `setWeights`' changed rows, `setActiveRows`, and any setter called only on an accept that read the latents.
   - Fix: the theorems should require the choice to be independent of omega_i given the current state.
   - Engine option (my call; alternative: a help-only restriction): `setActiveRows`, `setWeights` and `setPredictor` mark every row on every call, and the help tells callers that read the latents to call them every iteration.
   - Gate: the outer-step exact gate's fractional arms (weights 0.2 to 0.8) cannot catch this, because no row steps there. An arm at shape 256 or more, with `stepKeep` to amplify the effect, would.
3. **Gap: the pseudo-prior route mixes at a rate exponential in shape times |psi|** (table above). The help gives the binomial and nbinom forms without warning. A pseudo-prior PG(b, psi-hat) at a fixed psi-hat per row would fix this, but it is our own construction and would need a proof under dec-B591.
4. **Gap: the earlier invariance proofs no longer match the build.** "Not verified" in docs/plans/approximate-draws.md says "the referees proved the extended target invariant", and p3.tex says "Two independent referees proved this". Both proofs predate the fresh draw on re-entry. Both texts should name the chain the referees proved and say that the build's chain differs.
5. **Minor: order matters for a mixed caller.** A caller who integrates the latents out for membership but reads them elsewhere must draw membership last before the sweep. Otherwise it reads a returning row's stale latent. The help's "exact in neither case" sentence covers this only implicitly.
6. **Minor: the start.** "a row that has never been in holds a starting value until it first comes in" is right. Membership decisions before that first entry are a transient, which goes away only if the row comes in almost surely (needs p.in > 0).

## Not checked

- The plain BART sampler's irreducibility, aperiodicity and Harris recurrence: assumed.
- The step kernel's own invariance, the mean region, close calls, threaded chains, and nbinom with an estimated shape.
- The size of the bias in the engine.
- **Gelfand and Sahu (1994), not read.** DTIC returned 403 and Taylor & Francis is paywalled. Citation: A. E. Gelfand and S. K. Sahu, "On Markov chain Monte Carlo acceleration", JCGS 3(3):261-276, DOI 10.1080/10618600.1994.10474644; it would be saved as scratch/papers/gelfand_sahu-1994.pdf. I relied only on Carlin and Chib's account of it, pp. 476-477, which I read.
- **Incidental, not investigated:** in probe-rule.R, with most rows out at weights 250 to 400, the fits' |psi| ran to between 1e2 and 1e6 within a few sweeps.

Notes are in scratch/apx-conv-ref/progress.md. No process was left running.

Sources: [Southampton eprint record](https://eprints.soton.ac.uk/54072), [DTIC technical report](https://apps.dtic.mil/sti/pdfs/ADA279393.pdf)
