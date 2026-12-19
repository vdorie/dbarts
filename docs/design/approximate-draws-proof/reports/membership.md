# A membership step with the latents integrated out is exact

An independent proof (dec-B591), written by S3's reviewer from the engine's code and the help, not from
`p3.tex`. The construction, accept-or-keep latents with marks, is ours; the marginalization argument it
leans on is the textbook one and is written out here in full.

## Setting

One chain. Rows i = 1..n of a logistic fit, response y_i, weight w_i > 0.

- theta: everything the sampler holds but the latents (trees, leaves, k, its random scales). f_i(theta) is the
  fit and psi_i = f_i + offset_i.
- a in {0,1}^n: membership, a_i = 1 in. Prior P(a_i = 1) = p_i, independent of theta.
- L_i(theta) = P(y_i | psi_i)^(w_i). An in row contributes L_i; an out row contributes M_i(theta). The help
  takes M_i = 1.

The target is

    pi(a, theta) = C p(theta) prod_i [p_i L_i(theta)]^(a_i) [(1 - p_i) M_i(theta)]^(1 - a_i).       (1)

With kappa_i = w_i (y_i - 1/2) and g(omega; w) the density of PG(w, 0), the Polya-Gamma identity is

    L_i(theta) = 2^(-w_i) exp(kappa_i psi_i) Integral exp(-omega psi_i^2 / 2) g(omega; w_i) d omega,  (2)

valid for every real w_i > 0, so fractional weights need no separate case. The integrand normalized is the
conditional PG(w_i, |psi_i|), written P_i(. | theta).

A row's stored latent omega_i is defined for out rows too. Let Z_i be 1 if row i is marked.

## The iteration

1. Sweep. With the current a: (1a) the collapsed moves, the rescaling among them, move theta and
   read no latent; a move that changes a fit marks the row. (1b) For each row with a_i = 1: if
   marked, or if the rule picks a fresh method, omega_i ~ P_i(. | theta); otherwise omega_i moves by the step
   S_i(theta; ., .), a kernel with P_i(. | theta) invariant. (1c) theta moves by kernels that leave
   pi(theta | a, omega_in) invariant.
2. Membership. With theta as the sweep left it, independently by row,

        P(a_i = 1 | theta) = p_i L_i / (p_i L_i + (1 - p_i) M_i).                                     (3)

   No latent is read. `setActiveRows` installs a and marks every row it takes out; a row that comes back was
   marked when it left, or was never in and has its first mark still. An out row's draw is skipped and its mark
   kept, so the mark survives any number of sweeps out.

In step 1b, for a fixed method choice: which rows are unmarked and which method the rule picks depend on
(w_i, psi_i, marks) only. The rule reads the shape and psi. The marks read (3)'s outcome and the fits. Neither
reads a stored latent's value, except as noted under "Setting on" and "What is not covered".

## Claim

Write E(a, theta, d omega) = pi(a, theta) prod_{a_i = 1} P_i(d omega_i | theta): the target extended by the
latents of the rows that are in. If (a, theta) ~ pi and, given (a, theta) and the marks, each in and UNMARKED row
has omega_i ~ P_i(. | theta), independently, then the same holds after one iteration. Hence (1) is stationary for
(a, theta), with the setting on or off.

### Proof

*1a.* The rescaling's slice is on the density with latents integrated out, (1) at fixed a; it leaves
pi(theta | a) invariant and reads no omega. If it moves it marks every row; if it does not, theta is unchanged
and the hypothesis on unmarked rows stands. Whether it moved is a function of theta and fresh uniforms. Given
the new theta no claim is made about marked rows.

*1b.* An in row that is marked is drawn from P_i(. | theta). An unmarked in row has omega_i ~ P_i(. | theta) by
hypothesis and gets a fresh draw or S_i, both of which leave P_i invariant. Rows are independent given
(a, theta, marks). So after 1b the in rows are distributed as E, for every value of the marks; averaging over
the marks, (a, theta, omega_in) ~ E. All in rows become unmarked.

*1c.* E is invariant for a kernel that leaves pi(theta | a, omega_in) invariant. By (2),
E ~ p(theta) prod_{a_i=1} p_i 2^(-w_i) exp(kappa_i psi_i - omega_i psi_i^2 / 2) g(omega_i; w_i) times the out
rows' factors, which is the Gaussian working likelihood the trees and leaves use. (With M_i = 1 out rows
contribute nothing to theta's conditional, which is what the mask implements. With M_i depending on theta the
engine's sweep does NOT have the right conditional; M_i may depend on data and on the caller's other unknowns
only.)

*2.* After the sweep (a, theta) ~ pi, and (3) is pi(a' | theta), so (a', theta) ~ pi. This step alone needs only
the theta margin of E. It remains to check the latents of the rows unmarked after it. Such a row i has
a_i = a'_i = 1 (a row that comes in carries a mark, a row that leaves gets one). Given (a, theta), the
omega_i of in rows are independent P_i(. | theta). The vector a' is a function of theta and uniforms independent
of everything else, so conditioning on a' as well changes nothing:

    omega_i | (a, theta, a') ~ P_i(. | theta),   independently over {i : a_i = a'_i = 1}.

P_i does not depend on a, so the a can be averaged out given the marks. That is the hypothesis for the next
iteration. QED

**Setting on.** From the first sweep after a change every row is marked, so 1b is a fresh draw for every in row
and 1b's conclusion needs no hypothesis at all. The claim then also covers a caller whose updates DO read the
latents, as long as they leave E invariant (below).

**A weight moved between 0 and w** is the same step: a weight of 0 skips the draw as the mask does, and the
change marks the row.

**binomial and nbinom.** Replace L_i by the binomial or negative-binomial likelihood, the shape w_i by
w_i n_i or w_i (y_i + r), and kappa_i to match; (2) has the same form. r is drawn with the latents integrated
out and a move of r marks every row, so it belongs to 1a. If r is estimated, L_i in (3) must be the full
likelihood, its terms in r included, because an out row does not contribute them.

## What the latents are between membership and the next sweep

- A row that stayed in: still a draw from P_i(. | theta) at the theta the sweep ended with, since (a, theta,
  omega_in) ~ E after 1c and a' reads theta only.
- A row that left: last draw, read by nothing.
- A row that came IN: the latent it left with, or its starting value. Not a draw given the current theta.

So after membership (a', theta, getLatents()) is NOT a draw from E, only (a', theta) is from pi.

## Is "draw membership last" needed?

It is, for a caller that also has an update that reads the latents, whatever the setting; it is not for a
caller whose every update integrates them out.

Let R be an update of another unknown phi (an offset's intercept, say) from pi(phi | theta, omega_in, a).

- sweep, R, membership: after the sweep the state is E; R leaves E invariant (setting on, or R moves
  every row's offset and so marks every row); membership needs only the (theta, phi) margin. Exact.
- sweep, membership, R: R is applied to a state in which the rows that just came in hold the latents they
  left with. R's invariance is under E and the state is not E. Not exact, and the setting does not help: it acts
  at the next sweep, after R has read the stale values.

**Counterexample, by quadrature.** One logistic row, y = 1, w = 4, log odds mu + phi, mu and phi ~ N(0, 4),
p = 0.5. Sweep: omega fresh if in, then mu | phi, omega. Then R: phi | mu, omega, and membership (3). 40,000
parallel chains, 300 kept iterations (`membership-order-toy2.R`):

| | P(in) | E(phi) |
|---|---|---|
| exact (quadrature) | 0.2199 | 0.3400 |
| membership last | 0.2198 (0.0001) | 0.3394 (0.0007) |
| membership first | 0.2191 (0.0001) | 0.3249 (0.0008) |

**On the engine, setting on.** Six rows, weight 4, p.in 0.8, phi ~ N(0, 4) drawn from its normal conditional given
`getLatents()` and installed by `setOffset`, membership by the help's snippet (`membership-order-engine.R`); the reference is prior importance sampling, with no latents:

| | P(in) | E(phi) |
|---|---|---|
| reference | 0.6276 (0.0002) | 1.115 (0.009) |
| membership last | 0.6269 (0.0006) | 1.130 (0.012) |
| membership first, two seeds | 0.6256, 0.6257 (0.0005) | 0.728 (0.011), 0.758 (0.009) |

**The rule is not about the mask.** Any update that integrates the latents out, followed before the next sweep by
one that reads them, has the same flaw: after the first, the stored latents are no longer draws given the new
values. No mask, log odds mu + phi + g, all three N(0, 4), weight 4; the sweep draws omega and mu, the caller draws
g by Metropolis with omega integrated out and phi given omega (`membership-order-general.R`). By symmetry all three have mean 1.2241:

| | E(mu) | E(phi) | E(g) |
|---|---|---|---|
| phi (reads latents) first | 1.2237 (0.0008) | 1.2256 (0.0009) | 1.2226 (0.0012) |
| g (integrates out) first | 1.2141 (0.0009) | 1.1366 (0.0011) | 1.2766 (0.0016) |

(Where R redraws ALL the retained unknowns at once from their conditional, the error cancels: what leaves with a
row equals in distribution what comes back with it. A first toy of that shape, `membership-order-toy.R`, shows
no bias. It is a special case and not one to rely on.)

## Conditions on the caller

1. One chain: the mask is shared by the sampler's chains, and (3) is written from one chain's fit.
2. (3) uses the fit after the sweep and the CURRENT offset, so an offset update made in between must be in psi.
3. The out rows' likelihood M_i is 1, or it is divided out: the log odds are
   qlogis(p_i) + log L_i - log M_i. M_i may not depend on the sampler's fit.
4. No update reads `getLatents()` between the membership step and the next sweep.
5. If some other update does read them, the setting stays on; and p_i may depend on the caller's other unknowns,
   which then need (1) with their prior.

## Verdict and the sentence the help should carry

The step the help shows is exact as stated when every update of the larger sampler integrates the latents out,
with the setting on or off, at any weight, fractional ones included. The help is incomplete for a larger sampler
that also has an update that reads the latents: its first paragraph calls each kind of update exact and does not say
that their order between two runs matters. `p3.tex` has the same gap: its Theorem on setters covers a step of
one kind at a time, not one of each between two sweeps.

In "Changing data between sweeps", after "or with the latents integrated out (...)":

> When it does both between two runs, the updates that read the latents come first: after the other kind,
> getLatents() returns old values until the next run.

and after the membership example:

> Draw membership after any update that reads the latents. If a row that is out has a likelihood of its own,
> subtract its log from logOdds.

## What is not covered

Irreducibility (it needs 0 < p_i < 1 and the sampler's own), close calls of the step (P(close call) bounds the error),
floating point, and a membership step that reads the latents (which has its own argument: an out row's frozen
latent is a draw from a pseudo-prior only if the odds carry the matching PG(w_i, 0) factor).
