# Tests, stated before anything was run (2026-12-23)

Exact distribution function: F(x; psi) of 4 omega by numerical inversion of the Laplace transform
cosh(z) / (s cosh sqrt(z^2 + 2s)) on Talbot's contour, in mpmath at 60 or more digits, at two contour sizes that must agree to 1e-20.
Uses only the transform that defines PG(1, psi): no series a_n, no truncation point, no density.

Main test, per |psi| in {0, 0.5, 1, 2.5, 3.12, 3.13, 5, 12, 40}:
- the construction transcribed from the text (D1 to D6, C1 to C3), at least 1e9 draws, uniforms on a 2^-53 grid from
  xoshiro256++, normals by the text's (F4) with R's qnorm;
- chi-square on 1000 cells of equal probability under F (999 df), upper p-value;
- a split at the truncation point: the count of X <= 0.64 against F(0.64), two-sided normal score.
18 p-values. Fail if the least is below 0.05 / 18 = 0.0028. One that fails is run again with a new seed at 4e9 draws and
fails for good if it is below 0.0028 again.

Second run of the same with the package's own source (random.c with the patch put in) and its Mersenne Twister, 1e9 draws each:
same rule. Before it, draw by draw on one uniform stream, the package's source against the transcription: equal to the last bit.

Pieces:
- each head sampler alone (D4 at z = 0, 0.5, 1.25, 1.5624; D5 at z = 1.5625, 2.5, 6, 20), X against Q_x(z) / Q_t(z) computed by
  quadrature of x^(-3/2) exp(-1/(2x) - z^2 x / 2) in mpmath; 1000 cells, 1e9 draws; acceptance rate against the text's formula;
- p(z) against quadrature of g_z; |p - ptilde| on [0, 4] by an own mean-value enclosure in Arb;
- C2 and C3 decisions against the exact comparison in __float128, for random and for scripted uniforms near the thresholds.

Planted errors, each at the same size and the same rule, to show the test sees them:
- M1: E / 1.80 with n - 1.8042472 (a rate wrong by 0.24 percent) (|psi| < 3.125 only);
- M2: every proposal accepted, rho left out;
- M3: a refused proposal goes back to the same piece, not to the choice of piece.
A noncentrality from the exact distribution function is worked out for each, so that a miss is explained.
