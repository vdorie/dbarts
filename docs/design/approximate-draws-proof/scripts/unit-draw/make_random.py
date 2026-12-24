"""Write random-l2.c: the package's src/external/random.c as it was at 324dfc7c4, with the note's draw in place of the two
proposals it changes, and one #ifdef per mutant that the simulation has to catch.
Usage: python3 make_random.py <src/external/random.c> <out>"""
import sys
s = open(sys.argv[1]).read()
def sub(old, new):
    global s
    assert s.count(old) == 1, (s.count(old), old[:60])
    s = s.replace(old, new)
a = s.index("static double simulateStandardExponential(ext_rng* generator) {")
b = s.index("size_t ext_rng_drawFromDiscreteDistribution(")
s = s[:a] + """static double simulateStandardExponential(ext_rng* generator) {
  return -log(ext_rng_simulateContinuousUniform(generator));
}

""" + s[b:]
a = s.index("    for ( ; ; ) {\n      double e1, e2;")
b = s.index("  } else {\n    // standard Michael")
s = s[:a] + """#ifdef ALT_INVERSION
    // the simpler construction: the truncated normal by inversion
    for ( ; ; ) {
      double n = ext_qnorm(0.10564977366685526 * ext_rng_simulateContinuousUniform(generator), 0.0, 1.0, 1, 0);
      result = 1.0 / (n * n);
      if (result > t) result = t;
      double v = 0.5 * z * z * result;
      double u = ext_rng_simulateContinuousUniform(generator);
      if (u <= 1.0 - v - 1e-12) break;
      if (u <= 1.0 - v + 0.5 * v * v + 1e-12 && u <= exp(-v)) break;
    }
#else
    const double rate = 1.8042472;
    for ( ; ; ) {
#ifdef MUT_RATE        // the proposal's rate is not the one the test uses
      double n = 1.25 + simulateStandardExponential(generator) / 1.75;
#else
      double n = 1.25 + simulateStandardExponential(generator) / rate;
#endif
#ifdef MUT_CENTER      // the distance from the truncation point
      double d = n - 1.25;
#else
      double d = n - rate;
#endif
#ifdef MUT_SQUARE
      result = 0.8 / n;
#else
      result = 1.0 / (n * n);
#endif
#ifdef MUT_TILT        // the mean term left out
      double v = 0.5 * d * d;
#else
      double v = 0.5 * (d * d + z * z * result);
#endif
      double u = ext_rng_simulateContinuousUniform(generator);
#ifdef MUT_LOWER       // accepts by the upper squeeze
      if (u <= 1.0 - v + 0.5 * v * v) break;
#endif
      if (u <= 1.0 - v - 1e-12) break;
#ifdef MUT_UPPER       // rejects by the lower squeeze: exp never decides
      continue;
#endif
      if (u <= 1.0 - v + 0.5 * v * v + 1e-12 && u <= exp(-v)) break;
    }
#endif
""" + s[b:]
sub("      if (ext_rng_simulateContinuousUniform(generator) >\n          mean / (mean + result))",
    """#ifdef MUT_ROOT       // the smaller root's probability with the roots swapped
      if (ext_rng_simulateContinuousUniform(generator) <= mean / (mean + result))
#else
      if (ext_rng_simulateContinuousUniform(generator) > mean / (mean + result))
#endif""")
sub("    if (u <= pgSureAcceptance) return 0.25 * x;", """#ifdef MUT_SURE       // every proposal accepted
    return 0.25 * x;
#endif
    if (u <= pgSureAcceptance) return 0.25 * x;""")
sub("static const double pgSureAcceptance", "static const double pgSureAcceptance __attribute__((unused))")
s += """
double tail_probability(double z) { return pgTailProbability(z); }
int is_tail(double u, double z) { return isTailProposal(u, z); }
double head(ext_rng* g, double z) { return simulateTruncatedInverseGaussian(g, z); }
double expo(ext_rng* g) { return simulateStandardExponential(g); }
"""
open(sys.argv[2], "w").write(s)
