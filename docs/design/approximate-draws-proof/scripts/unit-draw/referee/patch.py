# main's random.c with the draw of unit-new-draws.patch's two changes: the exponential and the head below z = 1/t
s = open('src/random.c').read()
a = s.index('static double simulateStandardExponential(ext_rng* generator) {')
b = s.index('size_t ext_rng_drawFromDiscreteDistribution(')
s = s[:a] + '''static double simulateStandardExponential(ext_rng* generator) {
  return -log(ext_rng_simulateContinuousUniform(generator));
}

''' + s[b:]
a = s.index('    for ( ; ; ) {\n      double e1, e2;'); b = s.index('  } else {\n    // standard Michael')
s = s[:a] + '''    const double rate = 1.8042472;
    for ( ; ; ) {
      double n = 1.25 + simulateStandardExponential(generator) / rate;
      double d = n - rate;
      result = 1.0 / (n * n);
      double v = 0.5 * (d * d + z * z * result);
      double u = ext_rng_simulateContinuousUniform(generator);
      if (u <= 1.0 - v - 1e-12) break;
      if (u <= 1.0 - v + 0.5 * v * v + 1e-12 && u <= exp(-v)) break;
    }
''' + s[b:]
open('src/random_new.c', 'w').write(s)
