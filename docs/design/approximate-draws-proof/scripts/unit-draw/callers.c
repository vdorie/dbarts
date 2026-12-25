// callers <seed> <n>: draws that take the shared exponential, sent through their own exact distribution function
// (nmath's) and counted in 200 equal cells; prints name, chi-square on 199 df, sqrt(n) D
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <external/random.h>
#include <external/nmath.h>
double pgamma(double, double, double, int, int); double pnorm5(double, double, double, int, int);
double expo(ext_rng*);
int main(int argc, char** argv) {
  ext_rng* g = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setStandardNormalAlgorithm(g, EXT_RNG_STANDARD_NORMAL_INVERSION, NULL);
  ext_rng_setSeed(g, atoi(argv[1])); long n = atol(argv[2]);
  double par[] = {0, 0, 0.5, 2, 6, 12, 0.02, 0.3, 0.75, 1.0, 1.5, 3, 40, -2.5, -1, 2.8, 2.9}; int kind[] = {0, 1, 1, 1, 1, 1, 2, 2, 2, 2, 2, 2, 2, 1, 1, 1, 1};
  const char* name[] = {"exponential", "normal above", "gamma, shape"};
  for (int k = 0; k < 17; ++k) { long c[200] = {0}; double a = par[k], b = kind[k] == 1 ? pnorm5(-a, 0, 1, 1, 0) : 0;
    for (long i = 0; i < n; ++i) { double u;
      if (kind[k] == 0) u = -expm1(-expo(g));
      else if (kind[k] == 1) u = pnorm5(-ext_rng_simulateLowerTruncatedStandardNormal(g, a), 0, 1, 1, 0) / b;
      else u = pgamma(ext_rng_simulateGamma(g, a, 1.0), a, 1.0, 1, 0);
      int j = (int) (200 * u); ++c[j > 199 ? 199 : j]; }
    double e = n / 200.0, x = 0, D = 0; long cum = 0;
    for (int j = 0; j < 200; ++j) { x += (c[j] - e) * (c[j] - e) / e; cum += c[j]; double d = fabs(cum / (double) n - (j + 1) / 200.0); if (d > D) D = d; }
    printf("%-14s %6.2f  chi2 %6.1f  sqrt(n)D %.3f\n", name[kind[k]], a, x, sqrt(n) * D); }
  return 0; }
