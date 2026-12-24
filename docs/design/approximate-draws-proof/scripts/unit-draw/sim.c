// sim <seed> <cells file> <n>: n draws of PG(1, psi) for each psi of the file ("psi m b_1 .. b_{m-1}"), counted in the
// m cells the bounds cut; prints psi, m, n, the mean, variance and lag-1 covariance about the exact mean, the counts.
// sim sum <seed> <psi> <b> <n>: mean, variance and E exp(-w) of the sum of b draws.
// sim time <seed> <n>: ns a draw. sim tail: the computed tail probability on a grid, in hexadecimal.
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <external/random.h>
double tail_probability(double); int is_tail(double, double);
static ext_rng* gen(int seed) {
  ext_rng* g = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setStandardNormalAlgorithm(g, EXT_RNG_STANDARD_NORMAL_INVERSION, NULL);
  ext_rng_setSeed(g, (uint_least32_t) seed); return g; }
static double exactMean(double psi) { double a = fabs(psi); return a < 1e-8 ? 0.25 : tanh(0.5 * a) / (2 * a); }
int main(int argc, char** argv) {
  if (!strcmp(argv[1], "tail")) { for (int i = 0; i <= 25000; ++i) { double z = i / 1000.0; printf("%a %a\n", z, tail_probability(z)); } return 0; }
  if (!strcmp(argv[1], "time")) {
    ext_rng* g = gen(atoi(argv[2])); long n = atol(argv[3]); double psis[] = {0, 1, 2.5, 3.1, 3.2, 5, 9, 12};
    for (int k = 0; k < 8; ++k) { double best = 1e9, s = 0; for (int r = 0; r < 5; ++r) { clock_t c = clock();
        for (long i = 0; i < n; ++i) s += ext_rng_simulatePolyaGamma(g, psis[k]);
        double e = 1e9 * (double) (clock() - c) / CLOCKS_PER_SEC / n; if (e < best) best = e; }
      printf("|psi| %4.1f  %6.1f ns  (mean %.5f)\n", psis[k], best, s / (5.0 * n)); } return 0; }
  if (!strcmp(argv[1], "sum")) {
    ext_rng* g = gen(atoi(argv[2])); double psi = atof(argv[3]); int b = atoi(argv[4]); long n = atol(argv[5]);
    double m = 0, v = 0, l = 0, l2 = 0, mu = b * exactMean(psi);
    for (long i = 0; i < n; ++i) { double w = 0; for (int j = 0; j < b; ++j) w += ext_rng_simulatePolyaGamma(g, psi);
      double d = w - mu, e = exp(-w); m += d; v += d * d; l += e; l2 += e * e; }
    printf("%.17g %d %ld %.17g %.17g %.17g %.17g\n", psi, b, n, m / n, v / n, l / n, l2 / n); return 0; }
  ext_rng* g = gen(atoi(argv[1])); FILE* fp = fopen(argv[2], "r"); long n = atol(argv[3]); double psi; int m;
  while (fscanf(fp, "%lf %d", &psi, &m) == 2) {
    double* b = malloc(m * sizeof(double)); long* c = calloc(m, sizeof(long));
    for (int i = 0; i < m - 1; ++i) if (fscanf(fp, "%lf", b + i) != 1) return 2;
    double mu = exactMean(psi), s = 0, ss = 0, lag = 0, last = 0;
    for (long i = 0; i < n; ++i) { double w = ext_rng_simulatePolyaGamma(g, psi), d = w - mu;
      int lo = 0, hi = m - 1; while (lo < hi) { int k = (lo + hi) / 2; if (w <= b[k]) hi = k; else lo = k + 1; }
      ++c[lo]; s += d; ss += d * d; lag += d * last; last = d; }
    printf("%.17g %d %ld %.17g %.17g %.17g", psi, m, n, s / n, ss / n, lag / n);
    for (int i = 0; i < m; ++i) printf(" %ld", c[i]); printf("\n"); fflush(stdout); free(b); free(c); }
  return 0; }
