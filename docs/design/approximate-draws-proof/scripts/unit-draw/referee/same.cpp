// the package's patched source against the transcription on one uniform stream, draw by draw
#include "draw.hpp"
#include <cstdio>
#include <cstdlib>
extern "C" {
#include <external/random.h>
}
struct St { Xo x; uint64_t n; St(uint64_t s) : x(s), n(0) {} double operator()() { ++n; return x(); } };
static St* cur;
static double stateful(void* s) { return (*(St*) s)(); }
int main() {
  St a(77), b(77);
  ext_rng_userFunction uf; uf.f.stateful = stateful; uf.state = &b;
  ext_rng* g = ext_rng_create(EXT_RNG_ALGORITHM_USER_UNIFORM, &uf);
  uint64_t diff = 0, out = 0, total = 0; Counts k; Xo pick(5); double worst = 0;
  const double ps[] = {0, 0.5, 1, 2.5, 3.12, 3.125, 3.1249999999999996, 3.13, 5, 7.999999, 8, 12, 40, 1e3, 1e8, 1e100, 1e154, -2.5};
  for (double psi : ps) for (int i = 0; i < 3000000; ++i) {
    double x = draw4(psi, a, k) * 0.25, y = ext_rng_simulatePolyaGamma(g, psi);
    ++total; if (x != y) { ++diff; worst = fmax(worst, fabs(x / y - 1)); }
    if (a.n != b.n) { ++out; printf("streams part at psi %g draw %d\n", psi, i); return 1; }
  }
  printf("draws %llu, values not equal %llu (largest relative gap %.3g), streams apart %llu\n", (unsigned long long) total, (unsigned long long) diff, worst, (unsigned long long) out);
  const double e[] = {NAN, INFINITY, -INFINITY, 1.0000001e154, 1.7e308};
  for (double p : e) printf("psi %g -> %g\n", p, ext_rng_simulatePolyaGamma(g, p));
}
