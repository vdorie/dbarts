// sim mode psi n seed cells: counts of 4 omega in the cells whose edges the
// file gives (its first line is F(0.64)). mode: t the transcription, p the
// package's source (patched), m1 m2 m3 the planted errors, h the head alone
// at z = psi.
#include "draw.hpp"
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <algorithm>
extern "C" {
#include <external/random.h>
}
int main(int argc, char** argv) {
  std::string mode = argv[1]; double psi = atof(argv[2]); uint64_t n = strtoull(argv[3], 0, 10), seed = strtoull(argv[4], 0, 10);
  FILE* f = fopen(argv[5], "r"); double f64; std::vector<double> e; double q;
  if (fscanf(f, "%lf", &f64) != 1) return 1;
  while (fscanf(f, "%lf", &q) == 1) e.push_back(q);
  fclose(f);
  std::vector<uint64_t> c(e.size() + 1, 0); uint64_t left = 0; Counts k; Mut m; Xo src(seed);
  if (mode == "m1") m.rate = 1; if (mode == "m2") m.noReject = 1; if (mode == "m3") m.samePiece = 1;
  ext_rng* g = nullptr;
  if (mode == "p") { g = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL); ext_rng_setSeed(g, (uint32_t) seed); }
  for (uint64_t i = 0; i < n; ++i) {
    double x = g ? 4 * ext_rng_simulatePolyaGamma(g, psi)
      : mode == "h" ? (psi < 1.5625 ? headSmall(psi, src, k, m) : headLarge(psi, src, k)) : draw4(psi, src, k, m);
    if (!(x > 0)) { printf("BAD %g\n", x); return 2; }
    left += x <= 0.64;
    ++c[std::lower_bound(e.begin(), e.end(), x) - e.begin()];
  }
  double chi = 0, E;
  { E = (double) n / c.size(); for (auto o : c) chi += (o - E) * (o - E) / E; }
  double zl = f64 < 1 ? (left - n * f64) / std::sqrt(n * f64 * (1 - f64)) : 0;
  printf("%s %s n=%llu chi2=%.3f df=%zu zsplit=%.3f outer=%.7f inner=%.6f tail=%.7f formedP=%.3g series=%.6f\n", mode.c_str(), argv[2], (unsigned long long) n, chi, c.size() - 1, zl,
         (double) n / std::max<uint64_t>(k.outer, 1), (double) k.inner / n, (double) k.tail / n, (double) k.formedP / n, (double) k.series / n);
}
