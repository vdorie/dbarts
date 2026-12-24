// scripted uniforms through the package's patched source
#include "draw.hpp"
#include <cstdio>
#include <vector>
extern "C" {
#include <external/random.h>
extern double R_PosInf, R_NegInf;
}
struct S { std::vector<double> v; size_t i = 0; Xo x{3}; };
static double next(void* p) { S* s = (S*) p; double u = s->i < s->v.size() ? s->v[s->i] : s->x(); ++s->i; return u; }
int main() {
  R_PosInf = INFINITY; R_NegInf = -INFINITY;               // R sets these when it starts; the library alone does not
  S s; ext_rng_userFunction uf; uf.f.stateful = next; uf.state = &s; ext_rng* g = ext_rng_create(EXT_RNG_ALGORITHM_USER_UNIFORM, &uf);
  auto go = [&](const char* what, double psi, std::vector<double> v) { s.v = v; s.i = 0; double w = ext_rng_simulatePolyaGamma(g, psi); printf("%-62s psi %-12g 4 omega %.17g uniforms read %zu\n", what, psi, 4 * w, s.i); };
  const double top = 1 - 0x1p-32, eps = 0x1p-53, one = 1 - 0x1p-53, tiny = 5e-324;
  go("normal +inf (both at the top), then random", 5, {0.9, top, top, 0.3});
  go("normal +inf, 53-bit top", 3.125, {0.9, one, one, 0.3});
  go("normal at 1 - 2^-53, larger root", 5, {0.9, top, 1 - 0x1p-26, 0.999});
  go("normal at 1 - 2^-53, smaller root", 3.125, {0.9, top, 1 - 0x1p-26, 1e-9, 0.5});
  go("lowest normal, smaller root", 3.125, {0.9, 0.0, 0.0, 1e-9, 0.9999});
  go("median normal", 3.125, {0.9, 0.5, 0.0, 0.2, 0.9999});
  go("head, exponential's uniform 0 (taken as c0), test at c0", 0, {0.9, 0.0, 0.0, 0.9999999});
  go("head, exponential's uniform 5e-324, test 5e-324", 0, {0.9, tiny, tiny, 0.9999999});
  go("head, exponential's uniform 1 (taken below 1)", 0, {0.9, 1.0, 0.5, 0.5});
  go("head, exponential's uniform 1 - 2^-53", 3.12, {0.9, one, 0.2, 0.5});
  go("tail, uniform 5e-324, final 1 - 2^-53", 0, {0.1, tiny, one});
  go("tail, uniform 1 - 2^-53, final 0.995", 0, {0.1, one, 0.995});
  go("tail, final 0.9945 just under rho(t+) = 0.99458", 0, {0.1, 1 - 1e-12, 0.9945});
  go("tail, final 0.9947 above it: refused, goes back to the piece", 0, {0.1, 1 - 1e-12, 0.9947, 0.9, 0.5, 0.1, 0.5});
  go("largest psi", 1e154, {}); go("next psi", nextafter(1e154, INFINITY), {}); go("beyond", -1e300, {}); go("smallest psi", 5e-324, {});
  Counts k; Xo r(8); double psis[] = {13, 1e2, 1e4, 1e8, 1e50, 1e100, 1e150, 1e154};
  for (double p : psis) { double m = 0, v = 0, mean = 1 / (2 * p) * tanh(p / 2), sd = sqrt((p > 300 ? 2 : (sinh(p) - p) / pow(cosh(p / 2), 2)) / (4 * p) ) / p; int n = 4000000; bool ok = true;
    for (int i = 0; i < n; ++i) { double q = draw4(p, r, k) / 4; ok = ok && q > 0; double d = (q - mean) / sd; m += d; v += d * d; }
    printf("psi %g: z of the mean %.2f, variance ratio %.5f, all above 0 %d\n", p, m / sqrt(n), v / n, ok); }
}
