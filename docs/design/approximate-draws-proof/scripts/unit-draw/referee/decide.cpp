// C1, C2, C3 against the exact comparison in __float128, uniforms drawn close to each threshold as well as at random
#include "draw.hpp"
#include <cstdio>
#include <algorithm>
typedef __float128 Q;
static Q Phiq(Q x) { return erfcq(-x / sqrtq(2)) / 2; }
static Q pq(double zd) { Q z = zd, t = Q(16) / 25, K = M_PIq * M_PIq / 8 + z * z / 2, r = Q(4) / 5;
  Q H = 4 * K / M_PIq * expq(K * t) * (expq(-z) * Phiq((t * z - 1) / r) + expq(z) * Phiq(-(t * z + 1) / r)); return 1 / (1 + H); }
static Q rhoq(double xd) { Q x = xd, s = 0; bool l = xd <= 0.64;
  for (int n = 0; n < 40; ++n) { Q e = l ? -2 * Q(n) * (n + 1) / x : -Q(n) * (n + 1) * M_PIq * M_PIq * x / 2; Q r = (2 * n + 1) * expq(e); s += n & 1 ? -r : r; if (r < 1e-40Q) break; } return s; }
int main() {
  Xo r(99); Counts k; Mut m;
  uint64_t bad[3] = {0, 0, 0}, near[3] = {0, 0, 0}; double gap[3] = {0, 0, 0};
  const double w[] = {1, 1e-2, 1e-4, 2e-6, 1e-6, 1e-8, 1e-10, 3e-12, 1e-12, 1e-13, 1e-14};
  auto close = [&](Q thr, int i) { double u = i == 0 ? r() : (double) (thr + (Q) (w[i] * (2 * r() - 1))); return std::min(1 - 0x1p-53, std::max(0x1p-53, u)); };
  auto rec = [&](int j, bool got, Q thr, double u) { ++near[j]; if (got != (Q(u) <= thr)) { ++bad[j]; gap[j] = std::max(gap[j], (double) fabsq(thr - u)); } };
  for (int rep = 0; rep < 1500000; ++rep) for (int i = 0; i < 11; ++i) {
    { double z = rep % 3 == 0 ? 4 + 8 * r() : 4 * r(); if (rep % 1000 == 0) z = rep % 3000 ? 4 : std::nextafter(4, 0); Q p = pq(z); double u = close(p, i); rec(0, choose(u, z, k), p, u); 
      if (z < 4) { u = std::min(1 - 0x1p-53, std::max(0x1p-53, ptilde(z) + (rep & 1 ? 1e-6 : -1e-6) + 1e-15 * (r() - 0.5))); rec(0, choose(u, z, k), p, u); } else { u = 0.0127 + 1e-15 * (r() - 0.5); rec(0, choose(u, z, k), p, u); } }
    { double z = 1.5625 * r(), U = rep % 5 ? r() : pow(2, -53 * r()), n = 1.25 - log(U) / 1.8042472, d = n - 1.8042472, x = 1 / (n * n), v = 0.5 * (d * d + z * z * x);
      Q nq = Q(1.25) - logq(U) / Q(1.8042472), vq = ((nq - Q(1.8042472)) * (nq - Q(1.8042472)) + Q(z) * z / (nq * nq)) / 2, thr = expq(-vq);
      double u = close(thr, i); rec(1, below(u, v), thr, u);
      if (v < 1) { u = 1 - v + (rep & 1 ? -1e-12 : v * v / 2 + 1e-12) + 1e-15 * (r() - 0.5); if (u < 1) rec(1, below(u, v), thr, u); } }
    { double x = rep % 4 == 0 ? 0.64 * r() : rep % 4 == 1 ? 0.64 - 0.01 * r() * r() : rep % 4 == 2 ? 0.64 + 0.05 * r() * r() : 0.64 + 20 * r();
      if (rep % 1000 == 0) x = 0.64; if (rep % 1000 == 1) x = std::nextafter(0.64, 1); if (rep % 1000 == 4) x = pow(10, -150 * r()); if (rep % 1000 == 3) x = 600 * r() + 0.7;
      Q thr = rhoq(x); double u = close(thr, i); rec(2, accept(u, x, r, k, m), thr, u); }
  }
  for (int j = 0; j < 3; ++j) printf("C%d: %llu decisions, %llu differ from the exact comparison, the uniform then within %.3g of the threshold\n", j + 1, (unsigned long long) near[j], (unsigned long long) bad[j], gap[j]);
}
