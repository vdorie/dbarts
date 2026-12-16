# Node-level mutants from spec.md test 6 that remove sub-ulp terms: does node containment catch them?
import math, sys
import spec_impl as S
import c5_nodes as C5   # clean run first
mut = sys.argv[1]
orig_node = S.SO.node
if mut == 'tau0':
    S.up_orig = S.up
    def node(self, dre, dim):
        sv = self.s2up; self.s2up = 0.0
        try:
            return orig_node(self, dre, dim)
        finally:
            self.s2up = sv
    S.SO.node = node
elif mut == 'theta1':
    S.kSecondTheta = 1.0 - 2 ** -40
elif mut == 'trunc0':
    orig = S.cexpm1mx
    kf = list(S.kInvFact2)
    S.kInvFact2 = kf[:]  # truncation uses kInvFact2[n]; zero only that entry use by patching function
    def cexpm1mx(z):
        g = orig(z)
        m = S.fp.modUp(z[0], z[1]) + z[2]
        if m == 0: return g
        e = math.frexp(m)[1]; n = 15 if -e <= 4 else (60 + (-e) - 1) // (-e)
        trunc = m * m * m ** n * kf[n] / (1.0 - m / (n + 3))
        return (g[0], g[1], max(0.0, g[2] - trunc))
    S.cexpm1mx = cexpm1mx
C5.stats.update(so=0, sl=0, worst_so=0.0, worst_sl=0.0, undecided=0)
try:
    for W0 in C5.W0s:
        for b in C5.bs:
            for xf in [1.0, 1 + 2 ** -27, 0.9]:
                C5.run_so(W0, b, xf)
    for w0 in C5.w0s:
        for b in C5.bs:
            for xf in [1.0, 1 + 2 ** -27, 0.9]:
                C5.run_sl(w0, b, xf)
    print(mut, "NOT caught by containment:", C5.stats)
except AssertionError as e:
    print(mut, "caught:", e)
