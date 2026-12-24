# For each planted error: its exact cell probabilities, sup |G - F| and the chi-square's noncentrality at n draws
import sys, math
N = float(sys.argv[1]); t = 0.64
Phi = lambda x: 0.5 * math.erfc(-x / math.sqrt(2))
def rho(x):
    s = 0.0
    for n in range(12):
        s += (-1) ** n * (2 * n + 1) * math.exp(-2 * n * (n + 1) / x if x <= t else -n * (n + 1) * math.pi ** 2 * x / 2)
    return s
def B(x, z): return 2 * (math.exp(-z) * Phi((x * z - 1) / math.sqrt(x)) + math.exp(z) * Phi(-(x * z + 1) / math.sqrt(x)))
G5 = [(-0.906179845938664, 0.236926885056189), (-0.538469310105683, 0.478628670499366), (0.0, 0.568888888888889), (0.538469310105683, 0.478628670499366), (0.906179845938664, 0.236926885056189)]
def integ(f, a, b, m=6):
    h = (b - a) / m; return sum(w * f(a + h * (i + 0.5) + h / 2 * x) for i in range(m) for x, w in G5) * h / 2
for ps in ('0', '0.5', '1', '2.5', '3.12', '3.13', '5', '12', '40'):
    L = [float(v) for v in open('q/' + ps)]; F64, e = L[0], L[1:]; z = float(ps) / 2; K = math.pi ** 2 / 8 + z * z / 2
    P = math.pi / (2 * K) * math.exp(-K * t); Q = B(t, z); p = P / (P + Q); A = 1 / (math.cosh(z) * (P + Q))
    def cellsum(G):                                      # G: distribution function of the wrong draw at the edges
        g = [0.0] + [G(x) for x in e] + [1.0]; q = [b - a for a, b in zip(g, g[1:])]
        return max(abs(G(x) - (i + 1) / 1000) for i, x in enumerate(e)), N * sum((v - 1e-3) ** 2 for v in q) / 1e-3
    G2 = lambda x: B(x, z) / (P + Q) if x <= t else 1 - P * math.exp(-K * (x - t)) / (P + Q)
    F = {x: (i + 1) / 1000 for i, x in enumerate(e)}
    G3 = lambda x: F[x] * (1 - p) / F64 if x <= t else 1 - (1 - F[x]) * p / max(1 - F64, 1e-300)
    # a new uniform for the series: accepted with probability 0.99 + 0.01 rho
    c = 0.99 / A + 0.01; G4 = lambda x: (0.99 / A * G2(x) + 0.01 * F[x]) / c
    row = [('m2', *cellsum(G2)), ('m3', *cellsum(G3)), ('fresh', *cellsum(G4))]
    if z < 1.5625:
        lam = 1.8042472
        gx = lambda x: 0.5 * x ** -1.5 * math.exp(-1.80 * (x ** -0.5 - 1.25) - 0.5 * ((x ** -0.5 - lam) ** 2 + z * z * x))
        ed = [5e-3 + (e[0] - 5e-3) * i / 40 for i in range(40)] + [x for x in e if x <= t] + [t]
        cum = [0.0]; cr = [0.0]
        for a, b in zip(ed, ed[1:]): cum.append(cum[-1] + integ(gx, a, b)); cr.append(cr[-1] + integ(lambda x: gx(x) * rho(x), a, b))
        w = (1 - p) / cum[-1]; head = w * cr[-1]; tl = A - (1 - p) * 0 - 0
        tail = (1 - F64) * A                             # accepted mass of the tail piece, which is right
        d = dict(zip(ed, cr)); G1 = lambda x: w * d[x] / (head + tail) if x <= t else 1 - (1 - F[x]) * A / (head + tail)
        row.insert(0, ('m1', *cellsum(G1)))
    print(ps, 'accept', '%.7f' % A, *('%s: sup %.2g noncentrality %.4g;' % r for r in row))
