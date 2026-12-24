# p(z) and the head's distribution by quadrature of g_z; the quantiles of the head alone
import sys
from mpmath import mp, mpf, quad, exp, pi, sqrt, cosh, ncdf
mp.dps = 30
t = mpf(16) / 25
aL = lambda x: pi / 2 * (2 / (pi * x)) ** mpf('1.5') * exp(-1 / (2 * x))
aR = lambda x: pi / 2 * exp(-pi ** 2 * x / 8)
if sys.argv[1] == 'p':
    w = mpf(0)
    for zs in ('0', '0.25', '0.5', '1.25', '1.56', '1.565', '2.5', '3.999', '4', '6', '9', '20'):
        z = mpf(zs)
        Q = quad(lambda x: exp(-z * z * x / 2) * aL(x), [mpf('0.0001'), mpf('0.01'), mpf('0.05'), mpf('0.1'), mpf('0.2'), mpf('0.4'), t])
        P = quad(lambda x: exp(-z * z * x / 2) * aR(x), [t, t + mpf('0.1'), t + mpf('0.5'), 1 + t, 2 + t, 5 + t, 10 + t, 60 + t])
        K = pi ** 2 / 8 + z * z / 2
        Pc = pi / (2 * K) * exp(-K * t); Qc = 2 * (exp(-z) * ncdf((t * z - 1) / sqrt(t)) + exp(z) * ncdf(-(t * z + 1) / sqrt(t)))
        w = max(w, abs(P / Pc - 1), abs(Q / Qc - 1))
        print(zs, 'p =', mp.nstr(P / (P + Q), 15))
    print('closed forms of P and Q against quadrature, largest relative gap', mp.nstr(w, 3))
else:
    z = mpf(sys.argv[2]); k0 = lambda x: x ** mpf('-1.5') * exp(-1 / (2 * x) - z * z * x / 2)
    # cumulative by Gauss-Legendre on a fine grid in y = x^(-1/2), n = y: density 2 exp(-n^2/2 - z^2/(2 n^2)) on (5/4, inf)
    mp.dps = 22
    g = lambda n: exp(-n * n / 2 - z * z / (2 * n * n))
    a = mpf(5) / 4; H = mpf(1) / 32; edges = [a + H * i for i in range(320)]
    seg = [quad(g, [edges[i], edges[i + 1]]) for i in range(319)]; tot = sum(seg)
    out = []; cum = mpf(0); i = 0
    for k in range(1, 1000):                                    # upper tail of n is the lower tail of x
        q = tot * (1 - mpf(k) / 1000)
        # find n with int_a^n = q
        cum = mpf(0); i = 0
        while cum + seg[i] < q: cum += seg[i]; i += 1
        n = edges[i] + H * (q - cum) / seg[i]
        for _ in range(12):
            F = cum + quad(g, [edges[i], n]); d = (q - F) / g(n); n += d
            if abs(d) < mpf(10) ** -17: break
        out.append(1 / n ** 2)
    with open(sys.argv[3], 'w') as f:
        f.write('1.0\n'); [f.write(mp.nstr(x, 20) + '\n') for x in out]
    print('head quantiles at z =', sys.argv[2], mp.nstr(out[0], 8), mp.nstr(out[499], 8), mp.nstr(out[998], 8))
