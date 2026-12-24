"""Write the reference tables of the stateless Polya-Gamma draws' tests, tests/cpp/pgdraw_refs.inc: C initializers
of hex-float doubles, included by tests/cpp/test_pgdraw.cpp after it declares the row types.

- kDrawConstants: the bounds' constants (log 2 pi, log 2 pi / 2, pi^2 / 2, 3 pi^2, 3 pi^2 / 2, log 2 pi^2, phi_f)
  at 60 digits, each as a double-double, in the order the test lists them; phi_f is checked against its series.
- kLogGammaRefs: log Gamma(b) at 60 digits as a double-double.
- kLogGRefs: log g(x), g = f_0 / a_0 with f_0 the PG(b, 0) density by its left alternating series at a precision
  raised until two precisions 40 digits apart agree to 1e-30 in log g, and a_0 its first term.
- kInverseGaussianRefs: the exact inverse-Gaussian draw from (b, |psi|, z, u) by Michael, Schucany and Haas at 80
  digits, the root chosen exactly, rounded to the nearest double; kLevyRefs: (b / (2z))^2 likewise.
- kQuantileCells: the 5% to 95% quantiles of PG(b, psi) by the left series integrated term by term, each term an
  inverse-Gaussian distribution function, at a precision raised from 50 digits until the series at the bracket's
  upper end (mean plus 30 standard deviations plus 10) agrees at two precisions 40 digits apart and is above
  1 - 1e-12; each quantile solved by bisection in log x to 1e-25 relative, then checked 40 digits further: the
  distribution function at the quantile rounded to a double within 1e-14 of its probability.

Usage, from this folder, in the environment of ../requirements.txt:
    python3 -B gen_pgdraw_refs.py ../../../../tests/cpp/pgdraw_refs.inc [NPROC]
NPROC (default 2) worker processes."""
import sys
from multiprocessing import Pool
import mpmath as mp

mp.mp.dps = 60


def hx(v):
    return float(v).hex()


def dd_of(v):
    hi = float(v)
    lo = float(mp.mpf(v) - hi)
    return hi, lo


# ---------------------------------------------------------------------------
# Constants and log-gamma.

def constants():
    with mp.workdps(60):
        pi = mp.pi
        phi_series = mp.nsum(lambda k: -mp.log(1 - mp.mpf(3) / (2 * k * (k - 1))), [2, mp.inf])
        phi_closed = -mp.log(4 * mp.cos(pi * mp.sqrt(7) / 2) / (-6 * pi))
        assert abs(phi_series - phi_closed) < mp.mpf(10) ** -50, (phi_series, phi_closed)
        return [mp.log(2 * pi), mp.log(2 * pi) / 2, pi**2 / 2, 3 * pi**2, 3 * pi**2 / 2, mp.log(2 * pi**2),
                phi_closed]


LGAMMA_B = [2.0**-1074, 1e-300, 1e-10, 0.3, 0.5, 1.0, 1.4616321449683623, 2.0, 2.5, 9.999999999999998, 10.0,
            10.5, 1e3, 1e100, 2.0**1013]


# ---------------------------------------------------------------------------
# log g by the left series.

def log_f0_left(b, x):
    """log f_0(x) by the left alternating series, terms summed until they are below 10^-(dps+5) of the largest and
    decreasing."""
    b = mp.mpf(b)
    x = mp.mpf(x)
    tot = mp.mpf(0)
    big = mp.mpf(0)
    lgb = mp.loggamma(b)
    prev = None
    n = 0
    tol = mp.mpf(10) ** -(mp.mp.dps + 5)
    while True:
        la = (mp.loggamma(n + b) - lgb - mp.loggamma(n + 1) + mp.log(2 * n + b) - mp.log(2 * mp.pi * x**3) / 2
              - (2 * n + b) ** 2 / (8 * x))
        a = mp.exp(la)
        tot += a if n % 2 == 0 else -a
        big = max(big, a)
        if prev is not None and a < prev and a < tol * big:
            break
        prev = a
        n += 1
    return (b - 1) * mp.log(2) + mp.log(tot)


def log_a0(b, x):
    b = mp.mpf(b)
    x = mp.mpf(x)
    return (b - 1) * mp.log(2) + mp.log(b) - mp.log(2 * mp.pi) / 2 - mp.mpf(3) / 2 * mp.log(x) - b * b / (8 * x)


def log_g(args):
    b, x = args
    dps = 50 + int(mp.pi**2 * x / 2 / mp.log(10)) + 20
    while True:
        with mp.workdps(dps):
            v1 = log_f0_left(b, x) - log_a0(b, x)
        with mp.workdps(dps + 40):
            v2 = log_f0_left(b, x) - log_a0(b, x)
        if abs(v1 - v2) < mp.mpf(10) ** -30:
            with mp.workdps(dps + 40):
                return dd_of(v2)
        dps += 40


def log_g_points():
    pts = []
    # the upper end's pins: [1 + 2/phi, 9) and past 9
    for phi in (0.3, 0.6, 0.99):
        start = float(mp.ceil((1 + 2 / mp.mpf(phi)) * 1000) / 1000)
        for y in (start, 8.5, 9.0, 12.0, 30.0):
            pts.append((phi, y))
    # the brackets: both sides of x_L(b) and of 1 + 2/b, and far out
    grid = {
        1e-10: (1e-21, 1e-3, 0.0212, 0.25, 3.0, 8.9, 9.0, 100.0),
        1e-3: (1e-8, 0.05, 0.1, 0.5, 3.0, 8.9, 9.0),
        0.3: (0.05, 0.25, 0.5, 2.0, 7.0, 8.0, 8.9),
        0.99: (0.1, 0.45, 1.0, 2.9, 3.1, 8.9, 9.0),
        1.0: (0.1, 0.9, 1.0, 3.0, 5.0, 9.0, 20.0),
        2.5: (0.2, 1.0, 1.5, 3.0, 6.0, 12.0),
        64.0: (1.0, 7.7, 7.8, 15.0, 25.0),
        300.0: (5.0, 26.0, 27.0, 40.0),
    }
    for b, xs in grid.items():
        for x in xs:
            pts.append((b, x))
    return pts


# ---------------------------------------------------------------------------
# The inverse-Gaussian and Levy draws, exactly.

IG_POINTS = [
    (1.0, 5.0, 0.3, 0.4), (1.0, 5.0, 0.3, 0.97), (1e-300, 1e295, 1.5, 0.2), (1e-300, 1e295, 1.5, 0.9),
    (2.0**52 - 1, 1e50, -2.0, 0.3), (2.0**52 - 1, 1e50, -2.0, 0.999), (1e-6, 1.0, 0.7, 0.3), (1e-6, 1.0, 0.7, 0.95),
    (3.0, 4.0, 38.0, 0.5), (3.0, 4.0, 38.0, 1e-9), (3.0, 4.0, 1e-160, 0.3), (3.0, 4.0, 0.0, 0.3),
    (1e10, 30.0, 2.0**64, 0.25), (1e10, 30.0, 2.0**64, 1e-30), (0.5, 1e6, -1.1, 0.6), (1e-200, 1e215, 0.01, 0.7),
]
LEVY_POINTS = [(1e-160, 1e-170), (1.0, 0.5), (0.3, -2.5), (1e-10, 1e-12), (2.0, 38.0)]


def ig_exact(b, a, z, u):
    with mp.workdps(80):
        b, a, z, u = mp.mpf(b), mp.mpf(a), mp.mpf(z), mp.mpf(u)
        P = b * a
        V = z * z
        S = mp.sqrt(V * (V + 2 * P))
        D = P + V + S
        x1 = P / D
        if u * (1 + x1) <= 1:
            y = b * b / (2 * D)
        else:
            y = b * D / (2 * a * P)
        assert abs(u * (1 + x1) - 1) > mp.mpf(2) ** -40, 'u too near the tie'
        return float(y)


def levy_exact(b, z):
    with mp.workdps(80):
        return float((mp.mpf(b) / (2 * mp.mpf(z))) ** 2)


# ---------------------------------------------------------------------------
# Quantiles.

def pg_cdf(x, b, a):
    """P(X <= x), X ~ PG(b, a): the left series integrated term by term. The n-th term of the density times the tilt is
    2 cosh^b(a/2) coef_n e^(-c a) IG(x; c / a, c^2), c = n + b/2, coef_n = 2^(b-1) Gamma(n + b) / (Gamma(b) n!); the
    inverse Gaussian's distribution function is Phi((x a - c) / sqrt x) + e^(2 c a) Phi(-(x a + c) / sqrt x)."""
    x = mp.mpf(x)
    sx = mp.sqrt(x)
    lpref = mp.log(2) + b * mp.log(mp.cosh(a / 2)) + (b - 1) * mp.log(2) - mp.loggamma(b)
    tot = mp.mpf(0)
    big = mp.mpf(0)
    prev = None
    n = 0
    tol = mp.mpf(10) ** -(mp.mp.dps + 5)
    while True:
        c = n + b / 2
        lw = lpref + mp.loggamma(n + b) - mp.loggamma(n + 1)
        t = mp.exp(lw - c * a) * mp.ncdf((x * a - c) / sx) + mp.exp(lw + c * a + mp.log(mp.ncdf(-(x * a + c) / sx)))
        tot += t if n % 2 == 0 else -t
        big = max(big, t)
        if prev is not None and t < prev and t < tol * big and n > 2:
            break
        prev = t
        n += 1
    return tot


def pg_mean(b, a):
    return b / 4 if a == 0 else b * mp.tanh(a / 2) / (2 * a)


def quantile(b, a, p, lo, hi):
    llo, lhi = mp.log(lo), mp.log(hi)
    while lhi - llo > mp.mpf(10) ** -25 * max(1, abs(lhi)):
        mid = (llo + lhi) / 2
        if pg_cdf(mp.exp(mid), b, a) < p:
            llo = mid
        else:
            lhi = mid
    return mp.exp((llo + lhi) / 2)


QUANTILE_CELLS = (
    # kind 0: the rejection draw of the shape: small shapes, the Levy form's tilt, whole shapes
    [(0, b, psi) for b, psi in [(1e-10, 0.0), (1e-10, 1e6), (1e-5, 0.0), (1e-5, 50.0), (1e-3, 0.0), (1e-3, 2.0),
                                 (0.05, 0.0), (0.05, 3.0), (0.2, 0.0), (0.2, 1.0), (0.5, 0.0), (0.5, 4.0),
                                 (0.99, 0.0), (0.99, 1.0), (1e-10, 1e3), (1e-8, 50.0),
                                 (1.0, 4.61), (1.0, 20.0), (2.0, 5.30), (2.0, 20.0), (64.0, 8.77), (64.0, 20.0),
                                 (300.0, 10.32), (300.0, 20.0)]]
    # kind 1: the split
    + [(1, b, psi) for b in (2.5, 10.5, 100.5) for psi in (0.0, 1.0, 3.0)]
    # kind 2: whole units, next to an edge of the rule: the least shapes and log-odds of the rejection draw, its mean
    # tries, and few units far out; kind 3: the rejection draw across the same edges, and a shape that is not whole
    + [(2, b, psi) for b, psi in [(1.0, 4.61), (1.0, 20.0), (7.0, 4.5), (7.0, 12.0), (20.0, 5.99), (24.0, 4.5),
                                  (50.0, 4.49), (300.0, 5.69), (4999.0, 7.42)]]
    + [(3, b, psi) for b, psi in [(8.0, 6.0), (8.0, 12.0), (20.0, 6.0), (25.0, 4.5), (50.0, 4.5),
                                  (100.0, 4.61), (300.0, 5.71), (5.5, 4.5), (1.5, 4.5),
                                  (5000.0, 7.42)]])


def pg_var(b, a):
    return b / 24 if a == 0 else b * (mp.sinh(a) - a) / (4 * a**3 * mp.cosh(a / 2) ** 2)


def quantile_cell(cell):
    """The cell's 19 quantiles, at a precision raised until the distribution function at the bracket's upper end agrees
    at two precisions 40 digits apart (the series cancels more the further out x is)."""
    kind, b, psi = cell
    dps = 50
    while True:
        with mp.workdps(dps):
            bm, a = mp.mpf(b), mp.mpf(psi)
            hi = pg_mean(bm, a) + 30 * mp.sqrt(pg_var(bm, a)) + 10
            c1 = pg_cdf(hi, bm, a)
        with mp.workdps(dps + 40):
            c2 = pg_cdf(hi, mp.mpf(b), mp.mpf(psi))
        if abs(c1 - c2) < mp.mpf(10) ** -30:
            break
        dps += 40
    assert c2 > 1 - mp.mpf(10) ** -12, ('upper bracket', cell)
    with mp.workdps(dps):
        qs = [quantile(mp.mpf(b), mp.mpf(psi), mp.mpf(k) / 20, mp.mpf(10) ** -400, hi) for k in range(1, 20)]
    # each quantile rounded to a double, its probability 40 digits further within 1e-14 of k / 20
    with mp.workdps(dps + 40):
        for k, q in enumerate(qs, 1):
            err = abs(pg_cdf(mp.mpf(float(q)), mp.mpf(b), mp.mpf(psi)) - mp.mpf(k) / 20)
            assert err < mp.mpf(10) ** -14, ('quantile check', cell, k, err)
    return kind, b, psi, [float(q) for q in qs]


def main(out, nproc):
    # the cheap tables first, so a failed assertion costs no pool work
    ig = [ig_exact(*pt) for pt in IG_POINTS]
    levy = [levy_exact(*pt) for pt in LEVY_POINTS]
    pool = Pool(nproc)
    lg_pts = log_g_points()
    lg = pool.map(log_g, lg_pts)
    cells = pool.map(quantile_cell, QUANTILE_CELLS)
    pool.close()
    with open(out, 'w') as fh:
        w = fh.write
        w('// Generated by docs/design/approximate-draws-proof/scripts/gen_pgdraw_refs.py; do not edit.\n')
        w('// Regenerate from that folder: python3 -B gen_pgdraw_refs.py ../../../../tests/cpp/pgdraw_refs.inc\n\n')
        w('const DdRef kDrawConstants[] = {\n')
        for v in constants():
            hi, lo = dd_of(v)
            w('    {%s, %s},\n' % (hx(hi), hx(lo)))
        w('};\n\n')
        w('const LogGammaRef kLogGammaRefs[] = {\n')
        for b in LGAMMA_B:
            with mp.workdps(60):
                hi, lo = dd_of(mp.loggamma(mp.mpf(b)))
            w('    {%s, %s, %s},\n' % (hx(b), hx(hi), hx(lo)))
        w('};\n\n')
        w('const LogGRef kLogGRefs[] = {\n')
        for (b, x), (hi, lo) in zip(lg_pts, lg):
            w('    {%s, %s, %s, %s},\n' % (hx(b), hx(x), hx(hi), hx(lo)))
        w('};\n\n')
        w('const InverseGaussianRef kInverseGaussianRefs[] = {\n')
        for (b, a, z, u), y in zip(IG_POINTS, ig):
            w('    {%s, %s, %s, %s, %s},\n' % (hx(b), hx(a), hx(z), hx(u), hx(y)))
        w('};\n\n')
        w('const LevyRef kLevyRefs[] = {\n')
        for (b, z), y in zip(LEVY_POINTS, levy):
            w('    {%s, %s, %s},\n' % (hx(b), hx(z), hx(y)))
        w('};\n\n')
        w('const QuantileCell kQuantileCells[] = {\n')
        for kind, b, psi, qs in cells:
            w('    {%d, %s, %s, {%s}},\n' % (kind, hx(b), hx(psi), ', '.join(hx(q) for q in qs)))
        w('};\n')


if __name__ == '__main__':
    main(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 2)
