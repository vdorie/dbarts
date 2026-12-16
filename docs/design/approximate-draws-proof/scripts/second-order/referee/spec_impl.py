# The spec's new code, transcribed line by line into the binary64 model of fp.py.
# Tables from rigorous arb values (c3_tables.py's method), not from the author's scripts.
import math
from fractions import Fraction
from math import fabs, frexp, sqrt
from flint import arb, ctx
import fp
from fp import U, up

ctx.prec = 700
_PI = arb.pi()


def _frac(a):
    man, ex = a.mid().man_exp()
    man, ex = int(man), int(ex)
    return Fraction(man) * (Fraction(2) ** ex if ex >= 0 else Fraction(1, 2 ** (-ex)))


def _dd(fr):
    hi = float(fr)
    return (hi, float(fr - Fraction(hi)))


Q_FR = [None] + [_frac(arb(2 * k).zeta(arb(3) / 2) / _PI ** (2 * k)) for k in range(1, 65)]
kQ = [None] + [float(q) for q in Q_FR[1:]]
kQdd = [None] + [_dd(q) for q in Q_FR[1:36]]
kPiSq4dd = _dd(_frac(_PI ** 2 / 4))
_c2 = _frac(9 * _PI ** 2 / 4)
kC2Lo = float(_c2)
if Fraction(kC2Lo) > _c2:
    kC2Lo = math.nextafter(kC2Lo, 0.0)
kInvFact2 = [float(Fraction(1, math.factorial(k + 2))) for k in range(16)]
kSecondNMax = 20
kSecondTheta = 0.125


class SO:
    """prepareSecondOrder; returns None when the spec leaves second_ false."""

    def __init__(self, W0, x, b, stats=None):
        self.ok = False
        self.b = b
        if not (2.0 * x < 2.0 ** 900 and b < 2.0 ** 900):
            return
        a1 = fp.dd_add_fp(kPiSq4dd, W0)
        q = fabs(W0) / kC2Lo * (1.0 + 4.0 * U)
        M1 = 1
        if q > 0.0:
            e = frexp(q)[1]
            M1 = (105 + (-e) - 1) // (-e)
        self.M1 = M1
        p = kQdd[M1]
        for m in range(M1 - 2, -1, -1):
            p = fp.dd_add(kQdd[m + 1], fp.dd_mul_fp(p, -W0))
        self.S1dd = p
        B = fp.dd_div((b, 0.0), a1)
        BS = fp.dd_mul_fp(p, b)
        BT = fp.dd_add(B, BS)
        C = fp.dd_add_fp(fp.dd_neg(BT), 2.0 * x)
        cm = C[0] + C[1]
        cr = up(U * fabs(cm) + 2.0 ** -94 * (2.0 * x + fabs(BT[0])) + 2.0 ** -1000)
        self.a1hi = a1[0]
        self.a2lo = (kC2Lo + W0) * (1.0 - 2.0 * U)
        self.sigma = [None] * (kSecondNMax + 1)
        self.Mmax = 0
        for n in range(2, kSecondNMax + 1):
            v, s, mag, m = 1.0, 0.0, 0.0, 0
            while True:
                t = v * kQ[n + m]
                s += t
                mag += fabs(t)
                rho = q * (n + m) / (m + 1) * (1.0 + 4.0 * U)
                if t == 0.0 or (rho < 0.5 and fabs(t) * rho / (1.0 - rho) <= 2.0 ** -60 * mag):
                    break
                m += 1
                if m + n > 64:
                    return
                v = v * (-W0) * (n + m - 1) / m
            M = m + 1
            self.Mmax = max(self.Mmax, M)
            rS = up((8.0 * M + 8.0) * U * mag + 2.0 * fabs(t) * rho / (1.0 - rho))
            sn = s / n
            self.sigma[n] = (sn, up(rS / n + U * fabs(sn)))
            if n == 2:
                self.s2up = s + rS
        vals = [cm, cr, self.s2up] + [x for n in range(2, kSecondNMax + 1) for x in self.sigma[n]]
        if not all(math.isfinite(v) for v in vals):
            return
        self.c = (cm, cr)
        self.ok = True

    def node(self, dre, dim, stats=None):
        zr, zi = dre / self.a1hi, dim / self.a1hi
        H = fp.clog1pMinus((zr, zi, up(2.25 * U * fp.modUp(zr, zi))))
        r = fp.modUp(dre, dim) / self.a2lo * (1.0 + 4.0 * U)
        N = 2
        while N < kSecondNMax and r ** (N - 1) / ((N + 1) * (1.0 - r)) > 2.0 ** -60:
            N += 1
        tau = up(self.s2up * r ** (N - 1) / ((N + 1) * (1.0 - r)) * (1.0 + 8.0 * U))
        s = (-dre, -dim, 0.0)
        p = (self.sigma[N][0], 0.0, self.sigma[N][1])
        for n in range(N - 1, 1, -1):
            p = fp.cadd((self.sigma[n][0], 0.0, self.sigma[n][1]), fp.cmul(s, p))
        p = (p[0], p[1], up(p[2] + tau))
        D = (dre, dim, 0.0)
        R = fp.csub(H, fp.cmul(fp.cmul(D, D), p))
        return fp.csub(fp.cmulReal(D, self.c[0], self.c[1]), fp.cmulReal(R, self.b, 0.0))


def cexpm1mx(z):
    m = fp.modUp(z[0], z[1]) + z[2]
    if m == 0.0:
        return (0.0, 0.0, 0.0)
    e = frexp(m)[1]
    n = 15 if -e <= 4 else (60 + (-e) - 1) // (-e)
    pr, pi = kInvFact2[n - 1], 0.0
    for k in range(n - 2, -1, -1):
        tr = z[0] * pr - z[1] * pi
        ti = z[0] * pi + z[1] * pr
        pr = kInvFact2[k] + tr
        pi = ti
    z2r = z[0] * z[0] - z[1] * z[1]
    z2i = 2.0 * z[0] * z[1]
    m2 = m * m
    trunc = m2 * m ** n * kInvFact2[n] / (1.0 - m / (n + 3))
    r = m2 * 8.0 * U + trunc * (1.0 + 8.0 * U) + z[2] * m * 1.6488 * (1.0 + 4.0 * U)
    return (z2r * pr - z2i * pi, z2r * pi + z2i * pr, up(r))


def ct_ball(x, w0, b):
    """prepareLeanSecondOrder: (mid, rad) or None."""
    if not (4.0 * x * w0 < 2.0 ** 900 and b < 2.0 ** 900):
        return None
    C = fp.dd_add_fp(fp.twoProd(4.0 * x, w0), -b)
    extra = 0.0
    if w0 <= 325.0:
        e = fp.dd_exp((-2.0 * w0, 0.0))
        s0 = fp.dd_div(e, fp.dd_add_fp(e, 1.0))
        C = fp.dd_add(C, fp.dd_mul_fp(s0, 2.0 * b))
    else:
        extra = 2.0 * b * 2.0 ** -937
    m = C[0] + C[1]
    r = up(U * fabs(m) + 2.0 ** -94 * (4.0 * x * w0 + b) + extra + 2.0 ** -1000)
    if not (math.isfinite(m) and math.isfinite(r)):
        return None
    return (m, r)
