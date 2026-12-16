"""TargetDensity of pgdensity.hpp at 1121a40cf (prepare, nodeExponent), ported
to binary64 Python, plus the second-order forms of nonlean.tex:

  form 'old': the code as it stands;
  form 'so' : the second-order (partial-fraction) form where W0 < 1 and b >= 1,
              the lean path unchanged;
  form 'new': 'so' plus the second-order lean form where w0 >= 1.

Each node exponent is a ball (re, im, r). The lead is taken from mpmath (its
radius by the code's formula); it does not enter the node bound."""
import math
from math import fabs, sqrt, ldexp, frexp, exp, log, log1p, cosh, tanh, tan, cos, inf
import mpmath as mp
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from balls import *


def cosh(v):
    try:
        return math.cosh(v)
    except OverflowError:
        return inf

mp.mp.dps = 60

# ------------------------------------------------------------------ constants
def _dd(v):
    hi = float(v)
    lo = float(v - mp.mpf(hi))
    return (hi, lo)


def _q(k):
    """Q_k = sum_{j>=2} (pi^2 (j - 1/2)^2)^-k = P_k - (4/pi^2)^k,
    P_k = (2^{2k} - 1) zeta(2k) / pi^{2k}."""
    # the difference cancels about 0.95 k decimal digits: work at 250
    with mp.workdps(250):
        P = (mp.mpf(2) ** (2 * k) - 1) * mp.zeta(2 * k) / mp.pi ** (2 * k)
        v = P - (4 / mp.pi ** 2) ** k
        # cross-check for k >= 8 by the direct sum over 2 <= j <= 400, whose
        # dropped tail is below (1.5 / 400)^(2k) * 400 relative
        if k >= 8:
            d = mp.fsum((mp.pi ** 2 * (j - mp.mpf(1) / 2) ** 2) ** (-k) for j in range(2, 401))
            assert abs(v - d) <= mp.mpf(10) ** -30 * v, k
        return +v


KQ = 64
Q_MP = [None] + [_q(k) for k in range(1, KQ + 1)]
Q_DD = [None] + [_dd(v) for v in Q_MP[1:]]
Q_D = [None] + [float(v) for v in Q_MP[1:]]
PI2_4_DD = _dd(mp.pi ** 2 / 4)
# a lower bound on c'_2 = 9 pi^2 / 4 as a double
C2LO = float(9 * mp.pi ** 2 / 4)
if mp.mpf(C2LO) > 9 * mp.pi ** 2 / 4:
    C2LO = math.nextafter(C2LO, 0.0)
GATE = float(os.environ.get('SO_GATE', '1'))
NMAX = 20  # tail coefficients S_2 .. S_NMAX
THETA = 0.125  # the second-order form is used while |Delta| <= a_2 / 8
INVFACT2 = [1.0 / math.factorial(k + 2) for k in range(20)]  # 1/(k+2)!, rounded


def roundDown24(v):
    f, e = frexp(v)
    return ldexp(math.floor(ldexp(f, 24)), e - 24)


def sumsT(W):
    P = [float.fromhex(h) for h in (
        '0x1.0000000000000p-1', '0x1.5555555555555p-3', '0x1.1111111111111p-4',
        '0x1.ba1ba1ba1ba1cp-6', '0x1.664f4882c10fap-7', '0x1.226e355e6c23dp-8',
        '0x1.d6d3d0e157de0p-10', '0x1.7da36452b75e3p-11', '0x1.3558248036744p-12',
        '0x1.f57d7734d1664p-14', '0x1.967e18afcafadp-15', '0x1.497d8eea25259p-16',
        '0x1.0b132d39a6050p-17', '0x1.b0f72d3ee24e9p-19', '0x1.5ef2da474e5b7p-20')]
    if fabs(W) <= 0.1:
        a = b = 0.0
        for n in range(12, -1, -1):
            a = P[n] - W * a
            b = (n + 1) * P[n + 1] - W * b
        return True, a, b
    if W > 0.0:
        r = sqrt(W)
        th = tanh(r)
        ch = cosh(r)
        return True, th / (2.0 * r), (th - r / (ch * ch)) / (4.0 * r * W)
    v = sqrt(-W)
    if not (0.5 * PI - v > 2.0 ** -11):
        return False, 0.0, 0.0
    tn = tan(v)
    cs = cos(v)
    return True, tn / (2.0 * v), (v / (cs * cs) - tn) / (4.0 * v * (-W))


def logCoshSqrt(W):
    if W >= 0.0:
        w = sqrt(W)
        e = exp(-2.0 * w)
        l = log1p(e)
        v = w - KLOG2 + l
        return v, 8.0 * UL * (w + KLOG2 + l) + 2.0 ** -1000
    v = sqrt(-W)
    c = cos(v)
    l = log(c)
    return l, 4.0 * UL * (fabs(l) + 1.0 + tan(v) * v) + 2.0 ** -1000


class Target:
    def __init__(self, b, psi):
        self.b = float(b)
        self.a = 0.5 * fabs(float(psi))

    # -------------------------------------------------------------- prepare
    def prepare(self, x):
        b = self.b
        self.x = x
        c = 4.0 * x / b
        if c < 1.0:
            lo, hi = 0.0, 1.0 / c
            w = sqrt(3.0 * (1.0 - c)) if c > 0.99 else min(hi, 1.0 / c)
            for _ in range(100):
                th = tanh(w)
                f = th - c * w
                if f > 0.0:
                    lo = w
                else:
                    hi = w
                ch = cosh(w)
                fp = 1.0 / (ch * ch) - c
                wn = w - f / fp
                if not (wn > lo and wn < hi):
                    wn = 0.5 * (lo + hi)
                if fabs(wn - w) <= 1e-15 * w:
                    w = wn
                    break
                w = wn
            f, e = frexp(w)
            self.w0 = ldexp(float(round(ldexp(f, 26))), e - 26)
            self.v = 0.0
            self.W0 = self.w0 * self.w0
        elif c > 1.0:
            lo, hi = 0.0, 0.5 * PI
            v = sqrt(3.0 * (c - 1.0)) if c < 1.01 else 0.5 * PI * (1.0 - 1.0 / c)
            for _ in range(100):
                f = tan(v) - c * v
                if f < 0.0:
                    lo = v
                else:
                    hi = v
                cs = cos(v)
                fp = 1.0 / (cs * cs) - c
                vn = v - f / fp
                if not (vn > lo and vn < hi):
                    vn = 0.5 * (lo + hi)
                if fabs(vn - v) <= 1e-15 * v:
                    v = vn
                    break
                v = vn
            f, e = frexp(v)
            self.v = ldexp(math.floor(ldexp(f, 26)), e - 26)
            if not (self.v < float.fromhex('0x1.91ffp+0')):
                self.v = float.fromhex('0x1.91ffp+0')
            self.w0 = 0.0
            self.W0 = -self.v * self.v
        else:
            self.w0 = self.v = self.W0 = 0.0
        W0 = self.W0
        T1 = W0 + 0.25 * PI2
        target = max(W0, 0.5 * T1)
        self.rho = roundDown24(sqrt(target) * (1.0 - 4.0 * U))
        self.rho2 = self.rho * self.rho
        ok, t1, t2 = sumsT(W0)
        if not ok:
            t2 = 0.0
        self.vt = 0.25 * b * t2
        if W0 >= 0.0:
            e = exp(-2.0 * self.w0)
            d = 1.0 / (1.0 + e)
            self.invDen = (d, 0.0, up(d * (2.0 * U + UL * e)))
            self.lean = self.w0 >= 1.0
            if self.lean:
                sg = e * d
                self.sigma0 = (sg, up(sg * (UL + 3.0 * U) + 2.0 ** -1074))
                c1 = math.fma(4.0 * x, self.w0, -b)
                self.c1 = (c1, up(U * fabs(c1)))
        else:
            t = tan(self.v)
            self.invDen = (0.5, 0.5 * t, up(0.5 * fabs(t) * (UL + U)))
            self.lean = False
        lc, lerr = logCoshSqrt(W0)
        self.lambda0 = (lc, 0.0, lerr)
        self._lead()
        self._prepareSecondOrder()
        self._prepareLeanSecondOrder()

    def _lead(self):
        b, x, W0, A = self.b, self.x, self.W0, self.a
        mx, mb, mW0, mA = mp.mpf(x), mp.mpf(b), mp.mpf(W0), mp.mpf(A)
        t0 = 2 * (mW0 - mA * mA)
        lam = lambda w: mp.log(mp.cosh(w))
        lamA = lam(mA)
        if W0 >= 0:
            lam0 = lam(mp.sqrt(mW0))
            mag0 = float(lam0) + 1
            extra = 0.0
        else:
            v = mp.sqrt(-mW0)
            lam0 = mp.log(mp.cos(v))
            mag0 = fabs(float(lam0)) + 1.0
            arg = float(mp.pi / 2 - v)
            extra = (2.0 ** -104 + KU2 * arg) / arg
        lead = mx * t0 - mb * (lam0 - lamA) + mp.log(2 / mp.pi)
        self.leadMp = lead
        mid = float(lead)
        mag = fabs(float(mx * t0)) + b * (mag0 + float(lamA) + 1.0 + 2.0)
        rad = (16.0 * KU2 + 3.0 * 1.5 * 2.0 ** -101) * mag + b * extra * 2.0
        rad += U * fabs(mid) + 2.0 ** -55 + U * 0.46
        self.lead = (mid, up(rad))

    # ------------------------------------------- second-order form, W0 < 1
    def _prepareSecondOrder(self):
        """c = 2x - b T1(W0) in double-double; a_1; S_n balls."""
        self.second = False
        b, x, W0 = self.b, self.x, self.W0
        if self.lean or not (b >= GATE) or not (2.0 * x < 2.0 ** 900):
            return
        # a_1 = pi^2/4 + W0
        a1 = dd_add_d(PI2_4_DD, W0)
        # S_1(W0) = sum_m Q_{m+1} (-W0)^m in double-double; q = |W0| / c'_2
        q = fabs(W0) / C2LO * (1.0 + 4.0 * U)
        M1 = 1
        if q > 0.0:
            e = -frexp(q)[1]  # q < 2^-e
            M1 = -(-105 // e)  # terms m = 0 .. M1 - 1, q^M1 <= 2^-105
        p = Q_DD[M1]
        for m in range(M1 - 2, -1, -1):
            p = dd_add(Q_DD[m + 1], dd_mul_d(p, -W0))
        S1 = p
        B1 = dd_div((b, 0.0), a1)
        BS = dd_mul_d(S1, b)
        BT = dd_add(B1, BS)
        C = dd_add_d(dd_neg(BT), 2.0 * x)
        cd = C[0] + C[1]
        rc = up(U * fabs(cd) + 2.0 ** -94 * (2.0 * x + fabs(BT[0])) + 2.0 ** -1000)
        if not (math.isfinite(cd) and math.isfinite(rc)):
            return
        self.c = (cd, rc)
        self.cMp = 2 * mp.mpf(x) - mp.mpf(b) * self._T1mp()
        self.a1d = a1[0]
        # a lower bound on a_2 = c'_2 + W0
        self.a2lo = (C2LO + W0) * (1.0 - 2.0 * U)
        # S_n, n = 2..NMAX, as balls (double midpoint, radius), by the W0 series
        self.S = [None, None]
        for n in range(2, NMAX + 1):
            acc = 0.0
            mag = 0.0
            v = 1.0  # binom(n+m-1, m) (-W0)^m
            m = 0
            nops = 0
            while True:
                t = v * Q_D[n + m]
                acc += t
                mag += fabs(t)
                # the rest after term m: each later ratio at most
                # rho_m = q (n + m) / (m + 1) < 1
                rho = q * (n + m) / (m + 1) * (1.0 + 4.0 * U)
                if fabs(t) == 0.0 or (rho < 0.5 and fabs(t) * rho / (1.0 - rho) <= 2.0 ** -60 * mag):
                    rest = 2.0 * fabs(t) * rho / (1.0 - rho)
                    break
                m += 1
                if n + m > KQ:
                    raise RuntimeError('Q table too short')
                v = v * (-W0) * (n + m - 1) / m
            nterm = m + 1
            # each term: at most 3m + 2 roundings (v), the product by Q (and Q's
            # own rounding), plus m additions: gamma_{4m+4} of the magnitudes
            g = (4 * nterm + 4) * U / (1.0 - (4 * nterm + 4) * U)
            rad = up((8 * nterm + 8) * U * mag + rest)
            self.maxTerms = max(getattr(self, 'maxTerms', 0), nterm)
            self.S.append((acc, rad))
        self.sig = [None, None] + [(self.S[n][0] / n, up(self.S[n][1] / n + U * fabs(self.S[n][0] / n)))
                                   for n in range(2, NMAX + 1)]
        self.second = True

    def _T1mp(self):
        W0 = mp.mpf(self.W0)
        if W0 > 0:
            w = mp.sqrt(W0)
            return mp.tanh(w) / (2 * w)
        if W0 < 0:
            v = mp.sqrt(-W0)
            return mp.tan(v) / (2 * v)
        return mp.mpf(1) / 2

    # ------------------------------------------ second-order lean form, w0 >= 1
    def _prepareLeanSecondOrder(self):
        self.leanSecond = False
        if not self.lean:
            return
        b, x, w0 = self.b, self.x, self.w0
        P4 = twoProd(4.0 * x, w0)
        C1 = dd_add_d(P4, -b)
        if w0 <= 325.0:
            # sigma0 in double-double: e^{-2 w0} / (1 + e^{-2 w0}); the code's dd
            # exp (24 u^2) is stood in for by the value rounded to double-double
            e = _dd(mp.exp(-2 * mp.mpf(w0)))
            sig = dd_div(e, dd_add_d(e, 1.0))
            TS = dd_mul_d(sig, 2.0 * b)
            CT = dd_add(C1, TS)
            extra = 0.0
        else:
            CT = C1
            extra = 2.0 * b * 2.0 ** -937
        cd = CT[0] + CT[1]
        rc = up(U * fabs(cd) + 2.0 ** -94 * (4.0 * x * w0 + b) + extra + 2.0 ** -1000)
        if not (math.isfinite(cd) and math.isfinite(rc)):
            return
        self.ct = (cd, rc)
        self.leanSecond = True

    # ------------------------------------------------------------ the nodes
    def directD(self, w):
        m2w = (-2.0 * w[0], -2.0 * w[1], 2.0 * w[2])
        e = cexp(m2w)
        l = clog1p(e)
        lw = (w[0] - KLOG2 + l[0], w[1] + l[1],
              up(w[2] + l[2] + U * (fabs(w[0]) + KLOG2 + fabs(l[0])) * 2.0 + U * fabs(w[1] + l[1]) + 2.0 ** -54))
        return csub(lw, self.lambda0)

    def node(self, y, form):
        dre = -y * y
        dim = 2.0 * self.rho * y
        if form != 'old' and self.second and modUp(dre, dim) <= THETA * self.a2lo:
            return self.nodeSecond(dre, dim), 'so'
        W0 = self.W0
        wre = W0 + dre
        W = (wre, dim, U * fabs(wre))
        w = csqrtUpper(W)
        if W0 >= 0.0:
            s = (w[0] + self.w0, w[1], 0.0)
        else:
            s = (w[0], w[1] + self.v, 0.0)
        s = (s[0], s[1], up(w[2] + U * l1(s[0], s[1])))
        delta = cdiv((dre, dim, 0.0), s)
        if self.lean:
            if form == 'new' and self.leanSecond and modUp(delta[0], delta[1]) + delta[2] <= 0.25:
                return self.nodeLeanSecond(delta), 'sl'
            em = cexpm1((-2.0 * delta[0], -2.0 * delta[1], 2.0 * delta[2]))
            L = clog1p(cmulReal(em, *self.sigma0))
            d2 = cmul(delta, delta)
            t1 = cmulReal(d2, 2.0 * self.x, 0.0)
            t2 = cmulReal(delta, *self.c1)
            t3 = cmulReal(L, self.b, 0.0)
            return csub(cadd(t1, t2), t3), 'lean'
        em = cexpm1(delta)
        ems = cexpm1((-s[0], -s[1], s[2]))
        om = (-ems[0], -ems[1], ems[2])
        arg = cmul(cmul(em, om), self.invDen)
        D = clog1p(arg)
        useDirect = not (math.isfinite(D[2]) and D[2] < 0.25)
        if not useDirect:
            if w[1] + w[2] >= 0.5 * PI - 0.01:
                Dd = self.directD(w)
                if not math.isfinite(Dd[2]) or Dd[2] > 1.0:
                    D = (D[0], D[1], inf)
                else:
                    k = float(round((Dd[1] - D[1]) / (2.0 * PI)))
                    res = Dd[1] - D[1] - k * 2.0 * PI
                    if fabs(res) > 1.0:
                        D = (D[0], D[1], inf)
                    elif k != 0.0:
                        shift = k * 2.0 * PI
                        im = D[1] + shift
                        D = (D[0], im, up(D[2] + fabs(k) * 2.0 * 2.0 ** -52 + U * fabs(im)))
        else:
            D = self.directD(w)
        x, b = self.x, self.b
        ere2 = 2.0 * x * dre
        eim2 = 2.0 * x * dim
        bre = b * D[0]
        bim = b * D[1]
        ere = ere2 - bre
        eim = eim2 - bim
        r = b * D[2] + U * (l1(ere2, eim2) + l1(bre, bim) + l1(ere, eim))
        return (ere, eim, up(r)), 'nonlean'

    def nodeSecond(self, dre, dim):
        """E = c Delta - b [ l(Delta / a_1) - Delta^2 P(-Delta) ], P the tail."""
        b = self.b
        a1 = self.a1d
        zre = dre / a1
        zim = dim / a1
        z = (zre, zim, up(2.25 * U * modUp(zre, zim)))
        H = clog1pMinus(z)
        # tail: P(s) = sum_{n=2}^{N} sigma_n s^{n-2}, s = -Delta
        sre, sim = -dre, -dim
        smod = modUp(sre, sim)
        r = smod / self.a2lo * (1.0 + 4.0 * U)
        N = 2
        while N < NMAX and r ** (N - 1) / ((N + 1) * (1.0 - r)) > 2.0 ** -60:
            N += 1
        S2up = self.S[2][0] + self.S[2][1]
        trunc = up(S2up * r ** (N - 1) / ((N + 1) * (1.0 - r)) * (1.0 + 8.0 * U))
        p = (self.sig[N][0], 0.0, self.sig[N][1])
        for n in range(N - 1, 1, -1):
            prod = cmul((sre, sim, 0.0), p)
            p = cadd((self.sig[n][0], 0.0, self.sig[n][1]), prod)
        p = (p[0], p[1], up(p[2] + trunc))
        d2 = cmul((dre, dim, 0.0), (dre, dim, 0.0))
        Rt = cmul(d2, p)  # Delta^2 P
        R = csub(H, Rt)
        t1 = cmulReal((dre, dim, 0.0), *self.c)
        t2 = cmulReal(R, b, 0.0)
        return csub(t1, t2)

    def nodeLeanSecond(self, delta):
        """E = 2x delta^2 + c~ delta - b l(sigma0 m) - b sigma0 g(-2 delta)."""
        b, x = self.b, self.x
        z = (-2.0 * delta[0], -2.0 * delta[1], 2.0 * delta[2])
        m = cexpm1(z)
        L = clog1pMinus(cmulReal(m, *self.sigma0))
        g = cexpm1mx(z)
        d2 = cmul(delta, delta)
        t1 = cmulReal(d2, 2.0 * x, 0.0)
        t2 = cmulReal(delta, *self.ct)
        t3 = cmulReal(L, b, 0.0)
        t4 = cmulReal(cmulReal(g, *self.sigma0), b, 0.0)
        return csub(csub(cadd(t1, t2), t3), t4)


def cexpm1mx(z):
    """expm1(z) - z for |z| + r <= 1/2: z^2 sum_k z^k / (k + 2)!, n terms."""
    m = modUp(z[0], z[1]) + z[2]
    assert m <= 0.5
    if m == 0.0:
        return (0.0, 0.0, 0.0)
    e = -frexp(m)[1]  # m < 2^-e, e >= 1
    n = 15 if e <= 4 else -(-60 // e)
    pr, pi = INVFACT2[n - 1], 0.0
    for k in range(n - 2, -1, -1):
        tr = z[0] * pr - z[1] * pi
        ti = z[0] * pi + z[1] * pr
        pr = INVFACT2[k] + tr
        pi = ti
    z2r = z[0] * z[0] - z[1] * z[1]
    z2i = 2.0 * z[0] * z[1]
    re = z2r * pr - z2i * pi
    im = z2r * pi + z2i * pr
    m2 = m * m
    trunc = m2 * m ** n / math.factorial(n + 2) / (1.0 - m / (n + 3))
    r = m2 * 8.0 * U + trunc * (1.0 + 8.0 * U) + z[2] * m * 1.6488 * (1.0 + 4.0 * U)
    return (re, im, up(r))
