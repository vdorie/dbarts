# Node enclosures of the spec's nodeSecond and nodeLeanSecond against E = 2 x Delta - b (lambda(w) - lambda(w0))
# at 50 digits (the direct form, the continuous branch; checked against the contour integral in c2_identities.py).
import math
import random
from mpmath import mp, mpf, mpc, pi, sqrt, log, log1p, exp, cos, tanh, tan
import fp
import spec_impl as S
from fp import U, up

mp.dps = 50
random.seed(7)
vmax = float.fromhex("0x1.91ffp+0")
kPiSquared = float.fromhex("0x1.3bd3cc9be45dep+3")
UL = 2.0 ** -51


def roundDown24(v):
    f, e = math.frexp(v)
    return math.ldexp(math.floor(math.ldexp(f, 24)), e - 24)


def lam(w):
    return w - log(2) + log1p(exp(-2 * w))


def E_ref(W0, x, b, rho, y):
    Delta = mpc(-mpf(y) ** 2, 2 * mpf(rho) * mpf(y))
    w = sqrt(mpf(W0) + Delta)
    l0 = log(cos(sqrt(-mpf(W0)))) if W0 < 0 else lam(sqrt(mpf(W0)))
    return 2 * mpf(x) * Delta - mpf(b) * (lam(w) - l0)


def T1(W0):
    W = mpf(W0)
    if W > 0:
        return tanh(sqrt(W)) / (2 * sqrt(W))
    if W < 0:
        return tan(sqrt(-W)) / (2 * sqrt(-W))
    return mpf(1) / 2


def w0_26(w):
    f, e = math.frexp(w)
    return math.ldexp(round(math.ldexp(f, 26)), e - 26)


def rho_of(W0):
    T1c = W0 + 0.25 * kPiSquared
    target = max(W0, 0.5 * T1c)
    return roundDown24(math.sqrt(target) * (1.0 - 4.0 * U))


stats = dict(so=0, sl=0, worst_so=0.0, worst_sl=0.0, undecided=0)
worst_rows = []


def ladder_h(j, three_quarters):
    return math.ldexp(0.75 if three_quarters else 1.0, -j)


def run_so(W0, b, xf):
    x = float(mpf(b) * T1(W0) / 2) * xf
    if not (x > 0):
        return
    so = S.SO(W0, x, b)
    assert so.ok
    rho = rho_of(W0)
    for j in range(1, 30, 3):
        h = ladder_h(j, j % 2 == 0)
        k = 1
        while True:
            y = k * h
            dre, dim = -y * y, 2.0 * rho * y
            if not (fp.modUp(dre, dim) <= S.kSecondTheta * so.a2lo):
                break
            E = so.node(dre, dim)
            if not math.isfinite(E[2]):
                stats["undecided"] += 1
            else:
                ref = E_ref(W0, x, b, rho, y)
                r = float(abs(mpc(E[0], E[1]) - ref) / mpf(E[2]))
                stats["so"] += 1
                if r > stats["worst_so"]:
                    stats["worst_so"] = r
                    worst_rows.append(("so", W0, b, xf, y, r, E[2]))
                assert r <= 1, (W0, b, xf, y, r)
            k = k * 2 if k < 4 else k * 3 // 2 + 1
            if k > 4000:
                break


def run_sl(w0, b, xf):
    W0 = w0 * w0
    assert mpf(W0) == mpf(w0) ** 2
    th = tanh(mpf(w0))
    x = float(mpf(b) * th / (4 * w0)) * xf
    if not (x > 0):
        return
    ct = S.ct_ball(x, w0, b)
    if ct is None:
        return
    e = math.exp(-2.0 * w0)
    d = 1.0 / (1.0 + e)
    sg = e * d
    sigma0 = (sg, up(sg * (UL + 3.0 * U) + 2.0 ** -1074))
    rho = rho_of(W0)
    for j in range(1, 34, 3):
        h = ladder_h(j, j % 2 == 0)
        k = 1
        while True:
            y = k * h
            dre, dim = -y * y, 2.0 * rho * y
            wre = W0 + dre
            Wb = (wre, dim, U * abs(wre))
            w = fp.csqrtUpper(Wb)
            s = (w[0] + w0, w[1], up(w[2] + U * fp.l1(w[0] + w0, w[1])))
            delta = fp.cdiv((dre, dim, 0.0), s)
            if not (fp.modUp(delta[0], delta[1]) + delta[2] <= 0.25):
                break
            z = (-2.0 * delta[0], -2.0 * delta[1], 2.0 * delta[2])
            m = fp.cexpm1(z)
            L = fp.clog1pMinus(fp.cmulReal(m, sigma0[0], sigma0[1]))
            g = S.cexpm1mx(z)
            t1 = fp.cmulReal(fp.cmul(delta, delta), 2.0 * x, 0.0)
            t2 = fp.cmulReal(delta, ct[0], ct[1])
            t3 = fp.cmulReal(L, b, 0.0)
            t4 = fp.cmulReal(fp.cmulReal(g, sigma0[0], sigma0[1]), b, 0.0)
            E = fp.csub(fp.csub(fp.cadd(t1, t2), t3), t4)
            if not math.isfinite(E[2]):
                stats["undecided"] += 1
            else:
                ref = E_ref(W0, x, b, rho, y)
                r = float(abs(mpc(E[0], E[1]) - ref) / mpf(E[2]))
                stats["sl"] += 1
                if r > stats["worst_sl"]:
                    stats["worst_sl"] = r
                    worst_rows.append(("sl", w0, b, xf, y, r, E[2]))
                assert r <= 1, (w0, b, xf, y, r)
            k = k * 2 if k < 4 else k * 3 // 2 + 1
            if k > 4000:
                break


bs = [0.2, 1.0, 64.0, 1e4, 1e6, 1e9, 1e12]
W0s = [-vmax * vmax, -2.4, -1.0, -0.1, -2.0 ** -30, 0.0, 2.0 ** -30, 0.25, w0_26(0.9999) ** 2]
for _ in range(6):
    W0s.append(-w0_26(random.uniform(0, vmax)) ** 2)
    W0s.append(w0_26(random.uniform(0, 0.99999)) ** 2)
for W0 in W0s:
    for b in bs:
        for xf in [1.0, 1 + 2 ** -27, 0.9]:
            run_so(W0, b, xf)
w0s = [1.0, w0_26(1.0 + 2 ** -20), w0_26(1.3), 2.0, 5.0, 40.0, 324.0, 326.0]
for w0 in w0s:
    for b in bs:
        for xf in [1.0, 1 + 2 ** -27, 0.9]:
            run_sl(w0, b, xf)
print(stats)
for r in worst_rows[-6:]:
    print(r)
