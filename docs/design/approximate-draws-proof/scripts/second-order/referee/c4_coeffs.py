# Containment of the spec's coefficient balls against high-precision values:
# sigma_n vs S_n/n (mpmath nsum, dps 45), c vs 2x - b T1(W0), ct vs 4 x w0 - b tanh w0, cexpm1mx vs expm1(z) - z.
import math
import random
from mpmath import mp, mpf, mpc, pi, nsum, inf, tanh, tan, sqrt, expm1
import spec_impl as S

mp.dps = 45
random.seed(20261215)
vmax = float.fromhex("0x1.91ffp+0")


def T1(W0):
    W = mpf(W0)
    if W > 0:
        r = sqrt(W)
        return tanh(r) / (2 * r)
    if W < 0:
        v = sqrt(-W)
        return tan(v) / (2 * v)
    return mpf(1) / 2


def Sn(W0, n):
    W = mpf(W0)
    return nsum(lambda j: (pi ** 2 * (j - mpf(1) / 2) ** 2 + W) ** (-n), [2, inf])


def w0_26(w):
    f, e = math.frexp(w)
    return math.ldexp(round(math.ldexp(f, 26)), e - 26)


W0s = [-vmax * vmax, -(vmax * (1 - 2 ** -20)) ** 2, -2.0, -1.0, -0.25, -1e-3, -2.0 ** -40, -2.0 ** -1000, 0.0,
       2.0 ** -1000, 2.0 ** -60, 1e-8, 0.01, 0.5, w0_26(0.999999) ** 2, w0_26(1 - 2 ** -26) ** 2]
for _ in range(14):
    v = random.uniform(0, vmax)
    v = math.ldexp(math.floor(math.ldexp(math.frexp(v)[0], 26)), math.frexp(v)[1] - 26)
    W0s.append(-v * v)
for _ in range(10):
    W0s.append(w0_26(random.uniform(0, 1)) ** 2)
W0s = [w for w in W0s if w < 1.0]

# ---- sigma_n
worst_sig = 0.0
Mmax = 0
for W0 in W0s:
    so = S.SO(W0, 1.0, 1.0)
    assert so.ok, W0
    Mmax = max(Mmax, so.Mmax)
    for n in range(2, 21):
        ex = Sn(W0, n) / n
        mid, rad = so.sigma[n]
        ratio = abs(mpf(mid) - ex) / mpf(rad)
        worst_sig = max(worst_sig, float(ratio))
        assert ratio <= 1, (W0, n, ratio)
    ex2 = Sn(W0, 2)
    assert mpf(so.s2up) >= ex2 * (1 - mpf(2) ** -52), W0
    # S1 double-double within u^2 (Lemma 2.6's |S1hat - S1| <= u^2)
    ex1 = Sn(W0, 1)
    err1 = abs(mpf(so.S1dd[0]) + mpf(so.S1dd[1]) - ex1)
    assert err1 <= mpf(2) ** -106, (W0, err1)
print(f"sigma_n: {len(W0s)} W0 x 19 n contained; worst |mid - S_n/n| / rad = {worst_sig:.3g}; largest M = {Mmax}")

# ---- c = 2x - b T1(W0)
bs = [2.0 ** -1000, 1e-300, 1e-5, 0.2, 1.0, 64.0, 1e6, 1e12, 1e100, 2.0 ** 899]
worst_c, worst_rel = 0.0, 0.0
count = 0
for W0 in W0s:
    t1 = T1(W0)
    for b in bs:
        xs = [float(b * t1 / 2), float(b * t1 / 2) * (1 + 2 ** -30), float(b * t1 / 2) * 0.5, float(b * t1 / 2) * 3.0]
        xs = [x for x in xs if 0 < 2 * x < 2.0 ** 900]
        for x in xs:
            so = S.SO(W0, x, b)
            if not so.ok:
                continue
            c = 2 * mpf(x) - mpf(b) * t1
            cm, cr = so.c
            r = abs(mpf(cm) - c) / mpf(cr)
            worst_c = max(worst_c, float(r))
            # the proof's 1305 u^2 (2x + b T1) part, as a fraction of 2^-94 (2x + |BT_hi|)
            assert r <= 1, (W0, b, x, r)
            count += 1
print(f"c: {count} (W0, b, x) contained; worst |mid - c| / r_c = {worst_c:.3g}")

# ---- ct = 4 x w0 - b tanh w0
worst_ct = 0.0
count = 0
w0s = [1.0, w0_26(1.0000001), 1.5, 2.0, 7.25, 30.0, 324.5, 325.0, w0_26(325.00001), 400.0, 1e4]
for w0 in w0s:
    for b in bs:
        th = tanh(mpf(w0))
        xs = [float(b * th / (4 * w0)), float(b * th / (4 * w0)) * (1 + 2 ** -28), float(b * th / (4 * w0)) * 2]
        for x in xs:
            if not (x > 0):
                continue
            ct = S.ct_ball(x, w0, b)
            if ct is None:
                continue
            ex = 4 * mpf(x) * w0 - mpf(b) * th
            r = abs(mpf(ct[0]) - ex) / mpf(ct[1])
            worst_ct = max(worst_ct, float(r))
            assert r <= 1, (w0, b, x, r)
            count += 1
print(f"ct: {count} (w0, b, x) contained; worst |mid - ct| / r = {worst_ct:.3g}")

# ---- cexpm1mx
worst_g = 0.0
count = 0
for i in range(3000):
    mm = random.choice([0.5, random.uniform(0, 0.5), 10 ** random.uniform(-12, -0.31)])
    rad = random.choice([0.0, mm * random.uniform(0, 0.5), 1e-17 * mm])
    mod = (mm - rad) / (1 + 2 ** -50)
    th = random.uniform(-math.pi, math.pi)
    z = (mod * math.cos(th), mod * math.sin(th), rad)
    if S.fp.modUp(z[0], z[1]) + z[2] > 0.5:
        continue
    g = S.cexpm1mx(z)
    for k in range(4):
        phi = random.uniform(0, 2 * math.pi)
        s = random.uniform(0, 1) if k else 0.0
        zz = mpc(z[0], z[1]) + mpf(rad) * s * mpc(math.cos(phi), math.sin(phi))
        ex = expm1(zz) - zz
        r = abs(mpc(g[0], g[1]) - ex) / mpf(g[2])
        worst_g = max(worst_g, float(r))
        assert r <= 1, (z, r)
        count += 1
# exactly m = 1/2 on the real axis with zero radius
zz = (0.5 / (1 + 4 * 2 ** -53) / (1 + 2 ** -52), 0.0, 0.0)
g = S.cexpm1mx(zz)
print("m at the edge:", S.fp.modUp(zz[0], zz[1]), "contained:",
      abs(mpc(g[0], g[1]) - (expm1(mpf(zz[0])) - zz[0])) <= g[2])
print(f"cexpm1mx: {count} points contained; worst ratio {worst_g:.3g}")
