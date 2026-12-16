# Binary64 model of the header's double-double operations and ball rules (pgdensity.hpp, ddouble.hpp at
# 1121a40cf), written from the C++ source for this referee check. Python floats are IEEE binary64 with
# round to nearest and no contraction; math.fma is a correctly rounded fused multiply-add.
import math
from math import fma, sqrt, fabs, ldexp, frexp

U = 2.0 ** -53
UL = 2.0 ** -51


def up(r):
    return r * (1.0 + 2.0 ** -46) + 2.0 ** -1020


# ---- double-double (JMP algorithms as the header writes them)
def twoSum(a, b):
    s = a + b
    bb = s - a
    e = (a - (s - bb)) + (b - bb)
    return (s, e)


def fastTwoSum(a, b):
    s = a + b
    e = b - (s - a)
    return (s, e)


def twoProd(a, b):
    p = a * b
    e = fma(a, b, -p)
    return (p, e)


def dd_add_fp(x, y):  # DWPlusFP
    sh, sl = twoSum(x[0], y)
    v = x[1] + sl
    return fastTwoSum(sh, v)


def dd_add(x, y):  # AccurateDWPlusDW
    sh, sl = twoSum(x[0], y[0])
    th, tl = twoSum(x[1], y[1])
    c = sl + th
    vh, vl = fastTwoSum(sh, c)
    w = tl + vl
    return fastTwoSum(vh, w)


def dd_neg(x):
    return (-x[0], -x[1])


def dd_mul_fp(x, y):  # DWTimesFP3
    ch, cl = twoProd(x[0], y)
    cl3 = fma(x[1], y, cl)
    return fastTwoSum(ch, cl3)


def dd_mul(x, y):  # DWTimesDW3
    ch, cl = twoProd(x[0], y[0])
    tl0 = x[1] * y[1]
    tl1 = fma(x[0], y[1], tl0)
    cl2 = fma(x[1], y[0], tl1)
    cl3 = cl + cl2
    return fastTwoSum(ch, cl3)


def dd_mulFP1(x, y):  # DWTimesFP1
    ch, cl = twoProd(x[0], y)
    cl2 = x[1] * y
    th, tl = fastTwoSum(ch, cl2)
    tl2 = tl + cl
    return fastTwoSum(th, tl2)


def dd_div(x, y):  # DWDivDW2
    th = x[0] / y[0]
    rh, rl = dd_mulFP1(y, th)
    ph, pl = twoSum(x[0], -rh)
    dl = x[1] - rl
    d = pl + dl
    d = ph + d
    tl = d / y[0]
    return fastTwoSum(th, tl)


def dd_ldexp(x, e):
    return (ldexp(x[0], e), ldexp(x[1], e))


INVFACT_DD = [tuple(float.fromhex(h) for h in p) for p in [
    ("0x1.0000000000000p+0", "0x0.0p+0"), ("0x1.0000000000000p-1", "0x0.0p+0"),
    ("0x1.5555555555555p-3", "0x1.5555555555555p-57"), ("0x1.5555555555555p-5", "0x1.5555555555555p-59"),
    ("0x1.1111111111111p-7", "0x1.1111111111111p-63"), ("0x1.6c16c16c16c17p-10", "-0x1.f49f49f49f49fp-65"),
    ("0x1.a01a01a01a01ap-13", "0x1.a01a01a01a01ap-73"), ("0x1.a01a01a01a01ap-16", "0x1.a01a01a01a01ap-76"),
    ("0x1.71de3a556c734p-19", "-0x1.c154f8ddc6c00p-73"), ("0x1.27e4fb7789f5cp-22", "0x1.cbbc05b4fa99ap-76"),
    ("0x1.ae64567f544e4p-26", "-0x1.c062e06d1f209p-80"), ("0x1.1eed8eff8d898p-29", "-0x1.2aec959e14c06p-83"),
    ("0x1.6124613a86d09p-33", "0x1.f28e0cc748ebep-87"), ("0x1.93974a8c07c9dp-37", "0x1.05d6f8a2efd1fp-92"),
    ("0x1.ae7f3e733b81fp-41", "0x1.1d8656b0ee8cbp-97"), ("0x1.ae7f3e733b81fp-45", "0x1.1d8656b0ee8cbp-101")]]
LN2HI30 = float.fromhex("0x1.62e42fe800000p-1")
LN2MID = float.fromhex("0x1.e8e7bcd5e4f1ep-31")
LN2LO = float.fromhex("-0x1.8cff81a12a17ep-85")


def dd_expm1Reduced(r):
    s = dd_ldexp(r, -3)
    p = INVFACT_DD[15]
    for i in range(14, -1, -1):
        p = dd_add(INVFACT_DD[i], dd_mul(s, p))
    q = dd_mul(s, p)
    for _ in range(3):
        q = dd_mul(q, dd_add_fp(q, 2.0))
    return q


def dd_exp(x):
    k = float(round(x[0] * float.fromhex("0x1.71547652b82fep+0")))  # nearbyint (ties-to-even as round)
    a = x[0] - k * LN2HI30
    r = twoSum(a, x[1])
    r = dd_add(r, dd_neg(twoProd(k, LN2MID)))
    r = dd_add_fp(r, -(k * LN2LO))
    q = dd_expm1Reduced(r)
    e = dd_add_fp(q, 1.0)
    return dd_ldexp(e, int(k))


# ---- ball rules
def l1(re, im):
    return fabs(re) + fabs(im)


def modScaled(re, im, f):
    a = fabs(re) + fabs(im)
    e = 0
    if a < 2.0 ** -500:
        e = 600
    elif a > 2.0 ** 500:
        e = -600
    if e == 0:
        return sqrt(re * re + im * im) * f
    re = ldexp(re, e)
    im = ldexp(im, e)
    return ldexp(sqrt(re * re + im * im) * f, -e)


def modUp(re, im):
    return modScaled(re, im, 1.0 + 4.0 * U)


def modDown(re, im):
    return modScaled(re, im, 1.0 - 4.0 * U)


def cadd(a, b):
    re = a[0] + b[0]
    im = a[1] + b[1]
    return (re, im, up(a[2] + b[2] + U * l1(re, im)))


def csub(a, b):
    re = a[0] - b[0]
    im = a[1] - b[1]
    return (re, im, up(a[2] + b[2] + U * l1(re, im)))


def cmul(a, b):
    re = a[0] * b[0] - a[1] * b[1]
    im = a[0] * b[1] + a[1] * b[0]
    ma = modUp(a[0], a[1])
    mb = modUp(b[0], b[1])
    r = ma * b[2] + mb * a[2] + a[2] * b[2] + 2.25 * U * (ma * mb)
    return (re, im, up(r))


def cmulReal(a, sm, sr):
    re = a[0] * sm
    im = a[1] * sm
    r = modUp(a[0], a[1]) * sr + fabs(sm) * a[2] + a[2] * sr + U * l1(re, im)
    return (re, im, up(r))


def cexp(z):
    ex = math.exp(z[0])
    c = math.cos(z[1])
    s = math.sin(z[1])
    re = ex * c
    im = ex * s
    exu = ex * (1.0 + UL)
    r = exu * (math.expm1(z[2]) * (1.0 + UL) + 2.5 * UL + U)
    return (re, im, up(r))


def cexpm1(z):
    if l1(z[0], z[1]) >= 0.5:
        e = cexp(z)
        re = e[0] - 1.0
        return (re, e[1], up(e[2] + U * fabs(re)))
    em = math.expm1(z[0])
    c = math.cos(fabs(z[1]))
    s = math.sin(z[1])
    sh = math.sin(0.5 * z[1])
    t1 = em * c
    t2 = 2.0 * sh * sh
    ex = 1.0 + em
    re = t1 - t2
    im = ex * s
    mid = (2.0 * UL + 2.0 * U) * (fabs(t1) + t2 + fabs(im)) + U * (fabs(re) + fabs(im))
    r = ex * (1.0 + UL) * math.expm1(z[2]) * (1.0 + UL) + mid
    return (re, im, up(r))


INF = math.inf


def clog1p(z):
    opre = 1.0 + z[0]
    if not (opre > z[2] or fabs(z[1]) > z[2]):
        return (0.0, 0.0, INF)
    m2 = z[0] * (2.0 + z[0]) + z[1] * z[1]
    em2 = 3.0 * U * (fabs(z[0]) * fabs(2.0 + z[0]) + z[1] * z[1])
    l = math.log1p(m2)
    re = 0.5 * l
    im = math.atan2(z[1], opre)
    onep = 1.0 + m2 - em2
    if not (onep > 0.0):
        return (re, im, INF)
    mod = sqrt(onep) * (1.0 - 2.0 * U)
    if not (z[2] < mod):
        return (re, im, INF)
    mid = 0.5 * (em2 / onep + UL * fabs(l)) + U * fabs(re) + UL * fabs(im) + 2.0 * U * fabs(z[1]) / mod
    e = z[2] / mod
    prop = e / (1.0 - e) * (1.0 + 4.0 * U)
    return (re, im, up(mid + prop))


def clog1pMinus(z):
    m = modUp(z[0], z[1]) + z[2]
    if m <= 0.25:
        if m == 0.0:
            return (0.0, 0.0, 0.0)
        _, e = frexp(m)
        n = (54 + (-e) - 1) // (-e)
        pr, pi = 1.0 / (n + 1), 0.0
        for k in range(n - 1, -1, -1):
            tr = z[0] * pr - z[1] * pi
            ti = z[0] * pi + z[1] * pr
            pr = 1.0 / (k + 2) - tr
            pi = -ti
        z2r = z[0] * z[0] - z[1] * z[1]
        z2i = 2.0 * z[0] * z[1]
        re = -(z2r * pr - z2i * pi)
        im = -(z2r * pi + z2i * pr)
        m2 = m * m
        r = m2 * (16.0 * U + 2.0 ** -54) + z[2] * m / (1.0 - m) * (1.0 + 4.0 * U)
        return (re, im, up(r))
    L = clog1p(z)
    re = L[0] - z[0]
    im = L[1] - z[1]
    return (re, im, up(L[2] + z[2] + U * (l1(L[0], L[1]) + l1(re, im))))


def scaleBall(a, e):
    return (ldexp(a[0], e), ldexp(a[1], e), ldexp(a[2], e) + 2.0 ** -1074)


def cdiv(a, b):
    la, lb = l1(a[0], a[1]), l1(b[0], b[1])
    aOut = la > 0.0 and not (la >= 2.0 ** -400 and la <= 2.0 ** 400)
    bOut = not (lb >= 2.0 ** -400 and lb <= 2.0 ** 400)
    if (aOut or bOut) and lb > 0.0 and la < INF and lb < INF:
        ea = frexp(la)[1] if la > 0.0 else 0
        eb = frexp(lb)[1]
        o = cdiv(scaleBall(a, -ea), scaleBall(b, -eb))
        r = scaleBall(o, ea - eb)
        return (r[0], r[1], up(r[2]))
    n = b[0] * b[0] + b[1] * b[1]
    re = (a[0] * b[0] + a[1] * b[1]) / n
    im = (a[1] * b[0] - a[0] * b[1]) / n
    mb = modDown(b[0], b[1])
    if not (b[2] < mb):
        return (re, im, INF)
    ma = modUp(a[0], a[1])
    prop = (ma * b[2] + modUp(b[0], b[1]) * a[2]) / (mb * (mb - b[2]))
    mid = 5.5 * U * ma / mb
    return (re, im, up(prop + mid))


def csqrtUpper(w):
    a, c = w[0], w[1]
    mod = sqrt(a * a + c * c)
    if a >= 0.0:
        p = sqrt(0.5 * (mod + a))
        q = c / (2.0 * p) if p > 0.0 else 0.0
    else:
        q = sqrt(0.5 * (mod - a))
        if c < 0.0:
            q = -q
        p = fabs(c) / (2.0 * fabs(q))
    modLo = mod * (1.0 - 4.0 * U)
    if not (w[2] < modLo):
        return (p, q, INF)
    prop = w[2] / (float.fromhex("0x1.6a09e667f3bccp+0") * sqrt(modLo - w[2]) * (1.0 - 2.0 * U))
    mid = 3.5 * U * (fabs(p) + fabs(q))
    return (p, q, up(prop + mid))
