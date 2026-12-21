"""Binary64 ball arithmetic and double-double, ported line by line from
src/bartcore/pgdensity.hpp and ddouble.hpp at 5a9be46dd (Python floats are
binary64 with round to nearest; math.fma is the fused multiply-add; the math
library is the platform's, as the engine's). No contraction: Python never
fuses, and every ball rule charges at least the unfused error."""
import math
from math import fabs, sqrt, ldexp, frexp, fma, exp, expm1, log, log1p, cos, sin, atan2, inf

U = 2.0 ** -53
UL = 2.0 ** -51
KLOG2 = float.fromhex('0x1.62e42fefa39efp-1')
PI = float.fromhex('0x1.921fb54442d18p+1')
PI2 = float.fromhex('0x1.3bd3cc9be45dep+3')
LOG2PI_INV = float.fromhex('-0x1.ce6bb25aa1316p-2')  # log(2/pi)
SQRT2 = float.fromhex('0x1.6a09e667f3bccp+0')
KU2 = 2.0 ** -102


def up(r):
    return r * (1.0 + 2.0 ** -46) + 2.0 ** -1020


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


def scaleBall(a, e):
    return (ldexp(a[0], e), ldexp(a[1], e), ldexp(a[2], e) + 2.0 ** -1074)


def cdiv(a, b):
    la = l1(a[0], a[1])
    lb = l1(b[0], b[1])
    aOut = la > 0.0 and not (la >= 2.0 ** -400 and la <= 2.0 ** 400)
    bOut = not (lb >= 2.0 ** -400 and lb <= 2.0 ** 400)
    if (aOut or bOut) and lb > 0.0 and la < inf and lb < inf:
        ea = 0
        if la > 0.0:
            ea = frexp(la)[1]
        eb = frexp(lb)[1]
        o = cdiv(scaleBall(a, -ea), scaleBall(b, -eb))
        r = scaleBall(o, ea - eb)
        return (r[0], r[1], up(r[2]))
    n = b[0] * b[0] + b[1] * b[1]
    re = (a[0] * b[0] + a[1] * b[1]) / n
    im = (a[1] * b[0] - a[0] * b[1]) / n
    mb = modDown(b[0], b[1])
    if not (b[2] < mb):
        return (re, im, inf)
    ma = modUp(a[0], a[1])
    prop = (ma * b[2] + modUp(b[0], b[1]) * a[2]) / (mb * (mb - b[2]))
    mid = 5.5 * U * ma / mb
    return (re, im, up(prop + mid))


def cexp(z):
    ex = exp(z[0]) if z[0] < 709.78 else inf
    c = cos(z[1])
    s = sin(z[1])
    re = ex * c
    im = ex * s
    exu = ex * (1.0 + UL)
    em = expm1(z[2]) if z[2] < 709.78 else inf
    r = exu * (em * (1.0 + UL) + 2.5 * UL + U)
    return (re, im, up(r))


def cexpm1(z):
    if l1(z[0], z[1]) >= 0.5:
        e = cexp(z)
        re = e[0] - 1.0
        return (re, e[1], up(e[2] + U * fabs(re)))
    em = expm1(z[0])
    c = cos(fabs(z[1]))
    s = sin(z[1])
    sh = sin(0.5 * z[1])
    t1 = em * c
    t2 = 2.0 * sh * sh
    ex = 1.0 + em
    re = t1 - t2
    im = ex * s
    mid = (2.0 * UL + 2.0 * U) * (fabs(t1) + t2 + fabs(im)) + U * (fabs(re) + fabs(im))
    r = ex * (1.0 + UL) * expm1(z[2]) * (1.0 + UL) + mid
    return (re, im, up(r))


def clog1p(z):
    opre = 1.0 + z[0]
    if not (opre > z[2] or fabs(z[1]) > z[2]):
        return (0.0, 0.0, inf)
    m2 = z[0] * (2.0 + z[0]) + z[1] * z[1]
    em2 = 3.0 * U * (fabs(z[0]) * fabs(2.0 + z[0]) + z[1] * z[1])
    l = log1p(m2)
    re = 0.5 * l
    im = atan2(z[1], opre)
    onep = 1.0 + m2 - em2
    if not (onep > 0.0):
        return (re, im, inf)
    mod = sqrt(onep) * (1.0 - 2.0 * U)
    if not (z[2] < mod):
        return (re, im, inf)
    mid = 0.5 * (em2 / onep + UL * fabs(l)) + U * fabs(re) + UL * fabs(im) + 2.0 * U * fabs(z[1]) / mod
    e = z[2] / mod
    prop = e / (1.0 - e) * (1.0 + 4.0 * U)
    return (re, im, up(mid + prop))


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
        return (p, q, inf)
    prop = w[2] / (SQRT2 * sqrt(modLo - w[2]) * (1.0 - 2.0 * U))
    mid = 3.5 * U * (fabs(p) + fabs(q))
    return (p, q, up(prop + mid))


def clog1pMinus(z):
    m = modUp(z[0], z[1]) + z[2]
    if m <= 0.25:
        if m == 0.0:
            return (0.0, 0.0, 0.0)
        e = frexp(m)[1]
        n = (54 + (-e) - 1) // (-e)
        pr = 1.0 / (n + 1)
        pi = 0.0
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


# ---------------------------------------------------------------- double-double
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
    return (p, fma(a, b, -p))


def dd_add_d(x, y):  # DWPlusFP
    s = twoSum(x[0], y)
    v = x[1] + s[1]
    return fastTwoSum(s[0], v)


def dd_add(x, y):  # AccurateDWPlusDW
    s = twoSum(x[0], y[0])
    t = twoSum(x[1], y[1])
    c = s[1] + t[0]
    v = fastTwoSum(s[0], c)
    w = t[1] + v[1]
    return fastTwoSum(v[0], w)


def dd_neg(x):
    return (-x[0], -x[1])


def dd_mul_d(x, y):  # DWTimesFP3
    c = twoProd(x[0], y)
    cl3 = fma(x[1], y, c[1])
    return fastTwoSum(c[0], cl3)


def dd_mulAccurateFP1(x, y):
    c = twoProd(x[0], y)
    cl2 = x[1] * y
    t = fastTwoSum(c[0], cl2)
    tl2 = t[1] + c[1]
    return fastTwoSum(t[0], tl2)


def dd_div(x, y):  # DWDivDW2
    th = x[0] / y[0]
    r = dd_mulAccurateFP1(y, th)
    p = twoSum(x[0], -r[0])
    dl = x[1] - r[1]
    d = p[1] + dl
    d = p[0] + d
    tl = d / y[0]
    return fastTwoSum(th, tl)
