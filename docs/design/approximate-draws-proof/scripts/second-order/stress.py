"""Node stress: the second-order forms against the direct form in mpmath at
y spread up to the gates (|Delta| <= a_2 / 8; |delta| + r <= 1/4), over W0
from the v cap to deep in the lean range, b 0.2 to 1e12."""
import sys, os, math, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mpmath as mp
import target as T

mp.mp.dps = 60
random.seed(1)


def eref(t, y):
    D = mp.mpf(-y) * y + 2j * mp.mpf(t.rho) * y
    W = mp.mpf(t.W0) + D
    w = mp.sqrt(W)
    if t.W0 >= 0:
        l0 = mp.log(mp.cosh(mp.sqrt(mp.mpf(t.W0))))
    else:
        l0 = mp.log(mp.cos(mp.sqrt(-mp.mpf(t.W0))))
    # continuous branch: the partial-fraction sum's value, checked against
    # log cosh up to 2 pi i
    lc = mp.log(mp.cosh(w))
    return 2 * mp.mpf(t.x) * D - t.b * (lc - l0), D


worst = {'so': 0.0, 'sl': 0.0}
count = {'so': 0, 'sl': 0}
for b in [0.2, 1.0, 64.0, 1e4, 1e6, 1e9, 1e12]:
    for f in [1e-4, 1e-2, 0.2, 0.24, 0.249, 0.251, 0.3, 0.5, 1.0, 10.0, 1e3, 1e6]:
        t = T.Target(b, 0.0)
        t.prepare(b * f)
        for i in range(60):
            if t.W0 < 1.0 and t.second:
                ymax = math.sqrt(T.THETA * t.a2lo) * 0.999
            else:
                ymax = 0.5 * math.sqrt(max(t.w0, 1.0))
            y = ymax * random.random() ** 2
            y = float(mp.mpf(y))
            y = math.ldexp(math.floor(math.ldexp(y, 30)), -30)
            if y == 0.0:
                continue
            ball, kind = t.node(y, 'new')
            if kind not in worst:
                continue
            e, D = eref(t, y)
            # resolve the branch: the true continuous branch differs from the
            # principal log cosh by 2 pi i k; take k that brings it nearest
            k = mp.nint((mp.mpf(ball[1]) - mp.im(e)) / (2 * mp.pi * t.b)) if t.b > 0 else 0
            e = e + 2j * mp.pi * t.b * k
            err = float(abs(mp.mpc(ball[0], ball[1]) - e))
            if not math.isfinite(ball[2]):
                continue
            ratio = err / ball[2]
            count[kind] += 1
            if ratio > worst[kind]:
                worst[kind] = ratio
            if ratio > 1.0:
                print('NOT CONTAINED', b, f, y, kind, ratio, ball)
print('stress nodes', count, 'largest |E - E_ref| / r', worst)
