import math
from mpmath import mp, mpf
import spec_impl as S
from c4_coeffs import W0s, T1, bs  # reruns c4 (cheap)
rows = []
for W0 in W0s:
    t1 = T1(W0)
    for b in bs:
        for f in [1.0, 1 + 2 ** -30, 0.5, 3.0]:
            x = float(b * t1 / 2) * f
            if not (0 < 2 * x < 2.0 ** 900):
                continue
            so = S.SO(W0, x, b)
            if not so.ok:
                continue
            c = 2 * mpf(x) - mpf(b) * t1
            cm, cr = so.c
            rows.append((float(abs(mpf(cm) - c) / mpf(cr)), W0, b, f, cm, cr, float(c)))
rows.sort(reverse=True)
for r in rows[:12]:
    print("ratio %.3f W0=%.6g b=%.3g xf=%g cm=%.3e cr=%.3e c=%.3e" % r)
