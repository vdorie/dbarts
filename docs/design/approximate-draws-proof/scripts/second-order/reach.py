"""Node containment and radii far into both tails: x = mean times
{1e-3, 1e-2, 0.1, 2, 10, 100, 1000} (the saddle capped at x about 320 b).
Usage: reach.py OUT"""
import sys, os, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mpmath as mp
import run
from target import Target
from math import sqrt

out = open(sys.argv[1] + '.tsv', 'w')
out.write('b\tpsi\tmult\tx\tW0\tform\trad\tmidErr/rad\tworstNode\tkinds\n')
worst = 0.0
worstMid = 0.0
for b in [1.0, 64.0, 1e3, 1e5, 1e6]:
    for psi in [0.0, 1.0, 2.01, 8.0]:
        T = Target(b, psi)
        mean = float(b * run.pg1_mean(psi))
        for mult in [1e-3, 1e-2, 0.1, 2.0, 10.0, 100.0, 1000.0]:
            x = mean * mult
            T.prepare(x)
            cEst = 8.0 * T.vt * T.rho ** 2
            if not (cEst > 0):
                continue
            h = run.roundDownStep(1.0 / sqrt(2.0 * cEst) / 3.0)
            h = min(h, run.roundDownStep(0.5 / sqrt(x)), run.roundDownStep(T.rho / 16.0))
            o = run.evaluate(T, h / 2.0)
            ref = o['refsum'][1]
            for f in run.FORMS:
                r1 = o[f][2]
                e = float(abs(mp.mpf(r1['mid']) - ref)) / r1['rad']
                worst = max(worst, o['worst'][f])
                worstMid = max(worstMid, e)
                kinds = ','.join('%s:%d' % kv for kv in sorted(o['kinds'][f].items()))
                out.write('%g\t%g\t%g\t%.6g\t%.4g\t%s\t%.3g\t%.2g\t%.2g\t%s\n' % (b, psi, mult, x, T.W0, f, r1['rad'], e,
                                                                         o['worst'][f], kinds))
            out.flush()
print('reach: largest node |E - E_ref| / r %.3g, largest |mid - ref| / rad %.3g' % (worst, worstMid))
