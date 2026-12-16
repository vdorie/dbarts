"""Per (b, psi): the largest radius of log f over the ten z for each form, the
step floor it implies (pgstep.hpp's stepFloor, with log q's largest radius from
the engine's floor table at that b), and the containment checks.
Usage: summarize.py grid.tsv > floor_table.txt"""
import sys, math
from collections import defaultdict

U = 2.0 ** -53
UL = 2.0 ** -51
# the engine's largest radius of log q over the pins at psi 0 and 8, per b
# (test_pgdensity.cpp's floor table at 1121a40cf); past 1e6, 1e6's value
RQ = {0.2: 9.65e-15, 0.5: 9.07e-15, 1.0: 2.52e-14, 2.5: 1.8e-14, 8.0: 1.94e-14, 16.0: 1.75e-14,
      64.0: 1.89e-14, 1e3: 2.82e-14, 1e4: 2.21e-14, 1e5: 3.68e-14, 2e5: 3.69e-14, 5e5: 3.7e-14,
      1e6: 3.7e-14}


def up(r):
    return r * (1.0 + 2.0 ** -46) + 2.0 ** -1020


def stepFloor(rf, rq, mf, mq):
    radii = 2.0 * rf + 2.0 * rq
    mag = 2.0 * (mf + mq) + radii
    return up(2.0 * radii + 18.0 * U * mag) + 2.0 * UL + 2.0 ** -999 + 2.0 ** -52


def main():
    rows = [l.rstrip('\n').split('\t') for l in open(sys.argv[1])]
    hdr = rows[0]
    ix = {k: i for i, k in enumerate(hdr)}
    agg = defaultdict(lambda: dict(rad=0.0, radh2=0.0, mid=0.0, err=0.0, node=0.0, zrad=None, kinds=set()))
    worst = defaultdict(lambda: (0.0, None))
    for r in rows[1:]:
        b, psi, z, form = float(r[ix['b']]), float(r[ix['psi']]), float(r[ix['z']]), r[ix['form']]
        a = agg[(b, psi, form)]
        rad = float(r[ix['rad']])
        if rad > a['rad']:
            a['rad'], a['zrad'] = rad, z
        a['radh2'] = max(a['radh2'], float(r[ix['radh2']]))
        a['mid'] = max(a['mid'], abs(float(r[ix['mid']])))
        a['err'] = max(a['err'], float(r[ix['errref']]))
        a['node'] = max(a['node'], float(r[ix['worstNode']]))
        for kv in r[ix['kinds']].split(','):
            a['kinds'].add(kv.split(':')[0])
    bs = sorted(set(k[0] for k in agg))
    psis = sorted(set(k[1] for k in agg))
    forms = ['old', 'so', 'new']
    print('per (b, psi): largest radius of log f over z (z at it), step floor; containment: largest |mid - ref| / rad '
          'and largest node |E - E_ref| / r over z')
    print('%-7s %-5s | %-26s | %-26s | %-26s | %s' % ('b', 'psi', 'old: rad_f (z) floor', 'so: rad_f (z) floor',
                                                      'new: rad_f (z) floor', 'new: mid/ref node/ref paths'))
    best = {f: (0.0, None) for f in forms}
    bestTo1e6 = {f: (0.0, None) for f in forms}
    for b in bs:
        for psi in psis:
            cells = []
            for f in forms:
                a = agg[(b, psi, f)]
                rq = RQ.get(b, RQ[1e6])
                fl = stepFloor(a['rad'], rq, a['mid'], a['mid'] + 1.0)
                a['floor'] = fl
                if fl > best[f][0]:
                    best[f] = (fl, (b, psi, a['zrad']))
                if b <= 1e6 and fl > bestTo1e6[f][0]:
                    bestTo1e6[f] = (fl, (b, psi, a['zrad']))
                cells.append('%.3g (%g) %.3g' % (a['rad'], a['zrad'], fl))
            a = agg[(b, psi, 'new')]
            print('%-7g %-5g | %-26s | %-26s | %-26s | %.2g %.2g %s' % (b, psi, cells[0], cells[1], cells[2],
                                                                     a['err'], a['node'], ','.join(sorted(a['kinds']))))
    allErr = max(a['err'] for a in agg.values())
    allNode = max(a['node'] for a in agg.values())
    print()
    for f in forms:
        print('form %-3s: largest floor to b 1e6 %.3g at (b, psi, z) %s; over all b %.3g at %s' % (
            f, bestTo1e6[f][0], bestTo1e6[f][1], best[f][0], best[f][1]))
    print('containment over every pin and form: largest |mid - ref| / rad %.3g, largest node |E - E_ref| / r %.3g' % (
        allErr, allNode))
    rel = max(agg[k]['radh2'] / agg[k]['rad'] for k in agg)
    print('radius at spacing h/2 over radius at h: at most %.4f' % rel)


main()
