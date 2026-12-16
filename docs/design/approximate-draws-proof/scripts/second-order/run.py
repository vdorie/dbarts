"""The check of nonlean.tex: at each pin (b, psi, z), the trapezoid sum of the
engine (pgdensity.hpp's logDensity main sum) with each form of the node
exponent, its radius as the code forms it, every node's ball checked against
the node exponent in mpmath (60 digits, by the direct form
lambda(w) - lambda(w0), the continuous branch), and log f checked against
Arb's reference (psi 0 and 8, pgdensity_refs.inc) or an mpmath sum (others).

Usage: run.py OUT [b,...] [psi,...]   (writes OUT.tsv and prints a summary)"""
import sys, re, math, time, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from math import fabs, sqrt, inf
import mpmath as mp
from balls import *
from target import Target, roundDown24

mp.mp.dps = 60
SCRIPTS = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, SCRIPTS)
from pgref import pg1_mean, pg1_var

ZS = [-4.0, -2.0, -1.0, 0.0, 0.5, 1.5, 3.0, 5.0, 8.0, 12.0]
BS = [0.2, 0.5, 1.0, 2.5, 8.0, 16.0, 64.0, 1e3, 1e4, 1e5, 2e5, 5e5, 1e6]
PSIS = [0.0, 0.25, 0.5, 1.0, 1.5, 1.9, 1.99, 2.01, 2.5, 3.0, 4.0, 6.0, 8.0]
FORMS = ['old', 'so', 'new']


def loadRefs():
    s = open(os.path.join(SCRIPTS, '..', '..', '..', '..', 'tests', 'cpp', 'pgdensity_refs.inc')).read()
    i = s.index('kFPins[]')
    j = s.index('};', i)
    refs = {}
    for row in re.findall(r'\{([^{}]*)\}', s[i:j]):
        f = [float.fromhex(v.strip()) for v in row.split(',')]
        refs[(f[0], f[1], f[2])] = (f[3], mp.mpf(f[4]) + mp.mpf(f[5]))
    return refs


def pinX(b, psi, z):
    mean = float(b * pg1_mean(psi))
    sd = float(mp.sqrt(b * pg1_var(psi)))
    x = mean + z * sd
    return x if x > 0 else mean / 20


def roundDownStep(h):
    f, e = math.frexp(h)
    return math.ldexp(math.floor(f * 16.0), e - 4)


def eRef(T, y):
    """2 x Delta - b (lambda(w) - lambda(w0)), lambda(om) = om - log 2 +
    log1p(e^{-2 om}) on Re om > 0 (the continuous branch); lambda(w0) =
    log cos v at w0 = i v."""
    x, b, W0 = mp.mpf(T.x), mp.mpf(T.b), mp.mpf(T.W0)
    y = mp.mpf(y)
    rho = mp.mpf(T.rho)
    Delta = mp.mpc(-y * y, 2 * rho * y)
    w = mp.sqrt(W0 + Delta)
    lam = lambda om: om - mp.log(2) + mp.log1p(mp.exp(-2 * om))
    if W0 > 0:
        l0 = lam(mp.sqrt(W0))
    elif W0 < 0:
        l0 = mp.log(mp.cos(mp.sqrt(-W0)))
    else:
        l0 = mp.mpf(0)
    return 2 * x * Delta - b * (lam(w) - l0)


def evaluate(T, h, checkNodes=True):
    """Nodes at spacing h; sums at h and 2h for each form."""
    x, rho = T.x, T.rho
    yStop = 1.0 / sqrt(x)
    out = {}
    nodes = []  # (y, {form: E}, Eref)
    k = 0
    absSum = {f: rho for f in FORMS}
    done = {f: False for f in FORMS}
    worst = {f: 0.0 for f in FORMS}
    kinds = {f: {} for f in FORMS}
    while True:
        k += 1
        y = k * h
        Es = {}
        for f in FORMS:
            E, kind = T.node(y, f)
            Es[f] = E
            kinds[f][kind] = kinds[f].get(kind, 0) + 1
        Er = eRef(T, y) if checkNodes else None
        if Er is not None:
            for f in FORMS:
                E = Es[f]
                err = abs(mp.mpc(E[0], E[1]) - Er)
                if not (E[2] > 0) or not math.isfinite(E[2]):
                    worst[f] = inf
                else:
                    worst[f] = max(worst[f], float(err) / E[2])
        nodes.append((y, Es, Er))
        stop = True
        for f in FORMS:
            E = Es[f]
            G = cmul(cexp(E), (rho, y, 0.0))
            gabs = modUp(G[0], G[1]) + G[2]
            absSum[f] += 2.0 * gabs
            if not (k > 4 and gabs < 2.0 ** -61 * absSum[f] and y > yStop and (k + 1) * h >= yStop):
                stop = False
        if stop or k > 200000:
            break
    for f in FORMS:
        res = {}
        for step in (1, 2):
            sel = nodes[step - 1::step]
            hh = h * step
            terms = [rho]
            rad = 0.0
            ddErr = 0.0
            run = rho
            for (y, Es, Er) in sel:
                G = cmul(cexp(Es[f]), (rho, y, 0.0))
                terms.append(2.0 * G[0])
                run += 2.0 * G[0]
                ddErr += fabs(run)
                rad += 2.0 * G[2]
            N = len(sel)
            S = math.fsum(terms)  # the code's double-double sum, near exact
            sHat = hh * S
            gN = 1.0 + (N + 4.0) * U
            rRound = up(hh * rad * gN + hh * ddErr * KU2 * gN + 4.0 * KU2 * hh * fabs(S) + U * fabs(sHat))
            EdEt = 2.0 * 2.0 ** -56 * sHat  # level 0's targets, a stand-in
            R = up(rRound + EdEt)
            ls = math.log(sHat)
            e = R / sHat * (1.0 + 2.0 * U)
            radS = e / (1.0 - e) * (1.0 + 4.0 * U) + UL * fabs(ls)
            mid = T.lead[0] + ls
            radTot = up(T.lead[1] + radS + U * fabs(mid))
            res[step] = dict(mid=mid, rad=radTot, nodeRad=hh * rad / sHat, N=N, sHat=sHat)
            if Er is not None and f == 'old' and step == 1:
                pass
        out[f] = res
    # a reference log f from the exact node values (mpmath) at h
    if checkNodes:
        Sref = mp.mpf(rho) + 2 * mp.fsum(mp.re(mp.exp(Er) * mp.mpc(rho, y)) for (y, Es, Er) in nodes)
        Sref2 = mp.mpf(rho) + 2 * mp.fsum(mp.re(mp.exp(Er) * mp.mpc(rho, y)) for (y, Es, Er) in nodes[1::2])
        out['refsum'] = (T.leadMp + mp.log(h * Sref), T.leadMp + mp.log(2 * h * Sref2))
    out['worst'] = worst
    out['kinds'] = kinds
    return out


def stepFloor(rf, rq, mf, mq):
    radii = 2.0 * rf + 2.0 * rq
    mag = 2.0 * (mf + mq) + radii
    return up(2.0 * radii + 18.0 * U * mag) + 2.0 * UL + 2.0 ** -999 + 2.0 ** -52


def main():
    outp = sys.argv[1]
    bs = [float(v) for v in sys.argv[2].split(',')] if len(sys.argv) > 2 else BS
    psis = [float(v) for v in sys.argv[3].split(',')] if len(sys.argv) > 3 else PSIS
    refs = loadRefs()
    fo = open(outp + '.tsv', 'w')
    fo.write('b\tpsi\tz\tx\tW0\tlean\tN\tform\trad\tradh2\tnodeRad\tmid\tref\terrref\tworstNode\tkinds\tcErrOk\n')
    for b in bs:
        for psi in psis:
            t0 = time.time()
            T = Target(b, psi)
            for z in ZS:
                key = (b, psi, z)
                if key in refs:
                    x, ref = refs[key]
                    refkind = 'arb'
                else:
                    x = pinX(b, psi, z)
                    ref = None
                    refkind = 'mp'
                T.prepare(x)
                cOk = ''
                if T.second:
                    cOk = 'c:%.2g' % (float(abs(T.cMp - mp.mpf(T.c[0]))) / T.c[1])
                # h: a third of the Gaussian scale 1/sqrt(2 cEst), on the ladder
                cEst = 8.0 * T.vt * T.rho ** 2
                h = roundDownStep(1.0 / sqrt(2.0 * cEst) / 3.0)
                h = min(h, roundDownStep(0.5 / sqrt(x)), roundDownStep(T.rho / 16.0))
                out = evaluate(T, h / 2.0)
                if ref is None:
                    ref = out['refsum'][1]
                for f in FORMS:
                    r1 = out[f][2]  # spacing h
                    r2 = out[f][1]  # spacing h / 2
                    err = float(abs(mp.mpf(r1['mid']) - ref))
                    kinds = ','.join('%s:%d' % kv for kv in sorted(out['kinds'][f].items()))
                    fo.write('%g\t%g\t%g\t%.17g\t%.6g\t%d\t%d\t%s\t%.4g\t%.4g\t%.4g\t%.17g\t%s\t%.3g\t%.3g\t%s\t%s\n' % (
                        b, psi, z, x, T.W0, int(T.lean), r1['N'], f, r1['rad'], r2['rad'], r1['nodeRad'], r1['mid'],
                        refkind, err / r1['rad'], out['worst'][f], kinds, cOk))
                fo.flush()
            print('b=%g psi=%g done in %.0fs' % (b, psi, time.time() - t0), flush=True)
    fo.close()


if __name__ == '__main__':
    main()
