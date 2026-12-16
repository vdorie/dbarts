"""The target's node in second-order form (nonlean.tex): the engine's tables and the tests' references.

    python3 -B gen_pgsecond_refs.py tables ../../../../src/bartcore/pgdensity.hpp
    python3 -B gen_pgsecond_refs.py refs ../../../../tests/cpp/pgsecond_refs.inc

`tables` rewrites the block between the header's two "generated tables" lines:

- kQ[k], k = 1..64, the double nearest Q_k = (2^(2k) - 1) zeta(2k) / pi^(2k) - (4 / pi^2)^k
  (= sum_{j >= 2} c'_j^-k, c'_j = pi^2 (j - 1/2)^2), at 250 digits (the difference cancels about 0.95 k digits),
  each k >= 8 checked against the direct sum over 2 <= j <= 400 to 30 digits; kQdd[k], k = 1..35, the
  double-double nearest Q_k; kPiSq4dd, pi^2 / 4 as a double-double; kC2Lo, the double just below 9 pi^2 / 4;
  kInvFact2[k], k = 0..15, the double nearest 1 / (k + 2)!.

`refs` writes tests/cpp/pgsecond_refs.inc, included by tests/cpp/test_pgdensity.cpp:

- kNodeCases: the node exponent E = 2 x Delta - b D at nodes y up to and past both gates (the second-order form's
  |Delta| <= a_2 / 8, the lean form's |delta| <= 1/4), D = log cosh w - log cosh w0 on the branch continuous from
  y = 0 (the principal value, its branch integer fixed by the product sum_j Log(1 + Delta / a_j), each factor
  principal), at 60 digits; at W0 at the v cap (x / b = 2.5e5), x / b near 25, 2.5, 0.75 and 0.375, W0 near 0 of both
  signs and at 0, w0 just below and just above 1, w0 near 325 on both sides, and w0 3 and 30; b in {0.2, 1, 64, 1e6,
  1e9}. Each x is chosen so that the engine's saddle, rounded to 26 bits of w0 (nearest) or v (down), is a stated
  grid point with a margin of a quarter step; the table records that W0 and the engine's rho, and the test checks
  both.
- kCoefCases: c = 2 x - b T1(W0) (W0 < 1) or ct = 4 x w0 - b tanh w0 (w0 >= 1) at 18 W0 per b in {1, 1e6, 1e12},
  including the v cap and w0 above 325; kSigmaCases: S_n / n, n = 2..20, at the non-lean W0, by mpmath's nsum (n <= 8)
  or the direct sum to j = 400, and
  checked against the series in W0 over the 250-digit Q_k (to k = 128) to 30 digits.
- kExpm1mxCases: expm1(z) - z at random z with |z| <= 1/2, some with a radius, and at a z whose engine bound
  m = |z|^+ is 1/2 exactly.
- kTailBoundCases and kTruncationCases: Lemma 2.3's bound s2 r^(N-1) / ((N + 1) (1 - r)) and Lemma 3.2's
  m^(n+2) / ((n + 2)! (1 - m / (n + 3))) at listed arguments, including r = 1/8 and m = 1/2, at 40 digits.

Run from this folder in the environment of ../requirements.txt."""
import math, random, re, sys
import mpmath as mp

U = 2.0 ** -53
KPI_SQUARED = float.fromhex('0x1.3bd3cc9be45dep+3')
VCAP = float.fromhex('0x1.91ffp+0')
NMAX = 20
KQ = 64
KQDD = 35


def hx(v):
    return float(v).hex()


def dd_of(v):
    hi = float(v)
    lo = float(mp.mpf(v) - hi)
    return hi, lo


# ------------------------------------------------------------------ tables
def q_exact(k):
    with mp.workdps(250):
        v = (mp.mpf(2) ** (2 * k) - 1) * mp.zeta(2 * k) / mp.pi ** (2 * k) - (4 / mp.pi ** 2) ** k
        if k >= 8:
            d = mp.fsum((mp.pi ** 2 * (j - mp.mpf(1) / 2) ** 2) ** (-k) for j in range(2, 401))
            assert abs(v - d) <= mp.mpf(10) ** -30 * v, k
        return +v


def c2lo():
    with mp.workdps(60):
        t = 9 * mp.pi ** 2 / 4
        v = float(t)
        if mp.mpf(v) > t:
            v = math.nextafter(v, 0.0)
        return v


def tables_block():
    with mp.workdps(250):
        Q = [None] + [q_exact(k) for k in range(1, KQ + 1)]
        pisq4 = mp.pi ** 2 / 4
        lines = ['/// Q_k = sum_{j >= 2} (pi^2 (j - 1/2)^2)^-k, k = 1..64 (index 0 unused), each the double',
                 '/// nearest.',
                 'inline constexpr double kQ[65] = {']
        vals = ['0.0'] + [hx(Q[k]) for k in range(1, KQ + 1)]
        for i in range(0, len(vals), 4):
            lines.append('    ' + ', '.join(vals[i:i + 4]) + ',')
        lines.append('};')
        lines.append('/// Q_k, k = 1..35 (index 0 unused), each the double-double nearest.')
        lines.append('inline constexpr dd::DD kQdd[36] = {')
        dds = ['{0.0, 0.0}'] + ['{%s, %s}' % tuple(hx(v) for v in dd_of(Q[k])) for k in range(1, KQDD + 1)]
        for i in range(0, len(dds), 2):
            lines.append('    ' + ', '.join(dds[i:i + 2]) + ',')
        lines.append('};')
        lines.append('/// pi^2 / 4 as a double-double (error at most 2^-105).')
        lines.append('inline constexpr dd::DD kPiSq4dd{%s, %s};' % tuple(hx(v) for v in dd_of(pisq4)))
    lines.append('/// The double just below 9 pi^2 / 4 = c\'_2, a lower bound on it.')
    lines.append('inline constexpr double kC2Lo = %s;' % hx(c2lo()))
    lines.append('/// 1 / (k + 2)!, k = 0..15, each the double nearest.')
    lines.append('inline constexpr double kInvFact2[16] = {')
    with mp.workdps(40):
        iv = [hx(1 / mp.factorial(k + 2)) for k in range(16)]
    for i in range(0, 16, 4):
        lines.append('    ' + ', '.join(iv[i:i + 4]) + ',')
    lines.append('};')
    return '\n'.join(lines) + '\n'


BEGIN = '// The second-order forms\' tables, generated at 250 digits; regenerate rather than edit.\n'
END = '// End of the generated tables.\n'


def write_tables(path):
    s = open(path).read()
    i = s.index(BEGIN) + len(BEGIN)
    j = s.index(END)
    s = s[:i] + tables_block() + s[j:]
    open(path, 'w').write(s)
    print(f'wrote the tables into {path}; kC2Lo {hx(c2lo())}')


# ------------------------------------------------------------------ the engine's saddle, in binary64
def round_down24(v):
    f, e = math.frexp(v)
    return math.ldexp(math.floor(math.ldexp(f, 24)), e - 24)


def engine_rho(W0):
    T1 = W0 + 0.25 * KPI_SQUARED
    target = max(W0, 0.5 * T1)
    return round_down24(math.sqrt(target) * (1.0 - 4.0 * U))


def grid26(v, mode):
    f, e = math.frexp(v)
    g = math.floor(math.ldexp(f, 26)) if mode == 'down' else round(math.ldexp(f, 26))
    return math.ldexp(g, e - 26), math.ldexp(1.0, e - 26)


def bisect(f, lo, hi):
    """The root of f, positive at lo and not at hi, by bisection to the working precision."""
    for _ in range(mp.mp.prec + 10):
        mid = (lo + hi) / 2
        if f(mid) > 0:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def solve_w(c):
    """tanh(w) / w = c, c < 1."""
    c = mp.mpf(c)
    return bisect(lambda w: mp.tanh(w) - c * w, mp.mpf(0), 1 / c)


def solve_v(c):
    """tan(v) / v = c, c > 1, on (0, pi/2)."""
    c = mp.mpf(c)
    return bisect(lambda v: c * v - mp.tan(v), mp.mpf(0), mp.pi / 2)


def saddle_case(b, kind, target):
    """x with the engine's W0 a 26-bit grid point; kind 'xb' (target x / b), 'w' (target w0), 'v' (target v),
    'cap' (x / b = 2.5e5) or 'zero' (x / b = 1/4)."""
    with mp.workdps(60):
        if kind == 'xb':
            c = 4 * target
            kind, target = ('v', float(solve_v(c))) if c > 1 else ('w', float(solve_w(c)))
        if kind == 'cap':
            x = 2.5e5 * b
            return x, -VCAP * VCAP
        if kind == 'zero':
            return 0.25 * b, 0.0
        if kind == 'w':
            g, step = grid26(target, 'nearest')
            x = float(mp.mpf(b) / 4 * mp.tanh(g) / g)
            c = 4.0 * x / b
            wc = solve_w(c)
            assert abs(wc - g) < step / 4, (b, target)
            return x, g * g
        g, step = grid26(target, 'down')
        vs = mp.mpf(g) + mp.mpf(step) / 2
        x = float(mp.mpf(b) / 4 * mp.tan(vs) / vs)
        c = 4.0 * x / b
        vc = solve_v(c)
        assert g + step / 4 < vc < g + 3 * step / 4, (b, target)
        assert g < VCAP
        return x, -g * g


def T1_of(W0):
    W0 = mp.mpf(W0)
    if W0 > 0:
        w = mp.sqrt(W0)
        return mp.tanh(w) / (2 * w)
    if W0 < 0:
        v = mp.sqrt(-W0)
        return mp.tan(v) / (2 * v)
    return mp.mpf(1) / 2


def logcosh(W):
    return mp.log(mp.cosh(mp.sqrt(W)))


def D_continuous(W0, Delta):
    """log cosh w - log cosh w0 on the branch continuous from y = 0."""
    W0 = mp.mpf(W0)
    principal = logcosh(W0 + Delta) - logcosh(mp.mpc(W0))
    with mp.workdps(30):
        J = 400
        a = [mp.pi ** 2 * (j - mp.mpf(1) / 2) ** 2 + W0 for j in range(1, J + 1)]
        approx = mp.fsum(mp.log(1 + Delta / aj) for aj in a) + Delta * (T1_of(W0) - mp.fsum(1 / aj for aj in a))
    k = mp.nint((approx.imag - principal.imag) / (2 * mp.pi))
    D = principal + 2j * mp.pi * k
    assert abs(D - approx) < mp.mpf('1e-3'), (W0, Delta, D, approx)
    return D


def round_y(y):
    """y with 20 significant bits (below y), so y^2 and 2 rho y are exact doubles."""
    f, e = math.frexp(y)
    return math.ldexp(math.floor(math.ldexp(f, 20)), e - 20)


NODE_B = [0.2, 1.0, 64.0, 1e6, 1e9]
NODE_W0 = [('cap', None), ('xb', 25.0), ('xb', 2.5), ('xb', 0.75), ('xb', 0.375), ('v', 2.0 ** -10),
           ('zero', None), ('w', 2.0 ** -10), ('w', 1.0 - 2.0 ** -20), ('w', 1.0 + 2.0 ** -20), ('w', 3.0),
           ('w', 30.0), ('w', 325.0 - 2.0 ** -10), ('w', 325.0 + 2.0 ** -10)]
SO_FRACTIONS = [1e-4, 0.01, 0.1, 0.4, 0.8, 0.98, 1.05, 1.5]
SL_FRACTIONS = [1e-4, 0.01, 0.1, 0.4, 0.8, 0.95, 1.1, 2.0]


def node_ys(W0, rho, kC2Lo):
    """The nodes y and the form the engine must take at each: 0 the second-order form, 3 the direct form past its
    gate; 1 the lean second-order form, 2 the lean form past its gate (NodeForm's order)."""
    if W0 < 1.0:
        a2lo = (kC2Lo + W0) * (1.0 - 2.0 * U)
        gate = 0.125 * a2lo
        ys = []
        for f in SO_FRACTIONS:
            F = f * gate
            y2 = (-4 * rho * rho + math.sqrt(16 * rho ** 4 + 4 * F * F)) / 2
            ys.append((round_y(math.sqrt(y2)), 0 if f <= 1 else 3))
        return ys
    w0 = mp.sqrt(mp.mpf(W0))

    def dmod(y):
        Delta = mp.mpc(-y * y, 2 * rho * y)
        return abs(Delta / (mp.sqrt(W0 + Delta) + w0))
    ys = []
    for f in SL_FRACTIONS:
        lo, hi = mp.mpf(0), mp.mpf(1)
        while dmod(hi) < f / 4:
            hi *= 2
        for _ in range(80):
            mid = (lo + hi) / 2
            if dmod(mid) < f / 4:
                lo = mid
            else:
                hi = mid
        ys.append((round_y(float(lo)), 1 if f <= 1 else 2))
    return ys


def node_cases(kC2Lo):
    out = []
    for b in NODE_B:
        for kind, target in NODE_W0:
            x, W0 = saddle_case(b, kind, target)
            rho = engine_rho(W0)
            with mp.workdps(60):
                for y, form in node_ys(W0, rho, kC2Lo):
                    Delta = mp.mpc(-mp.mpf(y) ** 2, 2 * mp.mpf(rho) * y)
                    assert float(Delta.real) == -y * y and float(Delta.imag) == 2.0 * rho * y
                    E = 2 * mp.mpf(x) * Delta - mp.mpf(b) * D_continuous(W0, Delta)
                    out.append((b, x, W0, rho, y) + dd_of(E.real) + dd_of(E.imag) + (form,))
    return out


COEF_B = [1.0, 1e6, 1e12]
COEF_W0 = [('cap', None), ('xb', 25.0), ('xb', 2.5), ('xb', 0.75), ('xb', 0.375), ('v', 0.3), ('v', 2.0 ** -12),
           ('zero', None), ('w', 2.0 ** -12), ('w', 0.5), ('w', 1.0 - 2.0 ** -20), ('w', 1.0 + 2.0 ** -20),
           ('w', 1.5), ('w', 3.0), ('w', 30.0), ('w', 325.0 - 2.0 ** -10), ('w', 325.0 + 2.0 ** -10), ('w', 1000.0)]


def S_nsum(W0, n):
    """S_n by mpmath's nsum for n <= 8 (it loses digits past that), else the direct sum over 2 <= j <= 400, whose
    rest is below 10^-36 of S_n."""
    W0 = mp.mpf(W0)
    term = lambda j: (mp.pi ** 2 * (j - mp.mpf(1) / 2) ** 2 + W0) ** (-n)
    if n <= 8:
        return mp.nsum(term, [2, mp.inf])
    return mp.fsum(term(j) for j in range(2, 401))


def S_series(W0, n, Q):
    W0 = mp.mpf(W0)
    s = mp.mpf(0)
    m = 0
    while True:
        t = mp.binomial(n + m - 1, m) * (-W0) ** m * Q[n + m]
        s += t
        if abs(t) < mp.mpf(10) ** -45 * abs(s) or m + n >= len(Q) - 1:
            break
        m += 1
    return s, m + n


def coef_cases(Q):
    coefs, sigmas = [], []
    seen = set()
    for b in COEF_B:
        for kind, target in COEF_W0:
            x, W0 = saddle_case(b, kind, target)
            with mp.workdps(60):
                if W0 < 1.0:
                    v = 2 * mp.mpf(x) - mp.mpf(b) * T1_of(W0)
                    lean = False
                else:
                    w0 = math.sqrt(W0)
                    v = 4 * mp.mpf(x) * w0 - mp.mpf(b) * mp.tanh(w0)
                    lean = True
                coefs.append((b, x, W0) + dd_of(v) + (lean,))
            if W0 < 1.0 and b == 1.0 and W0 not in seen:
                seen.add(W0)
                with mp.workdps(50):
                    row = []
                    for n in range(2, NMAX + 1):
                        s = S_nsum(W0, n)
                        s2, top = S_series(W0, n, Q)
                        assert top < len(Q) - 1 and abs(s - s2) <= mp.mpf(10) ** -30 * s, (W0, n, s, s2)
                        row.append(dd_of(s / n))
                sigmas.append((b, x, W0, row))
    return coefs, sigmas


def engine_modup(re, im):
    return math.sqrt(re * re + im * im) * (1.0 + 4.0 * U)


def expm1mx_cases():
    rng = random.Random(20261216)
    out = []
    with mp.workdps(40):
        def add(zr, zi, r):
            z = mp.mpc(zr, zi)
            g = mp.expm1(z) - z
            out.append((zr, zi, r) + dd_of(g.real) + dd_of(g.imag))
        # m = 1/2 exactly: the largest real z whose bound is 1/2
        z = 0.5
        while engine_modup(z, 0.0) > 0.5:
            z = math.nextafter(z, 0.0)
        assert engine_modup(z, 0.0) == 0.5
        add(z, 0.0, 0.0)
        add(-z, 0.0, 0.0)
        for i in range(400):
            m = 0.5 * rng.random() ** (1 + 6 * (i % 4))
            t = 2 * math.pi * rng.random()
            r = 0.0 if i % 2 == 0 else m * 2.0 ** -rng.randint(10, 50)
            zr, zi = m * math.cos(t), m * math.sin(t)
            if engine_modup(zr, zi) + r > 0.5:
                continue
            add(zr, zi, r)
    return out


def bound_cases():
    tails, truncs = [], []
    with mp.workdps(40):
        for r in (0.125, 0.1, 0.03, 1e-3, 1e-6):
            for N in (2, 3, 5, 8, 12, 20):
                for s2 in (0.0025, 1.0):
                    v = mp.mpf(s2) * mp.mpf(r) ** (N - 1) / ((N + 1) * (1 - mp.mpf(r)))
                    tails.append((r, N, s2) + dd_of(v))
        for m in (0.5, 0.3, 0.0625, 2.0 ** -5, 0.03, 2.0 ** -6, 1e-3, 1e-8):
            for n in (1, 2, 5, 8, 10, 12, 15):
                v = mp.mpf(m) ** (n + 2) / (mp.factorial(n + 2) * (1 - mp.mpf(m) / (n + 3)))
                truncs.append((m, n) + dd_of(v))
    return tails, truncs


def write_refs(path):
    kC2Lo = c2lo()
    with mp.workdps(250):
        Q = [None] + [q_exact(k) for k in range(1, 2 * KQ + 1)]  # the check's series runs past the table
    nodes = node_cases(kC2Lo)
    coefs, sigmas = coef_cases(Q)
    gs = expm1mx_cases()
    tails, truncs = bound_cases()
    with open(path, 'w') as o:
        w = o.write
        w('// Generated by docs/design/approximate-draws-proof/scripts/gen_pgsecond_refs.py; do not edit.\n')
        w('// Regenerate from that folder: python3 -B gen_pgsecond_refs.py refs ../../../../tests/cpp/pgsecond_refs.inc\n')
        w(f'// mpmath {mp.__version__}.\n\n')
        w('// {b, x, W0, rho, y, E.re.hi, E.re.lo, E.im.hi, E.im.lo, form}: form 0 the second-order form, 1 the\n'
          '// lean second-order form, 2 the lean form, 3 the direct form\n')
        w('static const NodeCase kNodeCases[] = {\n')
        for c in nodes:
            w('  {' + ', '.join(hx(v) for v in c[:-1]) + f', {c[-1]}' + '},\n')
        w('};\n\n')
        w('// {b, x, W0, ref.hi, ref.lo, lean}: c = 2 x - b T1(W0) or, lean, ct = 4 x w0 - b tanh w0\n')
        w('static const CoefCase kCoefCases[] = {\n')
        for c in coefs:
            w('  {' + ', '.join(hx(v) for v in c[:5]) + f", {'true' if c[5] else 'false'}" + '},\n')
        w('};\n\n')
        w('// {b, x, W0, {S_n / n as {hi, lo}, n = 2..20}}\n')
        w('static const SigmaCase kSigmaCases[] = {\n')
        for b, x, W0, row in sigmas:
            w('  {' + ', '.join(hx(v) for v in (b, x, W0)) + ',\n   {' + ',\n    '.join('{%s, %s}' % (hx(h), hx(l)) for h, l in row) + '}},\n')
        w('};\n\n')
        w('// {z.re, z.im, z.r, g.re.hi, g.re.lo, g.im.hi, g.im.lo}, g = expm1(z) - z at the midpoint\n')
        w('static const Expm1mxCase kExpm1mxCases[] = {\n')
        for c in gs:
            w('  {' + ', '.join(hx(v) for v in c) + '},\n')
        w('};\n\n')
        w('// {r, N, s2, bound.hi, bound.lo}: s2 r^(N-1) / ((N + 1) (1 - r))\n')
        w('static const TailBoundCase kTailBoundCases[] = {\n')
        for r, N, s2, hi, lo in tails:
            w(f'  {{{hx(r)}, {N}, {hx(s2)}, {hx(hi)}, {hx(lo)}}},\n')
        w('};\n\n')
        w('// {m, n, bound.hi, bound.lo}: m^(n+2) / ((n + 2)! (1 - m / (n + 3)))\n')
        w('static const TruncationCase kTruncationCases[] = {\n')
        for m, n, hi, lo in truncs:
            w(f'  {{{hx(m)}, {n}, {hx(hi)}, {hx(lo)}}},\n')
        w('};\n')
    print(f'wrote {path}: {len(nodes)} nodes, {len(coefs)} coefficients, {len(sigmas)} sigma rows, '
          f'{len(gs)} expm1mx, {len(tails)} tail bounds, {len(truncs)} truncation bounds')


if __name__ == '__main__':
    if sys.argv[1] == 'tables':
        write_tables(sys.argv[2])
    elif sys.argv[1] == 'refs':
        write_refs(sys.argv[2])
    else:
        sys.exit(__doc__)
