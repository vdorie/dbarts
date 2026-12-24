# Arb: |p - ptilde| on [0,4] by the mean-value form, p(4), the outer acceptance's least value, the constants the text quotes.
from flint import arb, ctx
ctx.prec = 120
pi = arb.pi(); t = arb(16) / 25; rt = arb(4) / 5; s2 = arb(2).sqrt()
Phi = lambda x: (-x / s2).erfc() / 2
def PQ(z):
    K = pi * pi / 8 + z * z / 2
    a = (-z).exp() * Phi((t * z - 1) / rt); b = z.exp() * Phi(-(t * z + 1) / rt)
    P = pi / (2 * K) * (-K * t).exp(); Q = 2 * (a + b)
    return K, P, Q, -(z / K + z * t) * P, 2 * (b - a)          # Q' = 2 (b - a): the normal density terms cancel
c = [arb(repr_) for repr_ in map(lambda v: arb(float(v)), "0.089383451025642824 -0.17156478980686871 0.16060384545229592 -0.096965896397964213 0.041932728627999356 -0.013568221274101958 0.0032359123543702906 -0.00044821774410918881 -5.6800676937884823e-06".split())]
def pt(z):
    x = z * z / 8 - 1; r = c[8]; d = arb(0)
    for j in range(7, -1, -1): d = d * x + r; r = r * x + c[j]
    return r, d * z / 4
def perr(z):
    K, P, Q, dP, dQ = PQ(z); p = P / (P + Q); r, d = pt(z)
    return p - r, (dP * Q - P * dQ) / (P + Q) ** 2 - d
N = 1 << 15; h = arb(4) / N; top = arb(0); at = 0
for i in range(N):
    m = h * i + h / 2; e = abs(perr(m)[0]); d = abs(perr(arb(m.mid(), (h / 2).upper()))[1])
    b = (e + d * h / 2).upper()
    if b > top: top = b; at = float(m)
print('|p - ptilde| <=', top.str(8), 'near z =', at)
# outer acceptance 1 / (cosh z (P + Q)); its rejected part cosh z (P + Q) - 1
def rej(z):
    K, P, Q, dP, dQ = PQ(z); C = z.cosh(); S = z.sinh()
    return C * (P + Q), S * (P + Q) + C * (dP + dQ)
N = 40000; h = arb(20) / N; top = arb(0)
for i in range(N):
    m = h * i + h / 2; v = rej(m)[0]; d = abs(rej(arb(m.mid(), (h / 2).upper()))[1]); b = (v + d * h / 2).upper()
    if b > top: top = b; at = float(m)
print('cosh z (P + Q) on [0,20] <=', top.str(9), 'near', at, 'so acceptance >=', (1 / top).str(9))
z = arb(20); K, P, Q, *_ = PQ(z); print('past z = 20: cosh z P <=', (z.cosh() * P).str(3), 'and cosh z Q <= 1 + exp(-2z)')
for w in ('0', '4', '9.24', '9.3'):
    K, P, Q, *_ = PQ(arb(w)); print('p(%s) =' % w, (P / (P + Q)).str(9), ' 2^-33 =', (arb(1) / 2**33).str(5))
lam = arb('1.8042472')
A = lambda z: (2 * pi).sqrt() / 4 * lam * (lam * arb(5) / 4 - lam * lam / 2).exp() * PQ(z)[2]
e = arb(25) / 16
print('A(0) =', A(arb(0)).str(8), 'A(25/16) =', A(e).str(8), 'tries', (1 / A(e)).str(8), 'IG lands', (e.exp() * PQ(e)[2] / 2).str(8), 'tries', (2 / (e.exp() * PQ(e)[2])).str(6), 'Q(25/16)/Q(0) =', (PQ(e)[2] / PQ(arb(0))[2]).str(6))
print('lambda* =', ((arb(5) / 4 + (arb(25) / 16 + 4).sqrt()) / 2).str(12))
print('r1 left', (3 * (-4 / t).exp()).str(8), 'right', (3 * (-pi * pi * t).exp()).str(8), 'd ratios', (5 * (-8 / t).exp()).str(4), (5 * (-2 * pi * pi * t).exp()).str(4))
