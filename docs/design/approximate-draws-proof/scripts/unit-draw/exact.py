"""Exact functions of J*(1, z) and PG(1, psi) = J*(1, |psi| / 2) / 4 in ball arithmetic (Arb), used by the other
scripts: density, distribution function, quantiles, the proposal's masses."""
from flint import arb, ctx
ctx.prec = 200
PI = arb.pi()
T = arb(0.64)          # the double the code holds
NT = 14                # terms: the first left out is below 1e-150 wherever a form is used

def coef(n, x, left):
    h = arb(2 * n + 1) / 2
    if left:
        return PI * h * (2 / (PI * x)).sqrt() ** 3 * (-2 * h * h / x).exp()
    return PI * h * (-h * h * PI * PI * x / 2).exp()

def f0(x, left=None):
    """density of J*(1)"""
    x = arb(x)
    if left is None: left = bool(x <= T)
    s = arb(0)
    for n in range(NT if left or x > 0.3 else 40):
        s += (-1) ** n * coef(n, x, left)
    return s

def f(x, z):
    x, z = arb(x), arb(z)
    return z.cosh() * (-x * z * z / 2).exp() * f0(x)

def cdf(x, z):
    """distribution function of J*(1, z): term by term, from first-passage integrals left of T, exponentials right"""
    x, z = arb(x), arb(z)
    s = arb(0)
    if x <= T:
        r = (2 * x).sqrt()
        for n in range(NT):
            c = 2 * n + 1
            s += (-1) ** n * ((-c * z).exp() * ((c - z * x) / r).erfc() + (c * z).exp() * ((c + z * x) / r).erfc())
        return z.cosh() * s
    for n in range(NT):
        h = arb(2 * n + 1) / 2
        k = h * h * PI * PI / 2 + z * z / 2
        s += (-1) ** n * PI * h / k * (-k * x).exp()
    return 1 - z.cosh() * s

def quantile(p, z):
    lo, hi = 1e-6, 60.0
    for _ in range(80):
        m = 0.5 * (lo + hi)
        if cdf(m, z) < p: lo = m
        else: hi = m
    return 0.5 * (lo + hi)

def Phi(x): return (-x / arb(2).sqrt()).erfc() / 2

def masses(z):
    """(tail, head): integrals of a_0(x) exp(-z^2 x / 2) past T and up to T, in closed form"""
    z = arb(z)
    k = PI * PI / 8 + z * z / 2
    s = T.sqrt()
    tail = PI / (2 * k) * (-k * T).exp()
    head = 2 * ((-z).exp() * Phi((T * z - 1) / s) + z.exp() * Phi(-(T * z + 1) / s))
    return tail, head
