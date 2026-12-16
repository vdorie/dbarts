# Independent check of Prop 2.2 (non-lean second-order form, its branch) and Prop 3.1 (second-order lean form).
# D is computed three ways: (i) the proposed series form, (ii) the direct form lambda(w) - lambda(w0),
# (iii) the integral of d/dW log cosh sqrt W = sum_j 1/(c'_j + W) along the contour (branch-free by construction).
from mpmath import mp, mpf, mpc, pi, sqrt, log, log1p, exp, expm1, tanh, tan, cos, quad, nsum, inf, zeta, binomial
mp.dps = 40
vmax = mpf(int("191ff", 16)) / 2 ** 16


def cp(j):
    return pi ** 2 * (j - mpf(1) / 2) ** 2


def T1W(W):
    # sum_j 1/(c'_j + W), meromorphic; closed form tanh(sqrt W)/(2 sqrt W), even in sqrt W
    s = sqrt(W)
    if abs(s) < mpf("1e-10"):
        return mpf(1) / 2 - W / 6
    return tanh(s) / (2 * s)


def lam(w):
    return w - log(2) + log1p(exp(-2 * w))


def D_direct(W0, Delta):
    w = sqrt(W0 + Delta)
    w0 = sqrt(mpc(W0))
    if W0 < 0:
        l0 = log(cos(sqrt(-W0)))
    else:
        l0 = lam(w0)
    return lam(w) - l0


def D_integral(W0, rho, y):
    f = lambda s: T1W(W0 + (-s ** 2 + 2j * rho * s)) * (-2 * s + 2j * rho)
    return quad(f, [0, y / 4, y / 2, 3 * y / 4, y])


def Sn_direct(W0, n):
    return nsum(lambda j: (cp(j) + W0) ** (-n), [2, inf])


def D_series(W0, Delta, N=60):
    a1 = pi ** 2 / 4 + W0
    a2 = cp(2) + W0
    assert abs(Delta) < a2
    T1 = T1W(mpf(W0))
    z1 = Delta / a1
    l1 = log1p(z1) - z1  # principal
    P = sum(Sn_direct(W0, n) / n * (-Delta) ** (n - 2) for n in range(2, N + 1))
    R = l1 - Delta ** 2 * P
    return T1 * Delta + R


worst = 0
cases = 0
for W0 in [-vmax ** 2, mpf(-2.4), mpf(-1), mpf("-0.1"), mpf(0), mpf("1e-9"), mpf("0.3"), mpf("0.99")]:
    rho2 = max(W0, (W0 + pi ** 2 / 4) / 2)
    rho = sqrt(rho2)
    a2 = cp(2) + W0
    for frac in [0.01, 0.1, 0.3, 0.6, 0.9, 1.0, 1.4, 2.0, 4.0]:  # |Delta| = frac * a2/8 (to 4 = a2/2)
        target = frac * a2 / 8
        # solve |Delta(y)| = target: y^4 + 4 rho^2 y^2 = target^2
        Y = -2 * rho2 + sqrt(4 * rho2 ** 2 + target ** 2)
        y = sqrt(Y)
        Delta = mpc(-y ** 2, 2 * rho * y)
        d1 = D_series(W0, Delta)
        d2 = D_direct(W0, Delta)
        d3 = D_integral(W0, rho, y)
        w = sqrt(W0 + Delta)
        err = max(abs(d1 - d3), abs(d2 - d3))
        worst = max(worst, err)
        cases += 1
        print(f"W0={float(W0):+.6f} |D|/(a2/8)={frac:4.2f} y={float(y):.4f} Im w={float(w.imag):.4f} "
              f"|ser-int|={float(abs(d1 - d3)):.2e} |dir-int|={float(abs(d2 - d3)):.2e}")
print("cases", cases, "worst", worst)

# Branch: show a gate-interior node where Im w > pi/2, so the old form's principal log1p needs k != 0
W0 = -vmax ** 2
rho = sqrt(max(W0, (W0 + pi ** 2 / 4) / 2))
a2 = cp(2) + W0
target = a2 / 8
y = sqrt(-2 * rho ** 2 + sqrt(4 * rho ** 4 + target ** 2))
Delta = mpc(-y ** 2, 2 * rho * y)
w = sqrt(W0 + Delta)
w0 = 1j * sqrt(-W0)
delta = Delta / (w + w0)
cf = log1p(expm1(delta) * (1 - exp(-(w + w0))) / (1 + exp(-2 * w0)))
dint = D_integral(W0, rho, y)
print("v cap, |Delta| = a2/8: Im w =", w.imag, " (D_int - cf)/(2 pi i) =", (dint - cf) / (2j * pi))

# Prop 3.1: lean
for w0 in [mpf(1), mpf("1.7"), mpf(5), mpf(40)]:
    W0 = w0 ** 2
    rho = sqrt(max(W0, (W0 + pi ** 2 / 4) / 2))
    sig0 = 1 / (1 + exp(2 * w0))
    x, b = mpf("0.37"), mpf("11.3")
    for y in [mpf("0.01"), mpf("0.3"), mpf(1), mpf(3)]:
        Delta = mpc(-y ** 2, 2 * rho * y)
        w = sqrt(W0 + Delta)
        d = w - w0
        m = expm1(-2 * d)
        g = lambda z: expm1(z) - z
        l = lambda z: log1p(z) - z
        ct = 4 * x * w0 - b * tanh(w0)
        E_new = 2 * x * d ** 2 + ct * d - b * l(sig0 * m) - b * sig0 * g(-2 * d)
        E_int = 2 * x * Delta - b * D_integral(W0, rho, y)
        print(f"lean w0={float(w0)} y={float(y)} |E_new - E_int| = {float(abs(E_new - E_int)):.2e}  |E|={float(abs(E_int)):.3e}")
