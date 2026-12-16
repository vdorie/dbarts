# Independent check of the numeric constants in nonlean.tex.
from mpmath import mp, mpf, pi, tanh, exp, log, sqrt, zeta, e as E
mp.dps = 60
u = mpf(2) ** -53
vmax = mpf(int("191ff", 16)) / 2 ** 16  # 0x1.91ffp+0
print("vmax", vmax, "pi/2", pi / 2, "pi/2 - vmax", pi / 2 - vmax, "> 2^-11?", pi / 2 - vmax > mpf(2) ** -11)
a1min = pi ** 2 / 4 - vmax ** 2
print("a1min", a1min, ">= 1.5676e-3?", a1min >= mpf("1.5676e-3"), "1/a1min", 1 / a1min)
c2 = 9 * pi ** 2 / 4
print("c'_2", c2, "a2min", c2 - vmax ** 2, "qmax", vmax ** 2 / c2, "a2min/8", (c2 - vmax ** 2) / 8)
T1_1 = tanh(1) / 2
print("T1(1)", T1_1, "1/T1(1)", 1 / T1_1)
Q1 = mpf(1) / 2 - 4 / pi ** 2
print("Q1", Q1)
qmax = vmax ** 2 / c2
print("Horner const 6.02 Q1/(1-q)^2", 6.02 * Q1 / (1 - qmax) ** 2)
print("trunc Q1 2^-105 / (1-q) in u^2", Q1 * 2 / (1 - qmax), " with 8/7:", Q1 * 2 * 8 / 7)
# eps_a
epsa = (mpf(2) ** -105 / a1min + 2 * u ** 2) / u ** 2
print("eps_a / u^2", epsa)
# B_S
print("1.21 check: 1 + 2/pi^2 =", 1 + 2 / pi ** 2)
print("1301 check:", 1294 + 1.21 * 2.63 + 3.01)
print("1305 u^2 in log2:", log(1305 * u ** 2, 2))
sig1 = 1 / (1 + exp(2))
print("sigma0(1)", sig1, "2 sigma0(1)", 2 * sig1)
print("ct total", 2 + 68.1 * 0.2385 + 3.02, "22 u^2 log2", log(22 * u ** 2, 2))
print("e^-650 log2", -650 / log(2))
m = mpf(1) / 2
print("(e^m-1-m)/m^2 at 1/2", (exp(m) - 1 - m) / m ** 2, "sqrt e", sqrt(E))
print("step 1.77:", 0.5 + sqrt(5) * 0.5 * 0.596 + 0.596, " final 2 sqrt5 0.596:", 2 * sqrt(5) * 0.596)
# M1 table bound
print("pi^2/4 dd error bound: unit of lo for hi in [2,4) is 2^-105; rounding error <= 2^-106")
# Lemma 2.6: S1 <= 1/pi^2
print("1/pi^2", 1 / pi ** 2)
