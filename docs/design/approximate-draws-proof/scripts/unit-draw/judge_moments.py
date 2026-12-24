"""Moments of PG(1, psi) for judge.py and sums.py."""
def moments(psi):
    """variance and 4th central moment of PG(1, psi), from its cumulants as an infinite sum of exponentials"""
    from math import pi, factorial
    k2 = k4 = 0.0
    for k in range(200000, 0, -1):
        d = 2 * pi * pi * (k - 0.5) ** 2 + psi * psi / 2
        k2 += d ** -2; k4 += 6 * d ** -4
    k2 += 1 / (4 * pi ** 4 * 3 * 200000 ** 3)
    return k2, k4 + 3 * k2 * k2
