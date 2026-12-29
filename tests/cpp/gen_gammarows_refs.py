"""Writes the gammarows suite's reference values:

    python3 -B gen_gammarows_refs.py > gammarows_refs.inc

Needs Python alone. Every value is computed at 200 digits and rounded once. The
mixtures' coefficients are read from src/bartcore/log_gamma_mixture.hpp, so a
new table needs new references.

Next to each value stands its condition: the sum of the sizes of the terms that
make it, each times how the value moves with it, so that arithmetic whose every
step errs by a relative eps errs by a small number of eps times that.
"""
import math
import os
import re
import struct
from decimal import Decimal, getcontext

getcontext().prec = 200
HERE = os.path.dirname(os.path.abspath(__file__))


def as_float(text):
    """the float nearest a literal, as the compiler reads it"""
    return struct.unpack("f", struct.pack("f", float(text)))[0]


def pieces():
    path = os.path.join(HERE, "../../src/bartcore/log_gamma_mixture.hpp")
    with open(path) as file:
        text = file.read()
    found = []
    for parts, body in re.findall(
        r"constexpr LogGammaPiece<(\d+)> \w+\{(.*?)\};", text, re.S
    ):
        numbers = re.findall(r"-?\d+(?:\.\d+)?(?:e[-+]?\d+)?f?", body)
        count = 3 * int(parts)
        values = [Decimal(as_float(v[:-1])) for v in numbers[2:]]
        assert len(values) == 4 * count
        found.append(
            (
                Decimal(float(numbers[0])),
                Decimal(float(numbers[1])),
                [values[d * count : (d + 1) * count] for d in range(4)],
            )
        )
    assert len(found) == 3
    return found


PIECES = pieces()


def log_f(theta, x):
    d = theta * x
    rise = d.exp() - 1
    square = theta * theta
    value = -(rise - d) / square
    return value, abs(value) + (abs(rise) * (1 + abs(d)) + abs(d)) / square


def log_g(a, theta, x):
    scale, shift, c = PIECES[0 if a >= 12 else 1 if a >= 1 else 2]
    s = scale * theta + shift
    # an error of s, from its own terms, moves each cubic by its slope
    slack = abs(scale * theta) + abs(shift)
    count = len(c[0])
    values, sizes = [], []
    for j in range(count):
        values.append(sum(c[d][j] * s**d for d in range(4)))
        sizes.append(
            sum(abs(c[d][j] * s**d) for d in range(4))
            + slack * abs(c[1][j] + 2 * c[2][j] * s + 3 * c[3][j] * s * s)
        )
    parts = count // 3
    total = condition = Decimal(0)
    for k in range(parts):
        nu, tau, w = values[k], values[parts + k], values[2 * parts + k]
        deviate = tau * x - nu
        share = (w - deviate * deviate / 2).exp()
        total += share
        condition += share * (
            sizes[2 * parts + k]
            + deviate * deviate
            + abs(deviate) * (sizes[parts + k] * abs(x) + sizes[k])
        )
    value = total.ln()
    return value, condition / total + abs(value) + 1


def quantile(theta, score):
    """x at about a normal score, by Wilson and Hilferty's cube"""
    ninth = theta * theta / 9
    cube = 1 - ninth + score * math.sqrt(ninth)
    if cube <= 0.05:  # far below at a small shape, where the log is exponential
        return (score - 1) / theta * 0.8
    return 3 * math.log(cube) / theta


def print_mixtures():
    print("const MixtureRef kMixtureRefs[] = {")
    for a in (0.05, 0.065, 0.14, 0.61, 1.0, 1.3, 5.8, 12.0, 55.0, 1.1e3, 1e5, 1e9, 1e15):
        theta = 1 / math.sqrt(a)
        for score in (-7.0, -2.0, -0.4, 0.0, 1.0, 3.0, 6.0):
            x = quantile(theta, score)
            row = (*log_f(Decimal(theta), Decimal(x)), *log_g(a, Decimal(theta), Decimal(x)))
            print(
                "    {%s},"
                % ", ".join(float(v).hex() for v in (theta, x, *row))
            )
    print("};")


def print_poisson():
    print("const PoissonRef kPoissonRefs[] = {")
    half_log_2pi = None
    for mean in (10.0, 13.7, 1e3, 1e8, 1e15):
        spread = math.sqrt(mean)
        for k in sorted(
            {0, 3, 9, 10, 11}
            if mean < 20
            else {math.floor(mean + z * spread) for z in (-6, -1, 0, 0.5, 6)}
        ):
            m = Decimal(mean)
            if k < 2000:
                log_factorial = sum((Decimal(j).ln() for j in range(2, k + 1)), Decimal(0))
            else:
                # Stirling's series to B_40, at k above 2,000 far past 100 digits
                if half_log_2pi is None:
                    half_log_2pi = (2 * PI).ln() / 2
                n = Decimal(k)
                log_factorial = n * n.ln() - n + n.ln() / 2 + half_log_2pi
                for j in range(1, 21):
                    log_factorial += BERNOULLI[2 * j] / (
                        2 * j * (2 * j - 1) * n ** (2 * j - 1)
                    )
            value = k * m.ln() - m - log_factorial
            distance = abs(k - m)
            condition = abs(value) + distance + abs(Decimal(max(k, 1)).ln()) + 1
            if k < 10:
                condition += k * m.ln() + m
            print(
                "    {%s},"
                % ", ".join(float(v).hex() for v in (k, mean, value, condition))
            )
    print("};")


def bernoulli(last):
    b = [Decimal(1)]
    for n in range(1, last + 1):
        b.append(-sum(math.comb(n + 1, k) * b[k] for k in range(n)) / (n + 1))
    return b


def arctan_inverse(n):
    term = total = Decimal(1) / n
    k = 1
    while abs(term) > Decimal(10) ** -202:
        term = -term / (n * n)
        k += 2
        total += term / k
    return total


PI = 4 * (4 * arctan_inverse(5) - arctan_inverse(239))
BERNOULLI = bernoulli(40)

print("// Generated by tests/cpp/gen_gammarows_refs.py; do not edit.")
print("// Regenerate from this folder: python3 -B gen_gammarows_refs.py > gammarows_refs.inc")
print()
print_mixtures()
print()
print_poisson()
