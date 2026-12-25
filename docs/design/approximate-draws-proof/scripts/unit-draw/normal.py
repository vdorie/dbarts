"""The numbers the note takes from the tables of the standard normal's ziggurat, src/external/normalZiggurat.h: how
well its layers have one area, how often a try is settled at once, by the density and in the tail, and how far rounding
moves the decisions. Then the same of the strips of a normal past a bound, src/external/normalStrips.h. Usage: python3 normal.py > normal.out"""
import re, pathlib
from flint import arb, ctx
ctx.prec = 200
U = 2.0 ** -53
root = pathlib.Path(__file__).resolve().parents[5]
text = (root / "src/external/normalZiggurat.h").read_text()
number = r"-?0x[0-9a-f.]+p[+-]\d+"
start = float.fromhex(re.search(rf"zigguratTailStart = ({number})", text).group(1))
layers = [(float.fromhex(a), int(b)) for a, b in re.findall(rf"\{{({number}), INT64_C\((\d+)\)\}}", text)]
heights = [float.fromhex(h) for h in re.findall(number, text[text.index("zigguratHeights["):])]
assert len(layers) == len(heights) == 256
f = lambda x: (-x * x / 2).exp()
top = lambda x: float(abs(x).abs_upper())
tail = (arb.pi() / 2).sqrt() * (arb(start) / arb(2).sqrt()).erfc()
A = start * f(arb(start)) + tail                                 # layer 0: its rectangle and the tail
width = [arb(s) * 2 ** 53 for s, _ in layers]                    # exact: a double times a power of 2
print("tail starts at", start, " one layer's area", float(A.mid()))
print("largest relative difference of a layer's area from it:",
      max([top(width[0] * heights[255] / A - 1)] + [top(width[i] * (arb(heights[i - 1]) - heights[i]) / A - 1) for i in range(1, 256)]))
print("largest relative difference of a height from the density at its layer's edge:",
      max([top(heights[i] / f(width[i]) - 1) for i in range(1, 256)] + [top(heights[0] / arb(1) - 1), top(width[255] / start - 1)]))
near = [arb(start)] + [arb(0)] + width[1:255]                    # where a point stops being settled at once
print("largest |numInside - 2^53 near / width|, in places:", max(top(layers[i][1] - near[i] / width[i] * 2 ** 53) for i in range(256)))
once = sum(k for _, k in layers) / 2 ** 53 / 256
inTail = (1 - layers[0][1] / 2 ** 53) / 256
under = float(((arb.pi() / 2).sqrt() / (256 * A)).mid())
print("a try is settled at once with chance", once, " in the tail", inTail, " by the density", 1 - once - inTail, " accepted", under)
# the comparison bottom + V (top - bottom) < f(x): x is within 3.1 u w of its exact value, so its f within
# (4.2 w^2 + 8.1) u of itself, exp's own 8 u included; the heights and the left side within 6 u of the top
move = max((4.2 * float(width[i].mid()) ** 2 + 8.1 + 6) * heights[i - 1] / (heights[i - 1] - heights[i]) for i in range(1, 256))
grid = 2 ** -52
byDensity, tailTest = 1 - once - inTail, 2 * grid + 40 * U / 2.718281828
print("widest layer", max(float(w.mid()) for w in width), " the threshold moves by at most", move, "u =", move * U)
perTry = 10 / 2 ** 54 + byDensity * (2 * grid + move * U) + inTail * tailTest
print("a try is decided otherwise with chance at most", perTry, " a normal", perTry / under)
print("largest tail distance", (106 * 0.6931471805599453) ** 0.5, " largest normal", start + (106 * 0.6931471805599453) ** 0.5)

# the strips past a bound, src/external/normalStrips.h
text = (root / "src/external/normalStrips.h").read_text()
end = float.fromhex(re.search(rf"normalStripsEnd = ({number})", text).group(1))
strips = [tuple(map(float.fromhex, s)) for s in re.findall(rf"\{{({number}), ({number}), ({number})\}}", text)]
cells = [int(k) for k in re.findall(r"\d+", text[text.index("normalStripOfCell["):].split("{")[1].split("}")[0])]
perUnit = float(re.search(r"normalStripCellsPerUnit = ([0-9.]+)", text).group(1))
first = float(re.search(r"normalStripsStart = ([-0-9.]+)", text).group(1))
past = lambda x: (arb.pi() / 2).sqrt() * (arb(x) / arb(2).sqrt()).erfc()
area = past(end)
edges = [s[0] for s in strips] + [end]
near = [b if b <= 0 else a for a, b in zip(edges, edges[1:])]
far = [a if b <= 0 else b for a, b in zip(edges, edges[1:])]
print(len(strips), "strips from", edges[0], "to", end, " narrowest", min(b - a for a, b in zip(edges, edges[1:])))
print("largest relative difference of a strip's area from that past the last:",
      max(top((arb(b) - a) * f(arb(e)) / area - 1) for a, b, e in zip(edges, edges[1:], near)))
print("of its ratio and of its width over the ratio:", max(top(s[2] / (f(arb(g)) / f(arb(e))) - 1) for s, e, g in zip(strips, near, far)),
      max(top(s[1] * s[2] / (arb(b) - a) - 1) for s, a, b in zip(strips, edges, edges[1:])))
starts = [first + k / perUnit for k in range(len(cells) + 1)]
assert all(edges[j] <= a and b <= edges[min(j + 2, len(strips))] or b >= end for j, a, b in zip(cells, starts, starts[1:]))
assert edges[cells[-1]] <= starts[-2] < end <= starts[-1]
# at a fixed first strip the chance falls as the bound rises, so a cell's least is at its upper end
least = min(float((past(min(b, end)) / (area * (len(strips) + 1 - j))).abs_lower()) for j, b in zip(cells, starts[1:]))
print("a try is accepted with chance at least", least, " a normal is past the start with chance", float((past(first) / past(-40)).mid()))
