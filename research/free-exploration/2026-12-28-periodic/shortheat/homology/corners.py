"""Global magnetic Fourier bounds for the eight initial time traces.
The continuous convex envelope precedes all rounding. No negative corner
is interpreted as a physical trace.
"""

from fractions import Fraction as F
from functools import cache
from pathlib import Path
from itertools import product
from math import ceil
from runpy import run_path

HERE = Path(__file__).resolve().parent
Z = HERE.parent
thermal = run_path(str(Z / "hinge" / "thermal.py"))
h, c = thermal["h"], thermal["c"]
A, B, C, D = map(int, (HERE / "classes.txt").read_text().splitlines()[-1].split()[2:])
SCALE = 10**9
top = h.CAP * SCALE
c.need(top.denominator == 1 and top == c.CAP * SCALE)
H0 = int(top)
old_cube = h.cube
old_hull = h.hull
alt_linear = c.linear
alt_hull = c.hull


def vertices():
    for a, b, d in product((B, -B), (C, -C), (D, -D)):
        v = (A + 3 * a + 3 * b + d, A + a - b - d, A - a - b + d, A - 3 * a + 3 * b - d)
        yield tuple(H0 - x for x in v)


def orbit_vertices():
    # Different order of the three signs, direct sum over all homology classes.
    costs = []
    for word in range(8):
        vals = []
        for m in (0, 1, 3, 7):
            value = 0
            for i in range(8):
                k = i.bit_count()
                sign = -1 if k and word >> (3 - k) & 1 else 1
                value += sign * c.filt(i, m) * [A, B, C, D][k]
            vals.append(H0 - value)
        costs.append(tuple(vals))
    return costs


V = list(vertices())
U = orbit_vertices()
c.need(sorted(V) == sorted(U) and min(map(min, V)) >= 0)


def extend(fn):
    def evaluate(rows):
        rows[max(rows)] = max(rows.values())
        return fn(rows)

    return evaluate


@cache
def cost(u, m, weights):
    early = h.numbers(u)[1]
    q = max(w * early[s.bit_count()][0] for s, w in enumerate(weights))
    a = old_cube(u, m, weights)
    return tuple(a - q * delta[m.bit_count()] // (48 * SCALE) for delta in V)


@cache
def atom(u, m, row):
    # Evaluate the independent linear expression at CAP, then shift by
    # the exact chosen coefficient. The price never varies with the corner.
    _, _, prices, _, _ = c.inputdata(u, m)
    unit = max(w * t for w, t in zip(row, prices, strict=True))
    a = alt_linear(u, m, row)
    return tuple(a - (unit * diff[m.bit_count()]) // (48 * SCALE) for diff in U)


def first(u, m, key):
    return cost(u, m, key)[slot]


def second(u, m, key):
    return atom(u, m, key)[other]


@cache
def primal(u, p):
    global slot
    rows = []
    for slot in range(8):
        h.grouped.cache_clear()
        h.block.cache_clear()
        rows.append(
            tuple(h.complete(u, a, b, p) for a, b in product(range(2), repeat=2))
        )
    return tuple(max(row[j] for row in rows) for j in range(4))


@cache
def alternate(u, p):
    global other
    out = {}
    for other in range(8):
        c.directsum.cache_clear()
        c.lifted.cache_clear()
        for a, b in product(range(2), repeat=2):
            value = c.lifted(u, a, b, p, 7, 5)
            out[a, b] = max(out.get((a, b), 0), value)
    return out


@cache
def direct(u, j, p):
    z = min(x for k, x in enumerate(primal(u, p)) if k.bit_count() == j)
    return F(ceil((z * h.expo((F(".03") - h.SHIFT[j]) * u, True) - 1) * h.GRID), h.GRID)


@cache
def arb(u, j, p):
    v = min(z for (a, b), z in alternate(u, p).items() if a + b == j)
    return (
        c.B(F(v, c.UNIT * (1 + p))) * ((c.B(".03") - c.B(c.SHIFT[j])) * c.B(u)).exp()
        - 1
    )


def install(spectra=None):
    if spectra is None:
        spectra = thermal["install"]
    spectra()
    # This program runs once, in a private process. Preserve structures for
    # both original character calculations but replace their trace inputs and
    # extend the concave majorant horizontally. Maximize over a *common*
    # corner only after both stretches; minimize over orientations last.
    h.hull, c.hull = extend(old_hull), extend(alt_hull)
    h.cube, c.linear = first, second
    h.direct, c.direct = direct, arb


if __name__ == "__main__":
    install()
    print("relative to 71.56, savings x1e9")
    for row in V:
        print(*row)
    thermal["verify"](("7.143", "6.822"), ("9.06", "9.26", "9.52"))
