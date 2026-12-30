"""Check the panel incidence and compare with all binary assignments on 16 sites."""

from samples import HERE, Z, checked, UNIT, demand
from replica import sums
from tempfile import TemporaryDirectory
from itertools import product
from math import prod
from fractions import Fraction as F
from collections import Counter
import subprocess
import os
import shlex
import sys

sys.path.insert(0, str(Z / "colours"))
from orbit import symmetries
from forests import vertices

PANEL = [0, 3, 8, 11, 20, 23, 27, 30, 34, 41, 43, 46]
SIDES = {(0, 2), (3, 5), (2, 5), (0, 6), (3, 6), (6, 7), (1, 7), (4, 7)}
CAPS = [(0, 3, 4, 1), (1, 4, 5, 2)]


def panel():
    vs = []
    for j in range(54):
        a, b = sorted({0, 1, 2} - {j % 3})
        v, w, x, y = vertices((j // 3, a, b))
        vs.append((v, w, y, x))
    incidence = Counter(x for f in PANEL for x in vs[f])
    demand(
        incidence == Counter({i: 3 for i in range(18) if i % 9 != 8}), "vertex degree"
    )
    found = set()
    for i in PANEL:
        s = vs[i]
        if i % 3:
            v, w, y, x = s
            demand(abs(w - v) == abs(x - y) == 9 and v // 9 == x // 9, "side")
            found.add(tuple(sorted((v % 9, x % 9))))
    demand(
        found == SIDES
        and [vs[i] for i in PANEL if i % 3 == 0]
        == [tuple(x + 9 * t for x in h) for t in (0, 1) for h in CAPS],
        "match",
    )
    fc = Counter()
    vc = Counter()
    for m in symmetries():
        ids = [m[i].bit_length() - 1 for i in PANEL]
        nodes = {x for i in ids for x in vs[i]}
        demand(len(nodes) == 16 and len(set(ids)) == 12, "copy")
        fc.update(ids)
        vc.update(nodes)
    demand(
        len(fc) == 54
        and set(fc.values()) == {64}
        and len(vc) == 18
        and set(vc.values()) == {256},
        "cover",
    )
    print("288 panels with 64 occurrences per face and 256 per vertex")


def test():
    # An anisotropic test with only the needed symmetries. Indices are in cyclic order.
    def s(a, b, c, d):
        return 13 + 3 * (a == b) + 3 * (c == d) + 2 * (b == c) + 2 * (d == a)

    def y(a, b, c, d):
        return 7 + 5 * ((a + b + c + d) % 2 == 0) + 3 * (a == d) + 3 * (b == c)

    v = w = 0
    for u in product(range(2), repeat=16):
        z = prod(s(u[a], u[a + 8], u[b + 8], u[b]) for a, b in SIDES)

        def cap(i, k, swap=False):
            a, b, c, d = [u[other + 8 * k] for other in CAPS[i]]
            return y(a, b, d, c) if swap else y(a, b, c, d)

        z *= cap(0, 0) * cap(0, 1)
        v += z * cap(1, 0) * cap(1, 1)
        w += z * cap(1, 0, True) * cap(1, 1, True)
    target = F(v, 2**16 * 16**12)
    demand(v != w, "orientation-sensitive")

    def table(f):
        return [[f(i // 2, i % 2, j % 2, j // 2) for j in range(4)] for i in range(4)]

    demand(sums([64] * 4, table(s), table(y), N=2, GRID=16) == target, "exact control")
    with TemporaryDirectory() as tmp:
        exe = os.path.join(tmp, "rows")
        subprocess.run(
            [
                *shlex.split(os.environ.get("CXX", "c++")),
                "-std=c++17",
                "-O3",
                HERE / "pairs.cpp",
                "-o",
                exe,
            ],
            check=True,
        )
        data = {
            k: [t * (UNIT // 16) for r in table(f) for t in r]
            for k, f in (("A", s), ("B", y))
        }
        z = checked(exe, [UNIT // 2] * 2, data, "AB")
        demand(target <= z < target + F(1, 100000), "rounded control")
    print("binary exact", target, "swapped", F(w, 2**16 * 16**12))


if __name__ == "__main__":
    panel()
    test()
