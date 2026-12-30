"""Decompose the early trace by the three magnetic winding parities.
The Haar integral and the forest inequalities are the ones in lift/.
"""

from collections import Counter
from fractions import Fraction as F
from math import ceil, prod
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
Z = HERE.parent
sys.path.insert(0, str(Z / "lift"))
from faces import FACES, EV, choose, closed, need, test
from cube_trace import upper_root
from ring_exact import exp_up

GRID = 10**9


def roots():
    (line,) = (
        r
        for r in (Z / "lift" / "integral.txt").read_text().splitlines()
        if r.startswith("root bounds x1e12 ")
    )
    return tuple(F(int(x), 10**12) for x in line.split()[3:])


def records():
    test()
    r, d = roots()
    even = [upper_root(r**4 + F(18 - i, 36) * d**4, 4) for i in EV]
    odd = upper_root(F(2, 3), 16)
    shift = exp_up(-F(342, 100))
    out = Counter()
    counts = Counter()
    for mask in closed():
        (*e, a), _, _ = choose(mask)
        k = mask.bit_count()
        need(sum(e) + k == 24, "area")
        value = shift * d**k * odd**a * prod(x**p for x, p in zip(even, e, strict=True))
        hom = 0
        for bit, (v, i, j) in enumerate(FACES):
            if (mask >> bit) & 1 and not v & ((1 << i) | (1 << j)):
                hom ^= 1 << (3 - i - j)
        out[hom] += value
        counts[hom] += 1
    for h in range(8):
        need(counts[h] == 128, "class")
        print("class", h, counts[h], "ceil x1e9", ceil(out[h] * GRID))
    need(sum(out.values()) < F("71.56"), "raw sum")
    return [
        ceil(max(x for h, x in out.items() if h.bit_count() == p) * GRID)
        for p in range(4)
    ]


if __name__ == "__main__":
    print("by weight", *records())
