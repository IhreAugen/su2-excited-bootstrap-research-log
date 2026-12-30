"""Insert the neutral compression and the constant-reinserted ranks.
The two independent S29 caches must be empty when the inputs are installed.
"""

from fractions import Fraction as F
from math import ceil
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "rotors"))
import magnet as h
import paircheck as c


def install():
    c.need(h.numbers.cache_info().currsize == c.inputdata.cache_info().currsize == 0)
    cut, mid, end = h.TABLE[0]
    c.need([cut[0], mid[0], end[0]] == [0, 42, 54] and 2 > end[1] > mid[1])
    h.TABLE[0][:] = [(0, F("1.26862"))] + [(n - 1, v) for n, v in (mid, end)]
    c.need(c.LEVELS[0][1:] == [(42, F("1.47031")), (54, F("1.47427"))])
    c.LEVELS[0][:] = [
        (0, F(126862, 100000)),
        (41, F(147031, 100000)),
        (53, F(147427, 100000)),
    ]
    print("neutral counts x100000", [(n, int(10**5 * x)) for n, x in h.TABLE[0]])


def verify(anchors, pressures):
    h.BEG = tuple(map(F, anchors))
    for u in sorted(set(map(F, ("5", "5.5", "6", *anchors)))):
        for j in range(3):
            a = [ceil(10**12 * h.direct(u, j, p)) for p in range(2)]
            b = [
                int((10**12 * c.direct(u, j, p)).ceil().unique_fmpz()) for p in range(2)
            ]
            c.need(a == b, u, j, a, b)
            print("direct x1e12", u, j, *a, flush=True)
    for p, u in enumerate(h.BEG):
        k = h.mesh(p)
        for n in sorted({k - 1, k, k // 1000 * 1000, ceil(F(k, 1000)) * 1000}):
            t = F(n, 1000)
            vals = [c.propagate(t, u, j, p) for j in range(3)]
            c.need(
                all(x < c.B(h.TARGET[p]) for x in vals)
                if n >= k
                else any(x > c.B(h.TARGET[p]) for x in vals)
            )
            for j, v in enumerate(vals):
                c.need(abs(v - c.B(h.later(u, t, j, p))) < c.B(F(1, 10**13)))
            print(
                "dual x1e12",
                p,
                n,
                *[int((v * 10**12).ceil().unique_fmpz()) for v in vals],
                flush=True,
            )
    for j, u in enumerate(map(F, pressures)):
        m = F("4.47") + h.SHIFT[j]
        q = (1 + c.direct(u, j, 1)).log() / c.B(u) + c.B(m)
        n = int((q * 10**9).ceil().unique_fmpz())
        x = h.direct(u, j, 1) + 1
        c.need(
            h.expo((F(n - 1, 10**9) - m) * u, True)
            < x
            < h.expo((F(n, 10**9) - m) * u, False)
        )
        print("A pressure cap x1e9", j, u, n, flush=True)


if __name__ == "__main__":
    install()
    verify(("7.547", "7.281"), ("9.46", "9.70", "9.98"))
