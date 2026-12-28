"""Verify coefficients in the local-state estimate and evaluate its advertised spatial rates."""

from fractions import Fraction as Q
from pathlib import Path
import sys
import csv

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "separate"))
from prove import verify, paths, demand  # noqa: E402


def ratios():
    # Volume of final box divided by that of (4 beta,4 h,4 h,4 h).
    total = Q(16 + 1, 8)
    spatial = total * Q(2 * 4 * 4, 4**4)
    temporal = total * Q(2 * 4**3, 4**4)
    u = Q(72, 512)
    one = spatial / (1 - u * spatial) ** 3
    both = 4 * temporal + 6 * one
    demand(one < Q(1, 3) and both < Q(25, 4) and both / (1 - u) < 8, "prefactor")
    a = Q(1, 512)
    q = Q(107, 100) * a
    thermal = Q(256 + 16 + 1, 8) * Q(2 * 8**3, 8**4)
    slab = Q(256 + 16 + 1, 8) * Q(2 * 8**2, 8**4)
    combined = (4 * q + q * q + q**8) * (1 + q) ** 2 + 6 * thermal * a + 24 * a**4
    demand(
        1 + 19 + 19**2 // 2 + 19**3 // 6 > 512 and slab * a / (1 - slab * a) <= q and combined < 56 * a,
        "two bands",
    )
    demand(128 * (1 - u / 16) > 126 and 128 * (1 - a / 16) > 127, "pressure")
    print("two bands spatial temporal joint_ceiling_x1e6", slab, thermal, -(-combined * 10**6 // a))
    print("spatial temporal one-slab two-cubes infinite", spatial, temporal, one, both, both / (1 - u))
    for k in range(1, 9):
        # Boundary and both neighbouring intervals for integer lattice lengths.
        for h in range(3, 40):
            R = h * 2**k
            demand(R >= 3 and 4 * R == 2 * (h * 2 ** (k + 1)), "join")
            for n in (2 * R, 2 * R + 1, 4 * R - 1, 4 * R):
                demand(n - R >= R and n <= 4 * R and n // 4 <= R, "length")


def rates(table=HERE.parent / "kinetic" / "table.csv"):
    book = paths()
    done = set()
    print("R T g t h minimum_period exponent_per_link_floor_x1e9")
    with table.open() as f:
        for row in csv.DictReader(f):
            r, T, s, gap = map(Q, [row[k] for k in ("R", "T", "budget", "gap")])
            (item,) = [c for c in book if Q(c["budget"]) == s]
            if s not in done:
                verify(item)
                done.add(s)
            t, g = Q(item["tail"]), Q(item["gap"])
            h = item["sides"][-2]
            a = g * t / (4 * h)
            demand(g >= gap * T and g * t >= 19 and t >= 1 and a >= Q(1, 600), "target")
            print(r, T, g, t, h, 2 * h, a * 10**9 // 1)


if __name__ == "__main__":
    ratios()
    rates()
