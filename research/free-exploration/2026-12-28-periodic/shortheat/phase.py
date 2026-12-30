"""Continuum trace with averaging over the stabilisers of all vertex twists."""

from math import ceil
import subprocess
from tempfile import TemporaryDirectory
from fractions import Fraction as Q
from ring_exact import demand, dual, SCALE_RING, HERE, exp_up
from cube_trace import build, integrate, value, thermal, later
from forests import gains

POINTS = [
    (0, 161500, 161500, 7170),
    (5, 193500, 175110, 619),
    (6, 197000, 172820, 410),
    (10, 212500, 165250, 142),
    (14, 231000, 160860, 106),
]


def enclose(raw, table, beta, gamma):
    data = {}
    width = 0
    for line, ref in zip(raw.splitlines(), table.splitlines(), strict=True):
        a, b, c, d, n, *h = map(int, line.split())
        i, j, k, ell, r, *g = map(int, ref.split())
        demand([a, b, c, d, n] == [i, j, k, ell, r], "label")
        lo, hi = h[:3], h[3:]
        demand(len(lo) == len(hi) == len(g) == 3, "columns")
        for x, y, z in zip(lo, hi, g, strict=True):
            demand(
                0 <= x * 10**17 <= (z - 1) * SCALE_RING < z * SCALE_RING <= y * 10**17,
                ("charge", ref),
            )
            width = max(width, y - x)
        A, B, two = hi
        data[a, b, c, d] = (ceil((1 - beta) * A + beta * two), ceil(gamma * B))
    demand(len(data) == 1162, "charges")
    print("coefficients", len(data) * 3, "width / 2^55", width)
    return data


def main():
    count = dual()
    beta, gamma = gains()
    with TemporaryDirectory() as tmp:
        ring = build(tmp, "ring_fixed")
        cube = build(tmp, "cube_nodes")
        for u, x, y, cap in POINTS:
            print("target", u, x, y, flush=True)
            raw = subprocess.check_output([ring, str(x), str(y), "--two"], text=True)
            ref = (HERE / "axial" / f"{u}.txt").read_text()
            data = enclose(raw, ref, beta, gamma)
            t, z = Q(x, 100000), Q(y, 100000)
            bounds = integrate(cube, data, t)
            w = value(bounds, count, u, t, z, cap, Q("1.615"))
            if not u:
                demand(w * exp_up(-Q("8.878")) < 1, "log")
    thermal(
        7170,
        [
            ("5", "6.03", 48, 42, 43),
            ("5.25", "5.61", 26, 40, 43),
            ("5.5", "5.25", 15, 40, 40),
            ("5.75", "4.94", 10, 39, 40),
            ("5.85", "4.82", 8, 37, 40),
            ("6", "4.66", 6, 37, 39),
        ],
        Q("1.615"),
    )
    later(10, 142, [91, 95])
    print("PASS axial estimates and thresholds")


if __name__ == "__main__":
    main()
