"""Exact integer charge and cube integrals for C=(2,2,2), at t=1.71."""

from fractions import Fraction as Q
from math import ceil, prod
from tempfile import TemporaryDirectory
import subprocess
from faces import HERE, EV, need, test
from cube_trace import build, integrate, patterns, upper_root
from phase import enclose
from ring_exact import exp_up

TIME = 171000


def anchor():
    test()
    t = Q(TIME, 100000)
    need(0 < t and t * t <= 3, "angle range")
    with TemporaryDirectory() as tmp:
        ring = build(tmp, "ring_fixed")
        cube = build(tmp, "cube_nodes")
        raw = subprocess.check_output([ring, str(TIME), str(TIME), "--two"], text=True)
        data = enclose(raw, (HERE / "kernel.txt").read_text(), Q(1, 2), 1)
        bds = integrate(cube, data, t)
    r = upper_root(bds[0], 24)
    d = upper_root(bds[-1], 24)
    for (p, h), w in zip(patterns(), bds, strict=True):
        k = 2 * p + h
        need(0 < w <= r ** (24 - 4 * k) * d ** (4 * k), "mixture")
    even = [upper_root(r**4 + Q(18 - j, 36) * d**4, 4) for j in EV]
    ratio = upper_root(Q(2, 3), 16)
    costs = {}
    for row in (HERE / "profiles.txt").read_text().splitlines():
        *e, a, n = map(int, row.split())
        m = 24 - sum(e)
        w = prod(x**y for x, y in zip(even, e, strict=True))
        costs[m] = costs.get(m, 0) + n * d**m * ratio**a * w
    print("root bounds x1e12", int(r * 10**12), int(d * 10**12))
    print(
        "area ceil x1e8 shifted",
        [(m, ceil(10**8 * w * exp_up(-2 * t))) for m, w in sorted(costs.items())],
    )
    total = sum(costs.values()) * exp_up(-2 * t)
    print("shifted trace ceil x1e8", ceil(10**8 * total))
    need(total < Q("71.56"), "C anchor")
    return total


if __name__ == "__main__":
    anchor()
