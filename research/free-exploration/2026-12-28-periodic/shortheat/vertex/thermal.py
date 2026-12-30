"""Full signed trace using a global pressure and a removed auxiliary ground.
Integer transfer and Haar computation. No eigensolver.
"""

from fractions import Fraction as Q
from tempfile import TemporaryDirectory
from math import ceil
import subprocess
from pathlib import Path
import sys
import json

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from phase import enclose, gains
from cube_trace import build, upper_root, integrate, patterns
from ring_exact import demand, dual, exp_up
from sector_heat import inputs, shifts, SHIFT

NODES = [
    (50, 204000, 166408, 195),
    (55, 208000, 164566, 155),
    (60, 213000, 163851, 129),
    (70, 222000, 161294, 103),
]


def vacuum(j, t, z):
    _, N, H, W = inputs(8, j)[0]
    y = [(z / t) ** i for i in range(9)]

    def form(M):
        return sum(y[i] * y[k] * M[i, k] for i in range(9) for k in range(9))

    n = form(N)
    demand(n > 0, "norm")
    return (z * form(W) - t * form(H)) / n


def test(bds, counts, u, t, z, cap, cost):
    C = upper_root(bds[0], 24)
    S = upper_root(bds[-1], 24)
    risks = []
    for (p, h), v in zip(patterns(), bds, strict=True):
        k = 2 * p + h
        risks.append(v / (C ** (24 - 4 * k) * S ** (4 * k)))
    demand(min(risks) > 0 and max(risks) <= 1, "mixed")
    F = sum(n * C ** (54 - m) * S**m for m, n in counts.items())
    price = (u - t) * 54 * cost - Q("4.47") * u
    total = exp_up(price) * F
    a = min(vacuum(j, t, z) for j in range(3))
    sub = 1 / exp_up(-price - Q(a * 10**8 // 1, 10**8))
    result = total - sub
    print(
        "u",
        u,
        "log_vac_min floor x1e8",
        a * 10**8 // 1,
        "total ceil x1e6",
        ceil(total * 10**6),
        "removed floor x1e6",
        sub * 10**6 // 1,
        "remaining ceil x1e6",
        ceil(result * 10**6),
        "bound",
        cap,
        flush=True,
    )
    demand(0 < result < cap, "trace")
    print("relative ceil x1e6", *(ceil(exp_up(-d * u) * result * 10**6) for d in SHIFT))


def main(points=NODES, location=HERE, reference=HERE / "1127"):
    case = json.loads((reference / "case.json").read_text())
    cost = Q(case["upper"])
    shifts()
    counts = dual()
    beta, gamma = gains()
    with TemporaryDirectory() as tmp:
        ring = build(tmp, "ring_fixed")
        cube = build(tmp, "cube_nodes")
        for k, x, y, cap in points:
            u, t, z = Q(k, 10), Q(x, 100000), Q(y, 100000)
            demand(0 < z < t < u and (u - z) / (u - t) == Q(case["lambda"]), "slope")
            raw = subprocess.check_output([ring, str(x), str(y), "--two"], text=True)
            table = (location / f"case{k}.txt").read_text()
            data = enclose(raw, table, beta, gamma)
            test(integrate(cube, data, t), counts, u, t, z, cap, cost)
    print("PASS all signed excitation sums")


if __name__ == "__main__":
    main()
