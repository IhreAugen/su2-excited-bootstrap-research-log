"""First-step magnetic split with outward rational enclosures. Later steps use the half shift."""

from pathlib import Path
from fractions import Fraction as Q
from functools import cache
import sys
import json

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent / "shear"))
from rational import demand, exponential, SCALE, log_bounds, exp_up, root_lo, power, refine, verify  # noqa: E402

# Multiplicities in magnetic parity (+,-) and time parity (+,-).
MULT = (1, 2, 2, 4)


def vertices(m, lo, hi, delta):
    demand(0 < delta < lo <= hi < m - delta, ("simple polygon", lo, hi, m, delta))
    for odd in (lo, hi):
        even = m - odd
        for a, b in ((delta, 0), (0, delta), (even, 0), (0, odd), (even, odd)):
            yield (even - a, (odd - b) / 2, Q(a, 2), Q(b, 4))


def moment(v, k, side):
    return sum(n * power(x, k)[side] for n, x in zip(MULT, v, strict=True))


def split(cost, H, p, q, w):
    demand(p == Q(3, 2) and q == Q(4, 3) and cost > 0 and H >= 0 and w > 0, "first step")
    delta = cost / (8 * p)

    def region(z):
        v = log_bounds(1 + z)[1]
        m = exp_up((cost + v) / p) - 1
        e = exp_up((2 * H + v) / p)
        return m, list(
            vertices(m, max(Q(), (1 + m - e) / 2), min(m, (m + 1 - root_lo(2 - e * e)) / 2), delta)
        )

    z = Q(exponential(p * w)[1], SCALE)
    for _ in range(8):
        _, v = region(z)
        z = min(z, max(moment(row, p, 1) for row in v))
    m, v = region(z)
    a = power(m, p)[1]
    demand(p - 1 - a > (p * q - 1) * (1 + a) ** 2 * power(m, p * (q - 1))[1], "curvature")
    return max(
        q * log_bounds(1 + moment(row, p, 1))[1] - log_bounds(1 + moment(row, p * q, 0))[0] for row in v
    )


@cache
def paths():
    data = json.loads((ROOT / "paths.json").read_text())
    val = {Q(row["budget"]): row for row in data}
    demand(len(val) == len(data), "unique budgets")
    return val


@cache
def one(s):
    row = paths()[s]
    demand(
        row["sides"][:2] == [3, 4] and min(Q(t) for _, t, j, *_ in row["space"] if j == -1) >= 2,
        "anchor",
    )
    demand(all(j == -1 and b == 0 for k, t, j, b, *_ in row["space"] if k == 1), "magnetic setup")
    n, num, steps, h, w = verify(row, refine=refine, first=split)
    x, g, t = map(Q, [row["start"], row["gap"], row["tail"]])
    demand(g * t >= 19 and g * t / (4 * h) >= Q(1, 300) and h <= 4299, "local")
    return x, g, n, num, steps, h, w


if __name__ == "__main__":
    print("budget start speed steps heat space doubling tail_ceil_x1e30")
    for s in paths():
        print(s, *one(s), flush=True)
