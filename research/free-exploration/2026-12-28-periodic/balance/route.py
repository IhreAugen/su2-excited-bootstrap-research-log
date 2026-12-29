"""A joint half-time and double magnetic seam on the first axis."""

import json
import sys
from functools import partial
from pathlib import Path
from fractions import Fraction as Q

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent / "twist"))
from transport import (  # noqa: E402
    demand,
    SCALE,
    log_bounds,
    root_lo,
    exp_up,
    exponential,
    power,
    moment,
    refine,
    verify,
    vertices,
)  # noqa: E402


def corners(m, e, delta):
    demand(0 <= e <= m and 0 < delta < m, "balanced masses")
    for c in {delta, m, max(delta, e), max(delta, m - e)}:
        for v in {max(Q(), e + c - m), min(e, c)}:
            a = m - c
            u = e - v
            demand(0 <= v <= c and 0 <= u <= a, "vertex")
            row = ((a + u) / 2, (a - u) / 4, (c + v) / 4, (c - v) / 8)
            demand(row[0] + 2 * row[1] + 2 * row[2] + 4 * row[3] == m, "multiplicities")
            yield row


def joint(cost, H, p, q, w, *, gamma, verbose=False, mixed=True):
    demand(p == Q(3, 2) and q == Q(4, 3) and 0 < gamma < 1 and min(cost, w) > 0 and H >= 0, "first")
    penalty = Q(exponential((1 - gamma) * cost / p)[1], SCALE)

    def region(z):
        a = log_bounds(1 + z)[1]
        m = exp_up((cost + a) / p) - 1
        demand(0 < m < 1, "mass range")
        E = exp_up((2 * H + a) / p)
        e = min(m, 1 - root_lo(2 - E**2))
        delta = (1 + m) * (1 - penalty) / 2
        if not mixed:
            lo = max(Q(), (1 + m - E) / 2)
            hi = min(m, (m + 1 - root_lo(2 - E * E)) / 2)
            return m, e, delta, list(vertices(m, lo, hi, delta))
        return m, e, delta, list(corners(m, e, delta))

    z = Q(exponential(p * w)[1], SCALE)
    for _ in range(8):
        _, _, _, v = region(z)
        z = min(z, max(moment(y, p, 1) for y in v))
    m, e, delta, v = region(z)
    a = power(m, p)[1]
    demand(p - 1 - a > (p * q - 1) * (1 + a) ** 2 * power(m, p * (q - 1))[1], "curvature")
    result = max(
        q * log_bounds(1 + moment(y, p, 1))[1] - log_bounds(1 + moment(y, p * q, 0))[0] for y in v
    )
    if verbose:
        print(
            "first m e delta z cost floor_x1e12",
            *[x * 10**12 // 1 for x in (m, e, delta, z, result)],
        )
    return result


def read(path):
    row = json.loads(path.read_bytes())
    demand(
        row["sides"][:2] == [3, 4] and all(Q(t) >= 2 for a, t, j, *_ in row["space"] if j == -1),
        "anchors",
    )
    demand(all((j, i) == (-1, 0) for a, t, j, i, *_ in row["space"] if a == 1), "first predecessor")
    return row


def check_route(path):
    row = read(path)
    gamma, g, t = map(Q, (row["ratio"], row["gap"], row["tail"]))
    n, num, k, h, v = verify(row, refine=refine, first=partial(joint, gamma=gamma, verbose=True))
    demand(g * t >= 19 and g * t / (4 * h) >= Q(1, 300) and h <= 4299, "local limit")
    print(
        "s ratio x g steps heat space last tail_ceil_x1e30",
        row["budget"],
        gamma,
        row["start"],
        g,
        n,
        num,
        k,
        h,
        v,
        flush=True,
    )


if __name__ == "__main__":
    for name in sys.argv[1:]:
        check_route(Path(name))
