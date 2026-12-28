"""Check spatial stretches, temporal secants, finite-period coverage and entry into doubling."""

from fractions import Fraction as Q
from functools import cache
from math import factorial, prod
from pathlib import Path
import sys
import json

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "ratios"))
from check import SCALE, exponential, softplus, two, demand  # noqa: E402

phi = cache(softplus)


def catalogue(rows):
    out = {}
    for a, t, *args in rows:
        demand(type(a) is int and a >= 1 and Q(t) >= 1, "index")
        key = a, Q(t)
        demand(key not in out, "repeat")
        out[key] = args
    return out


def verify(c, *, refine=None, first=None):
    demand(2 * SCALE < factorial(65) * 16**65 and 9 * SCALE < 4 * 3**217, "Taylor remainders")
    s, g, x = map(Q, [c["budget"], c["gap"], c["start"]])
    demand(min(s, g, x) > 0 and s < phi(x)[0], "start")
    sides = c["sides"]
    demand(
        all(type(a) is int for a in sides)
        and len(sides) >= 3
        and sides[0] == 3
        and sides[-1] == 2 * sides[-2],
        "geometry",
    )
    boxes = [(3, 3, 3)]
    for a, b in zip(sides, sides[1:]):
        demand(b > a, "nesting")
        for _ in range(3):
            old = boxes[-1]
            demand(old[0] == a, "direction")
            boxes.append((*old[1:], b))
    V = list(map(prod, boxes))
    n = len(boxes) - 1
    E = [Q(0)]
    heat = catalogue(c["heat"])
    spatial = catalogue(c["space"])
    seen = set()
    used = set()

    def D(j, k):
        demand(0 <= j <= k < len(E), "energy depends on future")
        return (E[k] - E[j]) * V[k]

    @cache
    def H(k, t):
        demand(0 <= k < len(E) and t >= 1, "heat depends on future")
        if k == 0:
            return phi(x * t)[1]
        seen.add((k, t))
        u, y = map(Q, heat[k, t])
        demand(1 <= u <= t, "heat time")
        base = Q(V[k], V[k - 1]) * H(k - 1, u) + u * D(k - 1, k)
        if u == t:
            demand(not y, "direct")
            return base
        demand(y > 0 and base < phi(y)[0], ("heat", k, u, t))
        return phi(t * y / u)[1]

    @cache
    def K(a, t):
        k = a - 1
        demand(0 <= k < len(E) and t >= 1, "spatial step")
        j, i, w, *extra = spatial[a, t]
        demand(len(extra) <= 1 and (not extra or refine is not None), "refinement")
        used.add((a, t))
        w = Q(w)
        demand(type(j) is int and type(i) is int and -1 <= j <= i <= k and i >= 0 and w > 0, "split")
        h = boxes[k][0]
        if j == -1:
            z = 2
            cost = t * s * V[k] / 27
        else:
            z = boxes[j][0]
            demand(max(boxes[j]) <= h, "rotation")
            cost = Q(V[k], V[j]) * H(j, t) if j < i else Q()
        p, q = Q(h, z), Q(V[a], V[k])
        demand(p > 1 and q > 1, "ratios")
        cost += t * D(max(j, 0), i) * V[k] / V[i]
        cost += sum(K(b, t) * V[k] / V[b] for b in range(i + 1, a))
        demand(cost < two(w, p)[0], ("stretch", a, t, j, i))
        old = two(w * p, q)[1]
        if not extra:
            return old
        u = Q(extra[0])
        demand(1 <= u and 2 * u <= t and p <= 2, "half-period")
        bound = first if a == 1 and first is not None else refine
        return min(old, bound(cost, H(k, u), p, q, w))

    demand(len(c["energy"]) == n, "step count")
    for a, row in enumerate(c["energy"], 1):
        u, t, z, d = map(Q, row)
        demand(1 <= u < t and min(z, d) > 0, "secant data")
        r = t / u
        k = K(a, t)
        demand(r * Q(V[a], V[a - 1]) * H(a - 1, u) + k < two(z, r)[0], ("secant", a))
        demand(k + phi(r * z)[1] < d * t, ("increment", a))
        E.append(E[-1] + d / V[a])
    demand(len(c["cover"]) == len(sides) - 2, "missing interval")
    for j, time in enumerate(c["cover"]):
        t = Q(time)
        k = 3 * j
        last = sides[j + 1] - 1
        h = last**3 * (H(k, t) / V[k] + t * D(k, k + 3) / V[k + 3])
        demand(h < phi(t * g)[0], ("interpolation", last))
    t = Q(c["tail"])
    w = 16 * H(n - 3, t) + 2 * t * D(n - 3, n)
    demand(w < Q(1, 512) and 72 * w * SCALE < exponential(g * t)[0], "tail")
    demand(seen == set(heat) and used == set(spatial), "orphan")
    return n, len(seen), len(used), sides[-2], -(-w * 10**30 // 1)


def paths():
    return json.loads((HERE / "paths.json").read_text())


if __name__ == "__main__":
    print("s g steps heat spatial start_of_doubling S_ceiling_x1e30")
    for row in paths():
        print(row["budget"], row["gap"], *verify(row), flush=True)
