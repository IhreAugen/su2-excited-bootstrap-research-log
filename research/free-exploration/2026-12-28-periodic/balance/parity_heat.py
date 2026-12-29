"""Rank and fourth-moment bounds, separated by electric charge and parity of 4h."""

from functools import cache
from collections import Counter
from pathlib import Path
from math import isqrt
import sys

from caps import D, Q, need, spec, tail, lower, REFERENCE, UPPER, LOWER

sys.path.insert(0, str(D / "tangent"))
from fourth import low, levels, SMALL, LARGE, ORDER, RHO, up, geometry  # noqa: E402

sys.path.insert(0, str(D / "shear"))
from rational import SCALE, exponential, exp_up  # noqa: E402
from forms_check import trial  # noqa: E402


@cache
def census():
    dims = Counter()
    for raw in (D / "filters" / "census.txt").read_text().splitlines():
        s, q, _degree, n, m = map(int, raw.split())
        need(
            s in (0, 1, 2, 3, 6, 7) and q % 2 == int(s in (2, 3)) and q <= 36 and m >= n > 0,
            "sector",
        )
        dims[s, q] += m
    need(all(sum(dims[s, q] for s in range(8)) == low()[q] for q in range(1, 37)), "free prefix")
    need(dims[0, 12] == 90 and dims[1, 6] == 9, "exceptional ranks")
    return dims


@cache
def terms(path):
    R, left, *_, b = spec(path)
    head = []
    first = lower(R, "gap")
    for (s, q), n in census().items():
        if q > 26:
            continue
        neg = bool(s & 1)
        if (s, q) == (0, 12):
            head.extend(
                (b["0." + i], Q(m), Q(), False) for i, m in (("6", 18), ("7", 18), ("3", 54))
            )
            continue
        if q == 6:
            need(s == 1, "short winding")
            value = first
        elif q > 18:
            value = b["7.0"] if s == 7 else b[str(8 + q % 2) + ".18"]
        elif s in (0, 1, 2) and q > 12:
            value = b[str(s) + ".12"]
        elif s in (2, 3, 6):
            value = b[str(s) + ".0"]
        else:
            need(s == 1 and q == 12, "rank")
            value = b["1.6"]
        head.append((value, Q(n), Q(), neg))
    need(sum(n for _, n, _, _ in head) == sum(low()[j] for j in range(1, 27)), "head")
    for q in range(27, 61):
        h = Q(q, 4)
        s = tail(R, q)
        z = max(s, b[str(8 + q % 2) + ".26"])
        d = h + LOWER * left**2 - z
        need(s > 0 and d >= 5 and 2 * LOWER * R * REFERENCE < h + 54 * UPPER, "floor data")
        j = q // 3
        V = Q(54 + j, 4)
        M = 4 * q * R**2 + R**4 * (V * V + 4 * V + 2 * V * Q(56 + j, 4))
        n = low()[q] * (M / (d * (d + 3)) ** 2 + SMALL)
        head.append((z, n * (LARGE if s >= z else 1), n * Q(2, 3) * (z - s), False))
    pairs, coeff, m, k = levels(R)
    head.extend((x, n * LARGE, Q(), False) for n, x in pairs[-2:])
    return head, coeff, m, k


@cache
def heat(path, t):
    rows, cs, m, k = terms(path)
    z = up(t * k)
    need(t >= 8 and 0 < z <= RHO, "tail parameter")
    high = Q(2) / RHO**ORDER
    for c in reversed(cs):
        high = c + Q(-(-SCALE * high * z // 1), SCALE)
    plus = high * LARGE * up(m * t)
    odd = Q()
    for v, a, b, excluded in rows:
        if not a:
            continue
        h = (a + b * t) * up(v * t)
        if excluded:
            odd += h
        else:
            plus += h
    return plus + odd, plus


def raised(x):
    need(x >= 0, "mass")
    return x * Q(isqrt(x * SCALE**2 // 1) + 1, SCALE)


def times(path, T, u, s, x, gamma):
    p = Q(3, 2)
    e = tuple(Q(c, 10**9) for c in trial(path)["delta_1e9"])
    need(0 < e[2] < e[1] < e[0] and T >= u >= 8 and 0 < gamma <= 1, "data")
    h, hp = heat(path, u)
    w = [exp_up(u * v / p) for v in e]
    total = (1 + h) * w[0]
    d = (1 + hp) * (w[0] + 2 * w[1] + w[2]) / 4
    need(1 <= d <= total <= 2 * d, "caps")
    budget = 1 + Q(exponential(x * u / T)[0], SCALE) - raised(d) - raised(total - d)
    f = p * heat(path, 2 * T)[0]
    return h, hp, budget, 2 * s - 2 * T * e[0] - f, 2 * gamma * s - 2 * T * e[2] - f


if __name__ == "__main__":
    print("geometry", *geometry())
    from math import log, expm1

    path = Path(sys.argv[1])
    s, gamma = map(Q, sys.argv[2:4])
    x = Q(str(round(-log(expm1(float(s))) + 1.0e-10, 11)))
    for v in sys.argv[4:]:
        T, u = map(Q, v.split(","))
        print(T, u, *[c * 10**12 // 1 for c in times(path, T, u, s, x, gamma)], flush=True)
