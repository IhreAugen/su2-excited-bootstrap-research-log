"""Heat from diagonal magnetic second moments. Only integer and rational arithmetic."""

from supporting import HERE, MAX, REFERENCE, UPPER, LOWER, FLOORS, Q, need
import sys
from collections import Counter
from functools import cache

sys.path.insert(0, str(HERE.parent / "shear"))
from occupation import levels, ORDER, RHO, up
from spectrum import grid, floors

FIRST = 35
LAMBDA = REFERENCE
P = 54 * UPPER


@cache
def added(R, cut):
    alpha, v = next((x, b) for x, t, b in FLOORS if t == cut)
    # Removing extra electric eigenspaces permits reuse of every gt12 node.
    nodes = [(x, (max(v, u) if alpha == x else u)) for x, u in grid()["gt12"]]
    need((alpha, v) in nodes and 0 < R <= nodes[-1][0], "interpolation")
    value = nodes[0][1]
    for (a, p), (b, q) in zip(nodes, nodes[1:]):
        if R <= a:
            break
        span = b - a
        t = min(R - a, span, max(Q(), (span + (p - q) / (LOWER * span)) / 2))
        value = min(value, p + (q - p) * t / span - LOWER * t * (span - t))
    return value


@cache
def low():
    h = Counter()
    for row in (HERE.parent / "shear" / "free.txt").read_text().splitlines():
        q, _, n = map(int, row.split())
        h[q] += n
    return h


def damp(q):
    # y=4h is denoted q. d is the electric diagonal before multiplying by r/lambda.
    d = Q(q, 4) + P
    second = Q(54 + 3 * (q // 3), 4)
    return LAMBDA**2 * second / d**2 + Q(1, 100000)


@cache
def classes(R):
    need(Q(".5") <= R <= MAX, "variance range")
    beta = list(floors(R)[:3]) + [added(R, t) for t in (18, 26)] + [floors(R)[3]]
    need(sorted(beta) == beta, "threshold order", R)
    cut = [0, 6, 12, 18, 26, 27, FIRST - 1]
    low_counts = [sum(low()[q] for q in range(a + 1, b + 1)) for a, b in zip(cut, cut[1:])]
    head = list(zip(low_counts, beta, strict=True))
    tail, coef, nu63, slope = levels(R)
    need(
        sum(low_counts) + sum(low()[q] for q in range(FIRST, 37)) == sum(m for m, _ in tail[:4]),
        "partition",
    )
    need(2 * LOWER * R <= (Q(FIRST, 4) + P) / LAMBDA, "decreasing")
    need((Q(FIRST, 4) + P) * R / (2 * LAMBDA) - LOWER * R**2 >= 2, "attenuation")
    for q in range(FIRST, 61):
        nu = (1 - R / LAMBDA) * q / 4 + LOWER * R**2 - P * R / LAMBDA
        need(nu > 0 and 0 < damp(q) < 1, "spectral estimate")
        head.append((low()[q] * damp(q), nu))
    return head + tail[-2:], coef, nu63, slope


def heat(R, t):
    rows, a, nu, k = classes(R)
    z = up(k * t)
    need(t >= 8 and 0 < z <= RHO and 8 * up(Q(16)) < Q(1, 100000), "time range")
    head = sum(c * up(v * t) for c, v in rows)
    high = Q(2) / RHO**ORDER
    rounding = 10**50
    for j in reversed(a):
        high = j + Q(-(-high * z * rounding // 1), rounding)
    return head + up(nu * t) * high


def fee(R, e, t):
    return t * e + Q(3, 2) * heat(R, t)


if __name__ == "__main__":
    from occupation import thermal

    print("low counts", *(c for c, _ in classes(Q(".7"))[0][:6]))
    print("R v old_ceil new_ceil x1e12 floor_x1e12_beta18 beta26")
    for a, b in [
        (".60", "10"),
        (".66", "11"),
        (".68", "12"),
        (".69", "11.7"),
        (".7", "12"),
        (".7015", "12"),
    ]:
        R, t = Q(a), Q(b)
        print(
            R,
            t,
            *(-(-f(R, t) * 10**12 // 1) for f in (thermal, heat)),
            *(added(R, j) * 10**12 // 1 for j in (18, 26)),
        )
