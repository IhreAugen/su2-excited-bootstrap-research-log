"""Interpolate entire coupling intervals and bound the thermal tail on the short periodic torus."""

from collections import Counter
from fractions import Fraction as Q
from functools import cache
import sys
from support import HERE, need, CUT, BASE, GAIN, LAMBDA, COST, parameters

sys.path.insert(0, str(HERE.parent / "recouple"))
from heat import loops, supports as previous, up, RHO, M  # noqa: E402

FIRST = CUT // 3 + 1


@cache
def grid():
    table = {}
    for r, name, x in parameters():
        table.setdefault(r, {})[name] = x
    last = Q(1, 2)
    y = previous(last)
    for r, row in table.items():
        need(last < r < LAMBDA and 0 < row["first"] <= row["other"] <= row["bulk"], "order")
        need(
            0 < row["slope"] and row["slope"] + GAIN <= 1 - BASE * r * r / 3, "neutral sector chord", r
        )
        for k in row:
            # The first slope is interpolated directly from zero, including the upper branch.
            if k == "slope" and last == Q(1, 2):
                continue
            loss = BASE * (r - last) ** 2 / (3 if k == "slope" else 1)
            need(y[k] - row[k] >= loss, "monotonicity", r, k)
        last, y = r, row
    return table


def supports(R):
    R = Q(R)
    table = grid()
    need(0 <= R <= max(table), "domain", R)
    hi = next(r for r in table if r >= R)
    if hi == R or hi == min(table):
        return table[hi]
    lo = max(r for r in table if r < hi)
    v = (R - lo) / (hi - lo)
    return {
        k: (1 - v) * table[lo][k]
        + v * table[hi][k]
        - BASE * (R - lo) * (hi - R) / (3 if k == "slope" else 1)
        for k in table[hi]
    }


@cache
def census():
    h = Counter()
    n = Counter()
    for line in (HERE / "census.txt").read_text().splitlines():
        s, e, j, m, d = map(int, line.split())
        need(
            0 < e <= CUT and 0 < j < FIRST and 3 * j <= e and 0 < m <= d and s in (0, 1, 2, 3, 6, 7),
            "label",
        )
        need((s == 1 if e == 6 else e >= 9) and (e <= 12 or e >= 15) and (s != 0 or e >= 12), "gap")
        h[e] += d
        n[j] += d
    a = h[6]
    b = sum(m for q, m in h.items() if 6 < q <= 12)
    c = sum(m for q, m in h.items() if q > 12)
    coeff, _, majorant = loops()
    need(all(coeff[i] >= n[i] for i in range(1, FIRST)), "majorant")
    hidden = sum(coeff[i] - n[i] for i in range(1, FIRST))
    return (a, b, c), hidden, coeff, majorant


@cache
def masses(R):
    from vacuum import check

    lower = check()
    need(BASE <= lower and max(grid()) <= Q(".67"), "trial range")
    R = Q(R)
    need(0 <= R <= max(grid()), "range")
    last = Q(1, 2)
    y = previous(last)
    for r, row in grid().items():
        values = {k: row[k] + (lower - BASE) * r * r for k in ("first", "other", "bulk")}
        loss = lower * (r - last) ** 2
        need(all(y[k] - z >= loss for k, z in values.items()), "shifted chord", r)
        if R <= r:
            if last == Q(1, 2):
                return values
            t = (R - last) / (r - last)
            return {k: (1 - t) * y[k] + t * z - loss * t * (1 - t) for k, z in values.items()}
        last, y = r, values
    raise ValueError(R)


def tail(R, T):
    R = Q(R)
    T = Q(T)
    vals = masses(R)
    counts, hidden, c, D = census()
    k = 1 - R / LAMBDA
    from vacuum import LOWER

    d = 54 * COST * R / LAMBDA - LOWER * R * R
    nu = k * Q(CUT + 1, 4) - d
    lead = k * Q(3 * FIRST, 4) - d
    # For large R the minimum may occur to the left. Check the derivative at R.
    need(
        T > 0 and lead >= nu > 0 and 2 * LOWER * R <= (54 * COST + Q(CUT + 1, 4)) / LAMBDA, "high slope"
    )
    x = up(3 * T * k / 4)
    need(0 < x <= RHO, "tail ratio")
    low = [m * up(T * vals[key]) for key, m in zip(("first", "other", "bulk"), counts, strict=True)]
    total = sum(c[i] * x ** (i - FIRST) for i in range(FIRST, M)) + D * x ** (M - FIRST) / RHO**M
    return tuple(low + [hidden * up(T * nu), total * up(T * lead)])


if __name__ == "__main__":
    print("dimensions, hidden", *census()[:2])
    print("R gap other bulk slope T parts and sum (ceil times 1e12)")
    for r, t in zip(grid(), [17, 20, 25, 33, 42, 55, 85, 180], strict=True):
        u = tail(r, t)
        print(
            r,
            *masses(r).values(),
            supports(r)["slope"],
            t,
            *[-(-x * 10**12 // 1) for x in (*u, sum(u))],
        )
