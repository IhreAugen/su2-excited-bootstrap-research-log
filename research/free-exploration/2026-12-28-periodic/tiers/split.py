"""Extra principal compressions and a finer finite-volume min-max sum."""

from extra import HERE, Q, need, BASE, LAMBDA, COST, cases
from trace37 import masses, tail as bulk_tail, census, up
from vacuum import LOWER
from functools import cache


@cache
def levels():
    counts = [0] * 5
    with (HERE.parent / "filters" / "census.txt").open() as f:
        for line in f:
            _, e, _, _, m = map(int, line.split())
            counts[sum(e > q for q in (6, 12, 24, 27))] += m
    origin = Q(23, 40)
    for r, key, b in cases():
        threshold = int(key[2:])
        need(b > 0 and 2 * LOWER * r < (Q(37, 4) + 54 * COST) / LAMBDA, "decrease")
        if r == origin:
            need(Q(threshold + 1, 4) - (2 * LOWER - BASE) * r * r >= b, "chord", key)
    a, b, c = census()[0]
    need(counts[:2] == [a, b] and sum(counts[2:]) == c, "dimension")
    return tuple(counts)


@cache
def limits(R):
    need(0 <= R <= Q(67, 100), "domain")
    y = list(masses(R).values())
    u = max(R, Q(23, 40))
    (left, p, z), (same, p1, z1), (h, p2, w), (hh, p3, w1) = cases()
    need(
        left == same == Q(23, 40) and h == hh == Q(67, 100) and (p, p1) == (p2, p3) == ("gt24", "gt27"),
        "cases",
    )
    t = (u - left) / (h - left)
    for a, b in ((z, w), (z1, w1)):
        v = (1 - t) * a + t * b + LOWER * u * u - BASE * ((1 - t) * left * left + t * h * h)
        y.append(max(y[-1], v))
    return tuple(y)


def tail(R, T):
    low = tuple(n * up(T * x) for n, x in zip(levels(), limits(R), strict=True))
    return low + bulk_tail(R, T)[3:]


if __name__ == "__main__":
    print("multiplicities", *levels())
    print("R T masses by cut ceil_1e12 (coarse fine)")
    for R, T in ((".575", 19), (".59", 21), (".6", 22), (".61", 24), (".62", 26), (".64", 40)):
        r = Q(R)
        a = sum(bulk_tail(r, T))
        b = sum(tail(r, T))
        need(0 < b < a, "improvement")
        print(r, T, *limits(r), -(-a * 10**12 // 1), -(-b * 10**12 // 1))
