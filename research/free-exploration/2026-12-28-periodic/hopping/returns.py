"""Two independent counts for returning transverse walks, and exact limiting coefficients."""

from collections import Counter
from fractions import Fraction as F
from math import comb, factorial
from pathlib import Path
from functools import cache


def check(ok, where):
    if not ok:
        raise ArithmeticError(where)


def translate(x, v):
    return x[0] + v[0], x[1] + v[1]


AXES = ((1, 0), (0, 1))


@cache
def neighbors(p, i):
    # Edge = lower left endpoint p and axis i, independent of its orientation.
    direction = AXES[i]
    out = Counter()
    for v in (p, translate(p, direction)):
        for k, u in enumerate(AXES):
            out[v, k] += 1
            out[translate(v, (-u[0], -u[1])), k] += 1
    u = AXES[1 - i]
    for x in (p, translate(p, (-u[0], -u[1]))):
        for k in range(2):
            out[x, k] += 1
            out[translate(x, AXES[1 - k]), k] += 1
    check(out.pop((p, i)) == 4, "diagonal")
    return out


def walks(m):
    start = ((0, 0), 0)
    a = Counter({start: 1})
    totals = []
    for k in range(m + 1):
        check(sum(a.values()) == 12**k, "row sum")
        totals.append(a[start])
        b = Counter()
        for idx, n in a.items():
            for edge, w in neighbors(*idx).items():
                b[edge] += w * n
        a = b
    return totals


def moments(k):
    return sum(comb(k, j) * (-4) ** (k - j) * comb(2 * j, j) ** 2 for j in range(k + 1))


def load():
    rows = {
        r.split()[0]: r.split()
        for r in (Path(__file__).resolve().parent.parent / "defect" / "limit.txt")
        .read_text()
        .splitlines()
        if "times" in r
    }

    def bounds(k):
        return tuple(F(int(z), int(rows[k][2])) for z in rows[k][-2:])

    return bounds("eigenvalue"), bounds("total")


def power(bounds, k):
    x, y = bounds
    v = (x**k, y**k)
    return min(v), max(v)


def multiply(a, b):
    row = [x * y for x in a for y in b]
    return min(row), max(row)


def shifted(k, returns, beta, eta):
    lo = hi = F()
    for j in range(k + 1):
        v = comb(k, j) * returns[j]
        a, b = multiply(power(beta, j), power(eta, k - j))
        lo += v * a
        hi += v * b
    return lo / factorial(k), hi / factorial(k)


def main():
    total = walks(24)
    beta, eta = load()
    print("outgoing edge multiplicities", sorted(neighbors((0, 0), 0).values()))
    low = eta[0] + 12 * beta[0]
    high = eta[1] + 12 * beta[1]
    check(0 < low <= high < -eta[1], "odd sign argument")
    print("upper band slope x 10^12", low * 10**12 // 1, -(-high * 10**12 // 1))
    print("j  walks  rescaled limit lower and upper (units 10^(-2j-15))")
    for j, n in enumerate(total):
        check(n == moments(j), (j, n))
        a, b = shifted(j, total, beta, eta)
        check(b < 0 if j % 2 else a > 0, j)
        s = 10 ** (2 * j + 15)
        print(j, n, a * s // 1, -(-b * s // 1))


if __name__ == "__main__":
    main()
