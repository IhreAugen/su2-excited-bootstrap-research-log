"""Exact dimension table through 4h=60 and a nonbacktracking majorant beyond it."""

from collections import Counter
from functools import cache
from itertools import product
from pathlib import Path
import sys

THIS = Path(__file__).resolve().parent
sys.path.insert(0, str(THIS.parent / "lever"))
from spectrum import REFERENCE, UPPER, LOWER, Q, need, floors, up  # noqa: E402

CUT = 60
START = CUT // 3 + 1
ORDER = 48
RHO = Q(1, 7)


@cache
def cycles():
    # Ihara determinant on the 18 vertices, then the Euler transform for all powers.
    tr = [36 * (1 + (-1) ** j) for j in range(ORDER)]
    for w in product((2, -2), (2, -1, -1), (2, -1, -1)):
        a, b = 2, sum(w)
        for j in range(ORDER):
            tr[j] += a
            a, b = b, sum(w) * b - 5 * a
    need(tr[0] == 108, "oriented edges")
    c = [0]
    d = [0]
    coeff = [1]
    for n in range(1, ORDER):
        x, r = divmod(sum(j * tr[n // j] for j in range(1, n + 1) if n % j == 0), 2)
        need(x >= 0 and r == 0, "log derivative")
        d.append(x)
        k, r = divmod(x - sum(j * c[j] for j in range(1, n) if n % j == 0), n)
        need(k >= 0 and r == 0, "cycles")
        c.append(k)
        x, r = divmod(sum(d[j] * coeff[n - j] for j in range(1, n + 1)), n)
        need(x >= 0 and r == 0, "coefficients")
        coeff.append(x)
    mass = sum(k * RHO**j for j, k in enumerate(c)) + 108 * 5 ** (ORDER - 1) * RHO**ORDER / (
        1 - 5 * RHO
    )
    need(mass < Q(1, 2), "ordered lists")
    return coeff


@cache
def count():
    h = Counter()
    low = Counter()
    other = Counter()
    a = cycles().copy()
    for row in (THIS / "free.txt").read_text().splitlines():
        q, j, n = map(int, row.split())
        need(0 <= 3 * j <= q <= CUT and (q - j) % 2 == 0 and n > 0 and (q, j) not in low, "table")
        low[q, j] = n
        a[j] -= n
        h[q] += n
    for line in (THIS.parent / "filters" / "census.txt").read_text().splitlines():
        _, q, j, _, n = map(int, line.split())
        other[q, j] += n
    need(low[0, 0] == 1 and {k: n for k, n in low.items() if 0 < k[0] <= 36} == other, "prefix")
    need(min(a) >= 0 and a[0] == 0, "counts")
    cut = [0, 6, 12, 27, 36]
    grouped = [sum(h[j] for j in range(i + 1, k + 1)) for i, k in zip(cut, cut[1:])]
    rest = [sum(a[1:START:2]), sum(a[2:START:2])]
    return grouped + [h[q] for q in range(37, CUT + 1)] + rest, a[START:]


@cache
def levels(R):
    rate = 1 - R / REFERENCE
    need(0 < R <= Q(".80") and 2 * LOWER * R <= (Q(37, 4) + 54 * UPPER) / REFERENCE, "cutoff")
    m, a = count()
    beta = list(floors(R)[:4])

    def nu(q):
        return rate * q / 4 + LOWER * R**2 - 54 * UPPER * R / REFERENCE

    beta.extend(nu(q) for q in range(37, 63))
    return list(zip(m, beta, strict=True)), a, nu(63), 3 * rate / 4


def thermal(R, v):
    items, a, threshold, rate = levels(R)
    z = up(rate * v)
    need(v > 0 and 0 < z <= RHO, "radius", R, v)
    head = sum(c * up(v * b) for c, b in items)
    # Each Horner step rounds upwards. The final polynomial is an upper bound.
    tail = Q(2) / RHO**ORDER
    scale = 10**50
    for x in reversed(a):
        tail = x + Q(-(-tail * z * scale // 1), scale)
    return head + up(v * threshold) * tail


def cost(R, e, v):
    return e * v + Q(3, 2) * thermal(R, v)


if __name__ == "__main__":
    sizes, coefficients = count()
    print("energy classes", *sizes)
    print("occupation", START, "to", ORDER - 1, *coefficients)
    print("R v ceil_heat_x1e12")
    for R, v in [(".60", "10"), (".66", "11"), (".68", "12"), (".69", "11.7"), (".7", "12")]:
        print(R, v, -(-thermal(Q(R), Q(v)) * 10**12 // 1))
