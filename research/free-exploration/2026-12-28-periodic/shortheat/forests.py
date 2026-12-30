"""A four-forest certificate for the axial phase integral, r=1.
Produce the edge colour sets by a small search rather than tie the
integral to a particular placement of the forests.
"""

from fractions import Fraction as Q
from functools import cache
from itertools import combinations, product


DIMS = (2, 3, 3)
V = list(product(*(range(n) for n in DIMS)))
CORNER = [(i, j) for i, j in combinations(range(6), 2) if i // 2 != j // 2]
SCHEDULE = {
    16: "110111010101",
    15: "220022000000",
    14: "011101110011",
    13: "020201010001",
    12: "030003000000",
    11: "002200220000",
    10: "000300030000",
    8: "000000002222",
    7: "000000000303",
    5: "000000000033",
    4: "000000000003",
}
FIRST = ["111111100010", "111111000011"]


def need(ok, why):
    if not ok:
        raise ArithmeticError(why)


def step(v, i):
    p = list(V[v])
    j = i // 2
    p[j] = (p[j] + (-1) ** (i % 2)) % DIMS[j]
    return V.index(tuple(p))


def face(v, i, j):
    a = step(v, i) if i % 2 else v
    a = step(a, j) if j % 2 else a
    return a, i // 2, j // 2


def vertices(f):
    a, i, j = f
    return [a, step(a, 2 * i), step(a, 2 * j), step(step(a, 2 * i), 2 * j)]


def forest(bits):
    # Reject cycles by merging the connected components of six half-edges.
    labels = list(range(6))
    for k, (u, v) in enumerate(CORNER):
        if bits >> k & 1:
            a, b = labels[u], labels[v]
            if a == b:
                return False
            labels = [a if c == b else c for c in labels]
    return True


@cache
def split(schedule):
    counts = [int(i) + 1 for i in schedule]
    order = sorted(range(12), key=lambda k: -counts[k])

    def inner(n, z):
        if n == 12:
            return z
        k = order[n]
        seen = set()
        for idx in combinations(range(4), counts[k]):
            out = tuple(
                sorted(a | ((1 << k) if j in idx else 0) for j, a in enumerate(z))
            )
            if out in seen or not all(map(forest, out)):
                continue
            seen.add(out)
            q = inner(n + 1, out)
            if q is not None:
                return q
        return None

    z = inner(0, (0,) * 4)
    need(z is not None, schedule)
    need([sum(x >> k & 1 for x in z) for k in range(12)] == counts, "forest counts")
    return z


def schedule(first):
    moments = {}
    for v in reversed(range(18)):
        e = first if v == 17 else SCHEDULE.get(v, "0" * 12)
        numbers = split(e)
        print(v, e, *(f"{u:03x}" for u in numbers))
        for x, (a, b) in zip(map(int, e), CORNER, strict=True):
            f = face(v, a, b)
            w = vertices(f)
            need(v in w and len(set(w)) == 4, "face")
            if v == max(w):
                need(f not in moments, "initial angle")
                moments[f] = (Q([0, 4, 5, 6][x], 12), Q([0, 2, 3, 4][x], 2))
            else:
                need(x == 0, "later angles")
    need(len(moments) == 54, "all faces")
    return moments


def rotate(f, v, swap):
    a, i, j = f
    r = [0, 2, 1] if swap else [0, 1, 2]
    b = V.index(tuple((V[a][r[h]] + v[h]) % DIMS[h] for h in range(3)))
    return b, *sorted([r[i], r[j]])


def gains():
    Z = [schedule(f) for f in FIRST]
    avg = set()
    for f in Z[0]:
        group = [rotate(f, v, s) for v in V for s in (False, True)]
        pair = tuple(
            sum(w * A[g][i] for A, w in zip(Z, [1, 5], strict=True) for g in group)
            / (6 * len(group))
            for i in range(2)
        )
        avg.add(pair)
    beta = min(b for b, g in avg)
    exponent = min(g for b, g in avg)
    print("averages", *(f"{u},{v}" for u, v in sorted(avg)))
    gamma = Q(123, 200)
    need(beta == Q(29, 81) and exponent == Q(259, 216), "gain")
    need(gamma**exponent.denominator > Q(2, 3) ** exponent.numerator, "odd factor")
    pi_low = 4 * sum(
        Q((-1) ** j, (2 * j + 1) * d ** (2 * j + 1)) for d in [2, 3] for j in range(6)
    )
    need(pi_low > 0 and pi_low**4 > 96, "odd interpolation")
    return beta, gamma


if __name__ == "__main__":
    print("PASS", *gains())
