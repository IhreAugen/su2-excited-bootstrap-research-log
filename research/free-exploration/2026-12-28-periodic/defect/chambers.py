"""Local decorations of a winding belt in the spatial transfer expansion.

Heat rates are integers in units of 1/4. All polynomial manipulations are
over the rationals. Test intervals left,right have no integration density yet.
"""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, product
from math import prod


def guard(ok, where):
    if not ok:
        raise ArithmeticError(where)


MATCH = (((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2)))
LABELS = ((0, 0, 1, 1), (0, 1, 0, 1), (0, 1, 1, 0))


def combine(parts):
    result = Counter()
    for scale, part in parts:
        if scale:
            for key, z in part.items():
                result[key] += scale * z
    return {k: v for k, v in result.items() if v}


def plus(x, y):
    return tuple(a + b for a, b in zip(x, y, strict=True))


def times(*factors):
    out = factors[0]
    for f in factors[1:]:
        if not f:
            return {}
        d = Counter()
        for row, z in out.items():
            for b, y in f.items():
                d[plus(row, b)] += z * y
        out = {k: v for k, v in d.items() if v}
    return out


def active(n, left):
    return tuple(int(left[0] <= i < left[1]) for i in range(n - 1))


def pure(n, left, rate, scale=1):
    return {tuple(rate * v for v in active(n, left)): scale}


def contact(n, left, right):
    lo = max(left[0], right[0])
    hi = min(left[1], right[1])
    if hi <= lo:
        return {}
    return combine((w, pure(n, (lo, hi), k)) for k, w in ((-6, Q(1, 4)), (2, Q(3, 4)), (0, -1)))


def orders(size):
    for left in combinations(range(size), 2):
        for right in combinations([a for a in range(size) if a not in left], 2):
            yield left, right, tuple(i for i in range(size) if i not in left + right)


@cache
def heat(alpha):
    """exp(t Delta/4) on x^alpha = sum_{k,beta} c exp(-kt/4) x^beta."""
    m = sum(alpha)
    a = m * (m + 2)
    terms = Counter({(a, alpha): Q(1)})
    for i, z in enumerate(alpha):
        if z < 2:
            continue
        smaller = alpha[:i] + (z - 2,) + alpha[i + 1 :]
        for (b, beta), v in heat(smaller).items():
            w = v * z * (z - 1) / (a - b)
            terms[b, beta] += w
            terms[a, beta] -= w
    return {k: v for k, v in terms.items() if v}


@cache
def paths(letters):
    """One S^3 moment at ordered occurrences with all intervening gaps symbolic."""
    zero = (0, 0, 0, 0)
    terms = {(zero, ()): Q(1)}
    for i in reversed(range(len(letters))):
        out = Counter()
        j = letters[i]
        for (alpha, suffix), value in terms.items():
            powers = alpha[:j] + (alpha[j] + 1,) + alpha[j + 1 :]
            for (k, beta), w in heat(powers).items():
                if i or k == 0:
                    out[beta, (k,) + suffix] += value * w
        terms = {k: v for k, v in out.items() if v}
    guard(all(a == zero and rate[0] == 0 for a, rate in terms), "Haar average")
    return {rate[1:]: v for (a, rate), v in terms.items()}


def insert(n, indices, values):
    order = sorted(range(len(indices)), key=indices.__getitem__)
    cols = tuple(values[i] for i in order)
    gaps = tuple(sum(indices[i] <= j for i in order) for j in range(n - 1))
    return {tuple((0, *degrees, 0)[k] for k in gaps): v for degrees, v in paths(cols).items()}


def spin(a, b):
    if not a or not b:
        return a + b, 1
    if a == b:
        return 0, -1
    return 6 - a - b, 1 if (b - a) % 3 == 1 else -1


@cache
def colors():
    # One plaquette Re(U A V^{-1} B^{-1}), four occurrences. Each
    # matching assigns two independent quaternion indices on its link.
    entries = []
    for a, b, c, d in product(range(4), repeat=4):
        u, x = spin(a, b)
        v, y = spin(d, c)
        if u == v:
            entries.append(((a, b, c, d), x * y))
    # The indices of occurrence 0 determine one pair at every link. The
    # other four indices are free. Evaluate the trace signs explicitly.
    trace = dict(entries)
    result = Counter()
    for row in product(range(3), repeat=4):
        for first, val in entries:
            for second in product(range(4), repeat=4):
                sign = val
                for j in range(1, 4):
                    item = tuple(second[i] if LABELS[e][j] else first[i] for i, e in enumerate(row))
                    sign *= trace.get(item, 0)
                    if not sign:
                        break
                result[row] += sign
    guard(all(result[i, i, i, i] == 4**6 for i in range(3)), "coincident pairs")
    return result


def bare(sites):
    return [insert(8, sites, x) for x in LABELS]


def tested(sites, left, base):
    out = []
    for m, x in enumerate(LABELS):
        q = combine((1, insert(8, sites + left, x + (k, k))) for k in range(4))
        out.append(combine([(1, times(q, pure(8, left, -3))), (-1, base[m])]))
    return out


def fourth(left, right, sites):
    moments = bare(sites)
    u, v = tested(sites, left, moments), tested(sites, right, moments)
    color = colors()
    add = []
    for i, a in enumerate(u):
        for j, b in enumerate(v):
            if not a or not b:
                continue
            z = combine(
                (color[i, k, j, slot], times(c, d))
                for k, c in enumerate(moments)
                for slot, d in enumerate(moments)
            )
            add.append((1, times(a, b, z)))
    for pairing in MATCH:
        h, k = tuple(tuple(sites[i] for i in pair) for pair in pairing)

        def cov(t):
            return combine((1, contact(8, t, r)) for r in (h, k))

        add.append((-Q(1, 16), times(cov(left), cov(right), pure(8, h, 12), pure(8, k, 12))))
    return combine(add)


def third(left, right, H):
    positions = left + right + H
    joint = combine(
        (1, insert(6, positions, (a, a, b, b, c, c))) for a, b, c in product(range(4), repeat=3)
    )
    joint = times(joint, pure(6, left, -3), pure(6, right, -3), pure(6, H, -3))
    add = [(1, joint), (-1, {(0,) * 5: 1})]
    for p, q in combinations((left, right, H), 2):
        add.append((-1, contact(6, p, q)))
    # Two transverse plaquettes per edge, density exp(-3v)/4.
    return times(combine(add), pure(6, H, 12, Q(1, 2)))


def chamber(kind):
    size = {"self": 8, "side": 6}[kind]
    for left, right, rest in orders(size):
        value = (fourth if size == 8 else third)(left, right, rest)
        if value:
            yield left, right, value


def profile(kind):
    # Key groups rates by membership in left,right. Insert both integration
    # densities. The key stores (bare+3*active, left, right) in quarter units.
    terms = Counter()
    count = 0
    signed = 0
    schur = Q()
    least = None
    for left, right, expr in chamber(kind):
        count += 1
        signed += len(expr)
        for rates, z in expr.items():
            n = len(rates)
            key = tuple(
                sorted(
                    (a + 12 * (i + j), i, j)
                    for a, i, j in zip(rates, active(n + 1, left), active(n + 1, right), strict=True)
                )
            )
            terms[key] += Q(z, 16)
            weighted = [(a - 6 * (i + j), i, j) for a, i, j in key]
            d = min(r for r, i, j in weighted)
            guard(d > 0, ("weight", left, right, key))
            if least is None or d < least:
                least = d
            factor = prod(Q(4, r) for r, i, j in weighted)
            # Sup of the row integral; fix the gap with the smallest
            # positive rate among those spanned by the marked length left.
            schur += abs(z) * factor * min(r for r, i, j in weighted if i) / 16
    print(kind, "chambers", count, "terms", signed, "least rate x4", least, "Schur", schur, flush=True)
    return {k: v for k, v in terms.items() if v}, schur


if __name__ == "__main__":
    for name in ("side", "self"):
        terms, _ = profile(name)
        print(name, len(terms))
        rates = defaultdict(Counter)
        for k in terms:
            for (p, i, j), n in Counter(k).items():
                rates[i, j][p] = max(rates[i, j][p], n)
        for ij in sorted(rates):
            print(ij, sorted(rates[ij].items()))
