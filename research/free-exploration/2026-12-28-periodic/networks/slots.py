"""Independent fixed-time joint cumulants in real quaternion coordinates.
The direct calculation has no data about shells or doubled plaquettes.
Time differences are integer multiples of -4 log x, with rational x.
"""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import product, combinations
from math import prod
from pathlib import Path
import sys


def ensure(ok, data):
    if not ok:
        raise ArithmeticError(data)


@cache
def heat(alpha):
    """e^(t Delta/4) on a monomial via the radial Laplace equation."""
    m = sum(alpha)
    a = m * (m + 2)
    terms = Counter({(a, alpha): Q(1)})
    for i, z in enumerate(alpha):
        if z < 2:
            continue
        low = alpha[:i] + (z - 2,) + alpha[i + 1 :]
        for (b, beta), v in heat(low).items():
            w = v * z * (z - 1) / (a - b)
            terms[b, beta] += w
            terms[a, beta] -= w
    return terms


def link_coordinate(indices, x):
    zero = (0, 0, 0, 0)
    terms = {zero: Q(1)}
    for i in reversed(range(len(indices))):
        t, j = indices[i]
        y = x ** (t - indices[i - 1][0]) if i else Q(0)
        out = Counter()
        for alpha, a in terms.items():
            q = alpha[:j] + (alpha[j] + 1,) + alpha[j + 1 :]
            for (b, beta), m in heat(q).items():
                out[beta] += a * m * y**b
        terms = {k: v for k, v in out.items() if v}
    return terms.get(zero, 0)


@cache
def pairings(times, x):
    # Invariant tensors here are sums of Kronecker pairings. Giving every
    # pair a different index isolates that pairing's coefficient.
    def pairs(ids):
        if not ids:
            yield ()
        else:
            for i, j in enumerate(ids[1:], 1):
                for rest in pairs(ids[1:i] + ids[i + 1 :]):
                    yield ((ids[0], j),) + rest

    ensure(len(times) <= 8, times)
    result = []
    for a in pairs(tuple(range(len(times)))):
        slots = tuple(sorted((times[i], j) for j, pair in enumerate(a) for i in pair))
        v = link_coordinate(slots, x)
        if v:
            result.append((a, v))
    return result


def inv(word):
    return tuple(-i for i in reversed(word))


def contract(ws):
    """Sum the occurrences of each quaternion basis index over 1,i,j,k."""
    words = list(ws)
    w = 1
    while words:
        row = words.pop()
        if not row:
            continue
        a = row[0]
        if abs(a) in map(abs, row[1:]):
            same = a in row[1:]
            j = row.index(a if same else -a, 1)
            left, right = row[1:j], row[j + 1 :]
            if same:
                words.append(inv(left) + right)
                w *= -2
            else:
                words.extend([left, right])
                w *= 4
        else:
            i = next(i for i, v in enumerate(words) if abs(a) in map(abs, v))
            v = words.pop(i)
            if a in v:
                v = inv(v)
            j = v.index(-a)
            words.append(row[1:] + v[j + 1 :] + v[:j])
    return w


def cumulative(events, x):
    # Four signed link indices per event. Search all event subsets; no
    # assumptions about the parity kernel or the geometry of a contact.
    moments = {0: Q(1)}
    incidence = [sum(1 << abs(k) for k in w) for t, w in events]
    for mask in range(1, 1 << len(events)):
        test = 0
        for i, s in enumerate(incidence):
            if mask >> i & 1:
                test ^= s
        if test:
            continue
        words = []
        link = defaultdict(list)
        for i, (t, w) in enumerate(events):
            if mask >> i & 1:
                for j, k in enumerate(w):
                    link[abs(k)].append((t, len(words), j, 1 if k > 0 else -1))
                words.append([0] * 4)
        sites = [sorted(v) for v in link.values()]
        parts = [pairings(tuple(t for t, *_ in v), x) for v in sites]
        result = Q()
        for choices in product(*parts):
            label = 0
            for place, (matching, _) in zip(sites, choices):
                for endpoints in matching:
                    label += 1
                    for r in endpoints:
                        _, i, j, sgn = place[r]
                        words[i][j] = sgn * label
            result += contract(tuple(tuple(w) for w in words)) * prod(a for _, a in choices)
        moments[mask] = result

    @cache
    def cumulant(s):
        return moments[s] - sum(
            cumulant(p) * moments[s ^ p]
            for p in moments
            if p & s == p and p != s and p & (s & -s) and s ^ p in moments
        )

    return cumulant((1 << len(events)) - 1)


def intervals(times, x):
    """Comparison uses the spin-1/2 Newton chamber formula, not coordinates."""
    from link import newton, live, NODES

    m = len(times)
    if m == 1:
        return Q(1)
    order = sorted((t, i) for i, segment in enumerate(times) for t in segment)
    word = tuple(i for t, i in order)
    if any(all(word[:j].count(i) != 1 for i in range(m)) for j in range(1, 2 * m)):
        return Q()
    values = []
    for j, gap in enumerate(live(word)):
        y = x ** (order[j + 1][0] - order[j][0])
        # Divided differences of exp(A t) at the nodes of 2 A.
        v = []
        nodes = NODES[len(gap)]
        for n in range(1, len(nodes) + 1):
            v.append(
                sum(
                    y ** (-2 * k) / prod(k - other for other in nodes[:n] if other != k)
                    for k in nodes[:n]
                )
            )
        values.append(v)
    return (
        sum(z * prod(v[i] for v, i in zip(values, degrees)) for degrees, z in newton(m, word).items())
        / 2**m
    )


def make_face(x, a, b):
    def shift(i):
        return tuple(y + (k == i) for k, y in enumerate(x))

    return ((x, a, 1), (shift(a), b, 1), (shift(b), a, -1), (x, b, -1))


def build(blocks, times):
    events = []
    labels = {}
    contacts = defaultdict(dict)
    for n, (block, gaps) in enumerate(zip(blocks, times)):
        for p, t in zip(block, gaps, strict=True):
            word = []
            for x, i, d in p:
                key = labels.setdefault((x, i), len(labels) + 1)
                word.append(d * key)
                contacts[key].setdefault(n, []).append(t)
            events.append((t, tuple(word)))
    return events, contacts


def grouped(blocks, contacts, x):
    # All the examples have at most one macroscopic simple cycle.
    # A single tree is forced on all other contacts. The example cubes
    # are orientable spheres.
    c = prod(Q(4) ** (1 - len(b)) for b in blocks)
    factors = []
    for site in contacts.values():
        segment = [tuple(sorted(t)) for t in site.values()]
        c *= x ** (3 * sum(t - s for s, t in segment))
        if len(segment) > 1:
            factors.append((set(site), intervals(segment, x)))
    h = Q()
    for k in range(len(factors) + 1):
        for subset in combinations(factors, k):
            reach = {0}
            for _ in blocks:
                for ends, _ in subset:
                    if ends & reach:
                        reach.update(ends)
            if len(reach) == len(blocks):
                h += prod(v for _, v in subset)
    return h * c


def main():
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "2026-12-26-boundary" / "pairings"))
    bottom = (0, 0, 0)
    a, b, c = (1, 0, 0), (0, 1, 0), (0, 0, 1)

    def doubled(x, i, j):
        return (make_face(x, i, j),) * 2

    loop = [doubled(bottom, 0, 2), doubled(a, 1, 2), doubled(b, 0, 2), doubled(bottom, 1, 2)]
    cube = tuple(v[0] for v in loop) + (make_face(bottom, 0, 1), make_face(c, 0, 1))
    spur = doubled((0, -1, 0), 0, 1)
    side = doubled((0, 0, -1), 0, 2)
    cases = [
        ("belt", loop, True),
        ("belt_3", loop + [spur, side], True),
        ("shell_2T", [cube, spur, side], True),
        ("three_T", [loop[0], spur, side], True),
        ("four_T", [loop[0], spur, side, doubled(bottom, 0, 1)], True),
        ("corner", [loop[0], loop[-1], doubled(bottom, 0, 1)], False),
    ]
    for name, blocks, success in cases:
        for j in range(2):
            x = (Q(9, 10), Q(4, 5))[j]
            # All intervals overlap. Reverse and interleave the closing order.
            n = len(blocks)
            times = [(i, 2 * n + 3 - i if j else n + i) for i in range(n)]
            if name.startswith("shell"):
                times[0] = (0, 3, 2, 5, 7, 4)
            events, contacts = build(blocks, times)
            direct = cumulative(events, x)
            factor = grouped(blocks, contacts, x)
            ensure(bool(direct) and (direct == factor) == success, (name, j, direct, factor))
            print(
                name,
                x,
                "match" if direct == factor else "rejected",
                direct,
                "difference",
                direct - factor,
                flush=True,
            )


if __name__ == "__main__":
    main()
