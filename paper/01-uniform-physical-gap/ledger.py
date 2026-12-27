"""Evaluate geometry and block costs without importing either vacuum solver.

Each job lists a multiset of elementary faces and a partition into product
links. Each wave record supplies squared Haar norms BEFORE square roots.
Archived costs enter equality checks only after recomputing a row.
"""

from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import permutations, product
import json
from math import comb, isqrt, prod

from bounds import check


def immutable(x):
    return tuple(map(immutable, x)) if isinstance(x, list) else x


def polygon(centre, period):
    """Undirected boundary from four corners in units of half a lattice step."""
    axes = [i for i, c in enumerate(centre) if c % 2]
    check(len(axes) == 2, "face parity")
    vertices = []
    for delta in ((-1, -1), (-1, 1), (1, 1), (1, -1)):
        x = list(centre)
        for i, s in zip(axes, delta, strict=True):
            x[i] += s
        vertices.append(tuple(v % period if period else v for v in x))
    return tuple(sorted(tuple(sorted(p)) for p in zip(vertices, vertices[1:] + vertices[:1])))


def rooted(shape):
    """Directly move each face onto the reference face. Deduplicate the images."""
    target = (1, 1, 0)
    images = set()
    for perm in permutations(range(3)):
        for signs in product((-1, 1), repeat=3):
            row = [tuple(signs[i] * c[p] for i, p in enumerate(perm)) for c in shape]
            for v in row:
                delta = tuple(t - u for t, u in zip(target, v, strict=True))
                if all(t % 2 == 0 for t in delta):
                    images.add(tuple(sorted(tuple(x[i] + delta[i] for i in range(3)) for x in row)))
    return len(images), min(images)


def validate_job(key, shape, count, belt, edges):
    words, alpha, lengths = key
    check(lengths == tuple(map(len, edges)) and min(lengths) > 0, "segment length")
    check(len(set(shape)) == len(count) == len(shape) and min(count) >= 1 and sum(count) <= 6, "degree")
    check(len(words) == len(shape) and sorted(alpha) == sorted(count), "exponents")
    # Every term of each face must recover its actual four links with multiplicity.
    actual = Counter((polygon(c, 12 if belt else 0), n) for c, n in zip(shape, count, strict=True))
    flat = [e for run in edges for e in run]
    check(len(flat) == len(set(flat)) <= 3 * len(shape) + 1, "edge count or collision")
    check(all(1 <= abs(x) <= len(edges) for w in words for x in w), "letter")
    recovered = Counter(
        (tuple(sorted(e for x in w for e in edges[abs(x) - 1])), n)
        for w, n in zip(words, alpha, strict=True)
    )
    check(recovered == actual, "incidence")
    check(set(flat) == {e for p, n in actual for e in p}, "unused edge")
    return tuple(
        sum(n * (w.count(i) + w.count(-i)) for w, n in zip(words, alpha, strict=True))
        for i in range(1, len(edges) + 1)
    )


@lru_cache(None)
def rank(legs):
    """Fuse at one vertex, using the triangle and parity rules for doubled spins."""
    if not legs:
        return 1
    if len(legs) == 1:
        return int(legs[0] == 0)
    j, k, *tail = legs
    return sum(rank(tuple(tail) + (m,)) for m in range(abs(j - k), j + k + 1, 2))


def upper(x):
    """Return an exact rational square root if possible, else a strict upper bound."""
    check(x > 0, "nonpositive retained norm")
    p, q = isqrt(x.numerator), isqrt(x.denominator)
    if p * p == x.numerator and q * q == x.denominator:
        return F(p, q)
    scale = 10**14
    z = 1 + isqrt(x.numerator * scale**2 // x.denominator)
    check(
        (z - 1) ** 2 * x.denominator < x.numerator * scale**2 < z * z * x.denominator,
        "square enclosure",
    )
    return F(z, scale)


def block_value(segments, spin, square, cap):
    vertices = defaultdict(list)
    dim = 1
    weight18 = 0
    check(any(spin), "constant survived projection")
    for edges, m, n in zip(segments, spin, cap, strict=True):
        check(0 <= m <= n and (n - m) % 2 == 0, ("forbidden spin", m, n))
        if m:
            for x, y in edges:
                vertices[x].append(m)
                vertices[y].append(m)
                dim *= m + 1
                # 18 times (2/3) w_{m/2}
                weight18 += 9 if m == 1 else 2 * m * (m + 2)
    ranks = [rank(tuple(sorted(legs))) for legs in vertices.values()]
    check(min(ranks) > 0, "no singlet")
    factor = dim * prod(ranks) // max(ranks)
    return F(weight18, 18) * upper(square * factor)


def analyze(jobs, waves):
    cases = {}
    shapes = defaultdict(set)
    masks = set()
    weights = {}
    roots = Counter()
    nbelts = 0
    with open(jobs) as stream:
        for line in stream:
            i, key, shape, count, a, belt, edges = immutable(json.loads(line))
            cap = validate_job(key, shape, count, belt, edges)
            if belt:
                check(a == 2 and len(shape) == sum(count) == 6, "belt")
                nbelts += 1
            else:
                if shape not in shapes:
                    ar, mark = rooted(shape)
                    check(ar == a and mark not in masks, "root count or duplicated geometry")
                    weights[shape] = ar
                    masks.add(mark)
                    roots[len(shape)] += ar
                check(a == weights[shape], "root multiplicity")
                check(count not in shapes[shape], "repeated multiplicity")
                shapes[shape].add(count)
            template, stack = cases.setdefault(i, (key, []))
            check(template == key, "collision")
            stack.append((edges, cap, a, len(shape), sum(count), belt))
    check(nbelts == 1, "missing or repeated belt")
    check(all(len(values) == comb(6, len(shape)) for shape, values in shapes.items()), "compositions")
    templates = len(cases)
    totals = [F() for _ in range(7)]
    rows = blocks = columns = 0
    belt_data = None
    with open(waves) as stream:
        for line in stream:
            i, energy, raw, prices = json.loads(line)
            check(i in cases, ("wave coverage", i))
            _, stack = cases.pop(i)
            norms = [(tuple(spin), F(v)) for spin, v in raw]
            check(len({s for s, x in norms}) == len(norms), "repeated spin")
            columns += len(norms)
            for (edges, cap, a, k, n, belt), saved in zip(stack, prices, strict=True):
                cost = sum(block_value(edges, s, x, cap) for s, x in norms)
                check(cost == F(saved), ("cost", i, cost, saved))
                totals[n] += cost * F(a, k)
                rows += 1
                blocks += len(norms)
                if belt:
                    belt_data = [len(norms), str(cost)]
    check(not cases, "template without wave")
    info = dict(
        rows=rows,
        blocks=blocks,
        columns=columns,
        shapes=len(shapes),
        templates=templates,
        roots=[roots[k] for k in range(1, 7)],
        belt=belt_data,
    )
    return totals, info
