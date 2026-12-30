"""Audit the 324 cross terms on A, including the doubled long link.
Route one constructs the four staples at a common edge. Route two
removes a shared edge from plaquette pairs in the actual periodic grid.
"""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product, combinations

DIMS = (2, 3, 3)
V = tuple(product(*map(range, DIMS)))
KAPPA = F(1112, 225)


def need(test, *args):
    if not test:
        raise ArithmeticError(args)


def hop(x, d, s=1):
    return tuple((a + s * (j == d)) % n for j, (a, n) in enumerate(zip(x, DIMS)))


def edge(x, d, s):
    return (x if s > 0 else hop(x, d, -1), d)


def staples():
    for x in V:
        for axis in range(3):
            end = hop(x, axis)
            paths = []
            for d in range(3):
                if d == axis:
                    continue
                for s in (1, -1):
                    paths.append(
                        [(x, d, s), (hop(x, d, s), axis, 1), (hop(end, d, s), d, -s)]
                    )
            for a, b in combinations(paths, 2):
                yield (x, axis), a + [(hop(y, i, s), i, -s) for y, i, s in reversed(b)]


def other():
    """Build faces with explicit positive edge identities from a second site numbering."""
    sites = [(i // 9, i // 3 % 3, i % 3) for i in range(18)]

    def plus(x, axis):
        r = list(x)
        r[axis] = (r[axis] + 1) % DIMS[axis]
        return tuple(r)

    data = defaultdict(list)
    for p in sites:
        for a, b in combinations(range(3), 2):
            face = [(p, a, 1), (plus(p, a), b, 1), (plus(p, b), a, -1), (p, b, -1)]
            for j, (v, d, s) in enumerate(face):
                rest = face[j + 1 :] + face[:j]
                if s > 0:
                    rest = [(q, k, -u) for q, k, u in reversed(rest)]
                data[v, d].append(rest)
    need(len(data) == 54 and {len(t) for t in data.values()} == {4}, "grid")
    for key, paths in data.items():
        for left, right in combinations(paths, 2):
            loop = left + [(q, k, -u) for q, k, u in reversed(right)]
            yield key, [(q if s > 0 else plus(q, d), d, s) for q, d, s in loop]


def identify(source):
    outs = Counter()
    for key, word in source:
        sides = []
        for j in (0, 3):
            sides.append(tuple(sorted(edge(*z) for z in word[j : j + 3])))
        outs[key, tuple(sorted(sides))] += 1
    return outs


def inspect(source, alternate=False):
    M = defaultdict(Counter)
    stats = Counter()
    for key, word in source:
        ids = [edge(*t) for t in word]
        need(key not in ids and len(ids) == 6, "shared edge")
        repeated = len(set(ids)) == 5
        planar = word[0][1] == word[5][1]
        need(repeated == (planar and word[0][1] == 0), "two-period edge")
        stats["repeated" if repeated else "plane" if planar else "bent"] += 1
        total = F()
        touched = Counter()
        for j, (x, u, s) in enumerate(word):
            y, v, b = word[j - 1]
            need(hop(y, v, b) == x, "path")
            i = 2 * u + int(s < 0)
            l = 2 * v + int(b > 0)
            need(i != l, "corner")
            if repeated:
                w = F(2, 3) if u == v == 0 else F()
            elif planar:
                w = F(8 if u == v else 5, 27)
            else:
                w = F(43 if u * v == 0 else 22, 162)
            if not w:
                continue
            dx = F(1, 2)
            if u * v == 0 and u != v:
                dx = F(2 if u == 0 else 3, 5)
            a, c = w * dx, w * (1 - dx)
            total += w
            touched[ids[j]] += a
            touched[ids[j - 1]] += c
            if alternate:
                # Rows of the weighted incidence map, via rank-one sums.
                vec = [a * int(r == i) - c * int(r == l) for r in range(6)]
                for r, h in enumerate(vec):
                    for k, g in enumerate(vec):
                        M[x][r, k] += 2 * h * g / w
            else:
                M[x][i, i] += 2 * a * a / w
                M[x][l, l] += 2 * c * c / w
                M[x][i, l] -= 2 * a * c / w
                M[x][l, i] -= 2 * a * c / w
        need(total == F(4, 3) and all(ids.count(d) == 1 for d in touched), "Casimir")
    need(len(M) == 18, "coverage")
    rows = [[[M[x][i, j] for j in range(6)] for i in range(6)] for x in V]
    need(all(t == rows[0] for t in rows), "translations")
    return stats, rows[0]


def check_matrix(A):
    # Check the symmetric and antisymmetric short-axis subspaces.
    import sys
    from pathlib import Path

    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "response"))
    from curvature import positive

    expected = [
        [812, -300, -192, -192, -192, -192],
        [-300, 812, -192, -192, -192, -192],
    ]
    need(A[0] == [F(a, 225) for a in expected[0]], "x")
    for i in range(6):
        for j in range(6):
            if i // 2 == 0:
                need(A[i][j] == F(expected[i][j], 225), "first")
            elif j // 2:
                need(
                    A[i][j] == (F(16, 9) + F(64, 25) if i == j else -F(16, 27)), "long"
                )
            else:
                need(A[i][j] == -F(64, 75), "cross")
    # The first two coordinates have a null difference in kappa*I-A.
    B = [[int(i == j) * KAPPA - A[i][j] for j in range(6)] for i in range(6)]
    need(B[0] == B[1], "saturated")
    need(len(positive([r[1:] for r in B[1:]], "restricted")) == 5, "positive")
    # Check the polynomial in (h-12). Its quadratic coefficient after
    # subtracting 12 times the cubic coefficient gives a global minorant.
    f = F(12, 5)
    b = 43 + 12 * f
    c = KAPPA / 243
    g = 1 + 12 * c
    t0 = b * b * g - 108 * KAPPA * 12
    t1 = 2 * b * f * g + b * b * c - 108 * KAPPA
    t2 = f * f * g + 2 * b * f * c - 12 * f * f * c
    need(t0 > 0 and 4 * t0 * t2 > t1 * t1, "affine bound")
    print("kappa", KAPPA, "quadratic certificate", t0, 4 * t0 * t2 - t1 * t1)


if __name__ == "__main__":
    one, two = identify(staples()), identify(other())
    need(len(one) == 324 and one == two, "pairs")
    stats, A = inspect(staples())
    need((stats, A) == inspect(other(), True), "independent construction")
    print("pairs", len(one), dict(stats))
    for r in A:
        print(*r)
    check_matrix(A)
