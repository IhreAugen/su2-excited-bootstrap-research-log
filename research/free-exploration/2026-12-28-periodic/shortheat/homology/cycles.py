"""Second winding count. Use cube boundaries + planes, not seam intersections."""

from pathlib import Path
from flint import arb, ctx
from collections import Counter
import sys

Z = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Z / "lift"))
import face_check as check

ctx.prec = 304
M = 10**9


def labels():
    cycles, polygons = check.patterns()
    # For a plaquette in the i,j plane its two sides are cubes whose
    # transverse bases differ by the unit vector k = 3-i-j.
    boundary = [0] * 8
    plane = [0] * 3
    for j, (edges, _) in enumerate(polygons):
        x = check.index(edges[0][0])
        normal = 3 - edges[0][1] - edges[1][1]
        boundary[x] |= 1 << j
        boundary[x ^ (1 << normal)] |= 1 << j
        if x >> normal & 1:
            plane[normal] |= 1 << j
    space = {0: 0}
    for i, row in enumerate(boundary[:7] + plane):
        new = {m ^ row: p ^ (0 if i < 7 else 1 << (i - 7)) for m, p in space.items()}
        check.check(set(new).isdisjoint(space))
        space.update(new)
    check.check(set(space) == cycles)
    return space, polygons


def count():
    check.check_profiles()
    hom, polygons = labels()
    edges, book = check.trees()
    # Same input roots, evaluated as Arb balls. The root ceilings used
    # in classes.py are repeated explicitly at each fractional power.
    (line,) = (
        s
        for s in (check.HERE / "integral.txt").read_text().splitlines()
        if s.startswith("root bounds x1e12 ")
    )
    r, d = (arb(z) / 10**12 for z in line.split()[-2:])

    def root(x, n):
        y = (x.root(n) * 10**12).ceil().unique_fmpz()
        check.check(y is not None)
        return arb(y) / 10**12

    even = [root(r**4 + arb(j) * d**4 / 36, 4) for j in [18, 10, 6, 4, 2, 1]] + [r]
    odd = root(arb(2) / 3, 16)
    table = Counter()
    for line in (check.HERE / "allocation.txt").read_text().splitlines():
        a, first, *idx = map(int, line.split())
        vertices = [check.decode(first ^ (1 << i)) for i in range(3)]
        u = [check.decode(first), *vertices]
        weight = (-arb(342) / 100).exp()
        for k, (_, corners) in enumerate(polygons):
            i = next(j for j, v in enumerate(u) if v in corners)
            column = edges.index(corners[u[i]])
            q = book[idx[i]][column] - 2
            weight *= d * odd ** [0, 2, 4, 5, 6, 7, 8][q] if a >> k & 1 else even[q]
        table[hom.pop(a)] += weight
    check.check(not hom)
    prices = []
    for i in range(8):
        n = (table[i] * M).ceil().unique_fmpz()
        check.check(n is not None)
        prices.append(int(n))
        print("by planes", i, int(n))
    return prices


if __name__ == "__main__":
    costs = count()
    raw = (Path(__file__).resolve().parent / "classes.txt").read_text().splitlines()
    terms = [int(s.split()[-1]) for s in raw if s.startswith("class ")]
    check.check(costs == terms)
    bound = list(map(int, raw[-1].split()[2:]))
    check.check(all(x == bound[i.bit_count()] for i, x in enumerate(costs)))
