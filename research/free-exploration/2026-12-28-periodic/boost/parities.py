"""Generate all three-step lines and all squares on the 3-torus.
Group their first and second magnetic images by independent centre characters.
"""

from collections import Counter
from itertools import combinations, product


def check(ok, name):
    if not ok:
        raise ValueError(name)


def generate():
    def step(x, i):
        return tuple((u + (i == j)) % 3 for j, u in enumerate(x))

    sites = list(product(range(3), repeat=3))
    edge = {(x, i): 1 << (3 * v + i) for v, x in enumerate(sites) for i in range(3)}
    lines = []
    faces = []
    for x in sites:
        for i in range(3):
            if x[i] == 0:
                lines.append(edge[x, i] | edge[step(x, i), i] | edge[step(step(x, i), i), i])
        for i, j in combinations(range(3), 2):
            faces.append(edge[x, i] | edge[x, j] | edge[step(x, i), j] | edge[step(x, j), i])
    check(len(set(lines)) == len(lines) == 27 and len(set(faces)) == len(faces) == 81, "cycles")
    check(
        all((p & q).bit_count() <= 1 for p, q in combinations(lines + faces, 2)), "pair intersections"
    )
    return lines, faces


def test(line):
    lines, faces = generate()
    start = lines if line else faces
    one = Counter(x ^ p for x in start for p in faces if p != x)
    two = Counter(x ^ p ^ q for x in start for p, q in combinations(faces, 2) if x != p and x != q)
    check(not ((one.keys() | two.keys()) & set(start)) and 0 not in one and 0 not in two, "disjoint")
    check(set(one.values()) == {1 if line else 2}, "first multiplicity")
    check({x for x in one if line and x.bit_count() == 5} == one.keys() & two.keys(), "cross")
    for x in start:
        near = Counter((x & p).bit_count() for p in faces if p != x)
        check(near == {1: 12, 0: 69 if line else 68}, "near")
        row = Counter((x ^ p ^ q).bit_count() for p, q in combinations(faces, 2) if p != x and q != x)
        check(
            row
            == ({5: 12, 7: 120, 9: 1134, 11: 1974} if line else {6: 10, 8: 132, 10: 1104, 12: 1914}),
            "row",
        )
    for v, c in two.items():
        check(c <= (1 if line else 6 if v.bit_count() <= 8 else 3), "second multiplicity")
    print("lines" if line else "squares", "per initial loop", sorted(row.items()))
    for masks in one, two:
        print(
            "classes (edge count, multiplicity)",
            sorted(Counter((m.bit_count(), c) for m, c in masks.items()).items()),
        )
    print("joint classes", len(one.keys() & two.keys()))


if __name__ == "__main__":
    test(True)
    test(False)
