"""Expand each purported orbit with doubled face centers and check closed.cpp.

Use only the saved finite supports; the main periodic geometry code is not imported.
"""

import csv
import argparse
from fractions import Fraction
from collections import Counter
from itertools import permutations, product
from pathlib import Path


def guard(ok, msg):
    if not ok:
        raise ValueError(msg)


def maps(L):
    lattice = list(product(range(L), repeat=3))
    faces = [
        tuple(2 * a + (i != axis) for i, a in enumerate(pt)) for pt in lattice for axis in range(3)
    ]
    indices = {c: i for i, c in enumerate(faces)}
    rotations = []
    for perm in permutations(range(3)):
        for signs in product([-1, 1], repeat=3):
            rotations.append(
                [
                    indices[tuple(s * c[d] % (2 * L) for d, s in zip(perm, signs, strict=True))]
                    for c in faces
                ]
            )
    shifts = [
        [indices[tuple((u - 2 * v) % (2 * L) for u, v in zip(c, pt, strict=True))] for c in faces]
        for pt in lattice
    ]
    return rotations, shifts


def audit(folder):
    classes = {}
    count = 0
    with (folder / "physical.dat").open() as f:
        for row in f:
            L, n, *s = map(int, row.split())
            guard(len(s) == n, "periodic dimension")
            classes.setdefault((L, n), set()).add(tuple(s))
            count += 1
    guard(count == sum(map(len, classes.values())), "repeated translations")
    expected = Counter({pair: len(v) for pair, v in classes.items()})
    result = Counter()
    current = None
    with (folder / "shapes.csv").open() as f:
        for row in csv.DictReader(f):
            L, n = int(row["L"]), int(row["n"])
            if current != L:
                current = L
                rotations, shifts = maps(L)
            s = list(map(int, row["faces"].split()))
            guard(len(s) == n, "shape order")
            orbit = set()
            for transform in rotations:
                moved = [transform[f] for f in s]
                options = []
                for k in {v // 3 for v in moved}:
                    shift = shifts[k]
                    options.append(tuple(sorted(shift[v] for v in moved)))
                best = min(options)
                orbit.add(best)
            st = sum(sorted(shift[v] for v in s) == s for shift in shifts)
            weight = Fraction(len(orbit), 3 * st)
            guard(
                weight == Fraction(row["weight"]) == Fraction(16, int(row["stabilizer"])), (s, weight)
            )
            for q in orbit:
                classes[L, n].remove(q)
            result[L, n] += 1
    guard(not any(classes.values()), "uncovered classes")
    print("L n spatial_orbits translation_classes")
    for k in sorted(result):
        print(*k, result[k], expected[k])
    print(
        "Matched",
        sum(result.values()),
        "disjoint orbits and",
        count,
        "translation classes; weights checked.",
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("folder", type=Path)
    audit(ap.parse_args().folder)
