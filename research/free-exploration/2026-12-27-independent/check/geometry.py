"""Finite geometry controls using direct periodic link incidence, no orbit code."""

from collections import defaultdict
from fractions import Fraction as Q
import itertools
from math import ceil


def guard(ok, label):
    if not ok:
        raise ArithmeticError(label)


def link_incidence(L):
    vertices = tuple(itertools.product(range(L), repeat=3))

    def step(x, i):
        return tuple((a + int(i == j)) % L for j, a in enumerate(x))

    faces = []
    edges = defaultdict(set)
    for x in vertices:
        for i, j in itertools.combinations(range(3), 2):
            cycle = ((x, i), (x, j), (step(x, i), j), (step(x, j), i))
            for e in cycle:
                edges[e].add(len(faces))
            faces.append(cycle)
    guard(len(faces) == len(edges) == 3 * L**3, "edge count")
    guard(all(len(p) == 4 for p in edges.values()), "edge degree")
    return faces, edges


def counts(L):
    faces, edges = link_incidence(L)
    adjacent = [set.union(*(edges[e] for e in face)) - {j} for j, face in enumerate(faces)]
    guard(all(len(v) == 12 for v in adjacent), "neighbors")
    current = {(0,)}
    for order in range(1, 7):
        yield len(current)
        if order < 6:
            current = {
                tuple(sorted(group + (other,)))
                for group in current
                for other in set.union(*(adjacent[i] for i in group)).difference(group)
            }


def plane_test(L, a):
    planes = {(i * L) // ceil(L / a) for i in range(ceil(L / a))}
    faces, edges = link_incidence(L)
    hidden = {(x, i) for x, i in edges if not any(x[j] in planes for j in range(3) if j != i)}
    components = []
    while hidden:
        active = [hidden.pop()]
        size = 0
        while active:
            size += 1
            for face in edges[active.pop()]:
                for edge in faces[face]:
                    if edge in hidden:
                        hidden.remove(edge)
                        active.append(edge)
        components.append(size)
    actual = max(components)
    bound = 3 * a * (a - 1) ** 2
    print("L", L, "a", a, "cuts", sorted(planes), "max hidden", actual, "claimed bound", bound)
    return actual <= bound


if __name__ == "__main__":
    for L in (6, 7):
        print("rooted torus counts", L, list(counts(L)), flush=True)
    for L, a in ((6, 3), (7, 3), (8, 4), (11, 4), (17, 5)):
        guard(plane_test(L, a), "integer spacing")
    guard(not plane_test(7, Q(7, 2)), "nonintegral spacing should violate the stated formula")
