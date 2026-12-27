"""Check the incidence and all derivative multiplicities in the periodic 4-cube."""

from collections import Counter, defaultdict
from itertools import product, combinations
from tilt import require


def star(L):
    incidence = defaultdict(set)
    faces = []

    def step(x, j):
        y = list(x)
        y[j] = (y[j] + 1) % L
        return tuple(y)

    for x in product(range(L), repeat=3):
        for i, j in combinations(range(3), 2):
            p = {(x, i), (x, j), (step(x, i), j), (step(x, j), i)}
            for e in p:
                incidence[e].add(len(faces))
            faces.append(p)
    require(
        len(incidence) == len(faces) == 3 * L**3 and all(len(v) == 4 for v in incidence.values()),
        "cube",
    )
    return incidence, faces


def analysis():
    incidence, faces = star(4)
    S = {e for e in incidence if e[1] == 0 and sum(e[0]) % 2 == 0}
    require(len(S) == 32 and all(len(p & S) <= 1 for p in faces), "conditional independence")
    path = defaultdict(list)
    for e, ids in incidence.items():
        for i, j in combinations(ids, 2):
            p, q = faces[i], faces[j]
            require(p & q == {e}, "unique shared edge")
            if p & S and q & S and e not in S:
                path[tuple(sorted((p | q) & S))].append((i, j, e))
    rectangle = {ab: rows[0] for ab, rows in path.items() if len(rows) == 1}
    direct = Counter()
    score = Counter()
    single = Counter()
    for (a, b), (i, j, e) in rectangle.items():
        direct.update(faces[i] | faces[j])
        for x, y in ((a, b), (b, a)):
            for r in incidence[y]:
                for f in faces[r] - {y}:
                    single[x, f] += 1
                    score[f] += 1
    signature = Counter((int(f in S), int(f[1] == 0), direct[f], score[f]) for f in incidence)
    square = sum(x * x for x in single.values())
    require(len(rectangle) == 128 and square == 4608, "gradient counts")
    require(signature == {(1, 1, 8, 0): 32, (0, 1, 8, 32): 32, (0, 0, 3, 16): 128}, "edge classes")
    # Independent description in coordinates.
    expected = set()
    for (x, y, z), axis in S:
        for dx in (-1, 1):
            for dy, dz in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                neighbor = ((x + dx) % 4, (y + dy) % 4, (z + dz) % 4)
                expected.add(tuple(sorted([((x, y, z), axis), (neighbor, axis)])))
    require(expected == set(rectangle), "displacement check")
    print("shared-face-pair multiplicity and counts", sorted(Counter(map(len, path.values())).items()))
    print("selected, longitudinal, direct, score and counts", sorted(signature.items()))
    print(
        "single slot multiplicity and counts",
        sorted(Counter(single.values()).items()),
        "sum of squares",
        square,
    )
    return len(rectangle), signature, square


if __name__ == "__main__":
    analysis()
