"""Maximum number of plaquettes on a set of at most t undirected link variables."""

from collections import Counter
from itertools import combinations
from pathlib import Path
import sys

D = Path(__file__).resolve().parents[1]
LIMIT = 16


def enumerate_unions(faces, cap=LIMIT):
    """Every optimal set is covered by the union of the selected squares."""
    if len(faces) != 54 or len(set(faces)) != 54 or any(x.bit_count() != 4 for x in faces):
        raise ValueError("geometry")
    best = [0] * (cap + 1)
    hist = Counter()

    def visit(i, union, k):
        t = union.bit_count()
        best[t] = max(best[t], k)
        hist[k] += 1
        for j in range(i, len(faces)):
            enlarged = union | faces[j]
            if enlarged.bit_count() <= cap:
                visit(j + 1, enlarged, k + 1)

    visit(0, 0, 0)
    for i in range(1, cap + 1):
        best[i] = max(best[i], best[i - 1])
    print("subsets", *sorted(hist.items()), flush=True)
    return best


def breadth(cap=LIMIT):
    """Keep only distinct supports. Translate one fully occupied square to the origin."""

    def move(v, i):
        e = [9, 3, 1][i]
        return v + e if (v // e) % [2, 3, 3][i] + 1 < [2, 3, 3][i] else v - e * ([2, 3, 3][i] - 1)

    faces = []
    for v in range(18):
        for i, j in combinations(range(3), 2):
            faces.append(frozenset([(v, i), (v, j), (move(v, j), i), (move(v, i), j)]))
    reached = set(faces[:3])
    frontier = reached.copy()
    best = [0] * (cap + 1)
    while frontier:
        more = set()
        for a in frontier:
            full = sum(f <= a for f in faces)
            best[len(a)] = max(full, best[len(a)])
            for f in faces:
                b = a | f
                if len(b) <= cap and b not in reached:
                    more.add(b)
        reached.update(more)
        frontier = more
    for i in range(1, cap + 1):
        best[i] = max(best[i], best[i - 1])
    print("anchored supports", len(reached), flush=True)
    return best


if __name__ == "__main__":
    sys.path.insert(0, str(D / "tangent"))
    from fourth import masks

    a = enumerate_unions(masks())
    print("maximum squares", *a, flush=True)
    b = breadth()
    if a != b:
        raise ValueError("different counts")
    print("PASS maximum by union size")
