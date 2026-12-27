"""Exact checks that use completeness at 4h<=20, including the vacuum.
All stored entries are checked to be integral on the scale chosen here.
"""

from collections import Counter, defaultdict
from functools import cache
from pathlib import Path
from fractions import Fraction as Q
import gzip

from basis import label, check
from extend import larger

BASE = Path(__file__).resolve().parent
SOURCE = BASE / "channels.txt.gz"
SCALE = 82944


@cache
def scaled(value):
    z = Q(value.decode()) * SCALE
    check(z.denominator == 1 and z, "grid")
    return z.numerator


def read(path=SOURCE):
    prev = None
    readfile = gzip.open if path.suffix == ".gz" else open
    with readfile(path, "rb") as stream:
        for line in stream:
            i, j, a, b, e, x = line.split()
            key = tuple(map(int, (i, j, a, b, e)))
            check(prev is None or prev < key, "sorted and unique")
            prev = key
            yield *key, scaled(x)


def low_inputs(rows, faces, path):
    # Adjoin a vacuum row at index d for low-energy projector identities.
    d = len(rows)
    K = [{} for i in range(d + 1)]
    J = [{} for i in range(d + 1)]
    squares = {label(p) for p in faces}
    check(len(squares) == 54, "squares")
    for i, (_, e, m, _, _) in enumerate(rows):
        if e == 12 and m in squares:
            K[d][i] = K[i][d] = SCALE // 2
    check(len(K[d]) == len(squares), "magnetic state")
    count = Counter()
    for i, j, a, b, e, x in read(path):
        check(0 <= i < d and 0 <= j < d and 0 <= a <= b <= 2 and 0 <= e <= 84, "index")
        check(rows[i][0] == rows[j][0], "centre charge")
        check(a < b or i <= j, "triangle")
        count[a, b] += 1
        if a == b and i == j:
            check(x > 0, "projected norm")
        if a == 0:
            check(e == rows[i][1], "free row energy")
            if b == 0:
                check(i == j and x == SCALE * rows[i][3], "norm")
            elif b == 1:
                K[i][j] = x
            else:
                J[i][j] = x
    check(count[0, 0] == d, "Gram")
    for M in K, J:
        for i, row in enumerate(M):
            check(all(M[j].get(i) == v for j, v in row.items()), "self-adjoint")
    # <1,W^2 i> via W1 being entirely in the plaquette space.
    for i in range(d):
        x = sum(y for j, y in K[i].items() if j in K[d])
        check(x % 2 == 0, "vacuum component")
        if x:
            J[i][d] = J[d][i] = x // 2
    J[d][d] = len(faces) * (SCALE // 4)
    return K, J, count


def validate(path=SOURCE):
    faces, rows = larger(20)
    d = len(rows)
    K, J, count = low_inputs(rows, faces, path)
    print("matrices", sorted(count.items()), "total", sum(count.values()))
    h = [e for _, e, *_ in rows] + [0]
    norm = [n for _, _, _, n, _ in rows] + [1]

    def expected(i):
        low = defaultdict(int)
        for a, b, P, R in [(1, 1, K, K), (1, 2, K, J), (2, 2, J, J)]:
            for k, x in P[i].items():
                for j, y in R[k].items():
                    if j == d or (a == b and j < i):
                        continue
                    low[j, a, b, h[k]] += (3 // norm[k]) * x * y
        return {k: v for k, v in low.items() if v}

    low_entries = 0
    two = defaultdict(int)
    three = defaultdict(int)
    current = -1
    pending = {}
    for i, j, a, b, e, x in read(path):
        if current != i:
            check(not pending and i == current + 1, "missing element")
            current = i
            pending = expected(i)
        if not a:
            if b == 2 and i <= j:
                two[i, j] -= x
            continue
        if e <= 20:
            check(pending.pop((j, a, b, e), 0) == 3 * SCALE * x, "low projection")
            low_entries += 1
        if a == b == 1:
            two[i, j] += x
        if a == 1 and b == 2:
            three[min(i, j), max(i, j)] += x if i < j else -x if i > j else 0
    check(not pending and current == d - 1, "end")
    check(not any(two.values()), "W^2")
    check(not any(three.values()), "W^3")
    print("low and vacuum projections reconstructed", low_entries)
    print("W^2 and W^3 checked on unordered pairs", len(two), len(three))
    print("PASS")


if __name__ == "__main__":
    validate()
