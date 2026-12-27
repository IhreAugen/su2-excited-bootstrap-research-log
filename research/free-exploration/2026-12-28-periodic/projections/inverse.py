"""Check every compressed coefficient by undoing the change of columns.

In upper triangular storage only C+C^t is retained. We reconstruct the
unsymmetrized C'=C-BL row by row, multiply by L^t from the left and
recover V. The calculation here uses neither the forward fold nor class weights.
"""

from collections import defaultdict
from basis import check
from integrity import read, SOURCE, SCALE
from extend import larger
from combine import Catalog, FACTOR
from pathlib import Path
import argparse


def nonzeros(row):
    return {key: v for key, v in row.items() if v}


def verify(book, source=SOURCE):
    _, states = larger(20)
    n = len(states)
    check(book.labels == [[s, h, z] for s, h, _, z, _ in states], "labels")
    K, B, C, V = ([{} for _ in states] for _ in range(4))
    # A column of K/n at the target. Denominator 144 instead of the
    # forward calculation's 48, checked anew from the raw entries.
    scale = 144
    for i, j, a, b, e, x in read(source):
        if a == 0 and b == 1:
            y, z = divmod(scale * x, SCALE * states[i][3])
            check(z == 0, "scaled K")
            K[i][j] = y
        if e <= 20:
            continue
        if a == b == 1:
            B[i][j, e] = x
            B[j][i, e] = x
        elif a == 1 and b == 2:
            C[i][j, e] = x
        else:
            check(a == b == 2, "high channels")
            V[i][j, e] = x
            V[j][i, e] = x

    def act(A):
        # Return L^t A in the integer scaling by 'scale'.
        mat = [defaultdict(int) for _ in states]
        for k, d in enumerate(K):
            for i, c in d.items():
                row = mat[i]
                for key, v in A[k].items():
                    row[key] += c * v
        return mat

    def transpose(X):
        result = [{} for _ in states]
        for i, d in enumerate(X):
            for (j, e), v in d.items():
                result[j][i, e] = v
        return result

    BL = transpose(act(B))
    U = [defaultdict(int) for _ in states]
    for i in range(n):
        for key, x in C[i].items():
            U[i][key] = scale * x
        for key, y in BL[i].items():
            U[i][key] -= y
    LTU = act(U)
    LTC = act(C)
    expected = [defaultdict(int) for _ in states]
    # The unprojected K is stored separately under key (j,0).
    for i in range(n):
        row = expected[i]
        for j, y in K[i].items():
            row[j, 0] = SCALE * states[i][3] * scale * y
        for (j, e), x in B[i].items():
            row[j, 3 * e] = scale**2 * x
        for (j, e), x in U[i].items():
            row[j, 3 * e + 1] += scale * x
            expected[j][i, 3 * e + 1] += scale * x
        for (j, e), x in V[i].items():
            row[j, 3 * e + 2] += scale**2 * x
        for (j, e), x in LTU[i].items():
            row[j, 3 * e + 2] -= x
        for (j, e), x in LTC[i].items():
            expected[j][i, 3 * e + 2] -= scale * x
    cnt = 0
    for i, j, code in book.pairs:
        check(i <= j, "upper")
        for e, x in book.patterns[code]:
            check(x and expected[i].pop((j, e), 0) * FACTOR == x * scale**2 * SCALE, "forward entry")
            if i != j:
                check(expected[j].pop((i, e), 0) * FACTOR == x * scale**2 * SCALE, "backward entry")
            cnt += 1
    check(not any(any(row.values()) for row in expected), "omissions")
    print("all upper-triangle nonzero channel coefficients", cnt, "pairs", len(book.pairs))
    print("PASS")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("catalog", type=Path)
    args = ap.parse_args()
    verify(Catalog.load(args.catalog))
