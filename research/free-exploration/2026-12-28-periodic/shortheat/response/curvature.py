"""Six levels of the double commutator bound. Every entry in dual.json
is an integer in units of 1e-10. Discovery is NOT imported.
"""

from fractions import Fraction as F
from pathlib import Path
import json
import sys

HERE = Path(__file__).resolve().parent
UNIT = 10**10
PROFIT = tuple(F(i, 1000) for i in (177, 140, 99, 48, 38, 5))
C = (F(1, 6),) * 3 + (F(2, 9), F(2, 7), F(2, 7))
L = F("1.19")
B = 54 * F(".120682")
X = F(2, 27)
idx = range(6)


def need(ok, *msg):
    if not ok:
        raise ArithmeticError(msg)


def N(q):
    return (F(q, 4) + B) / L


def positive(mat, where):
    """Exact symmetric elimination. All required matrices are strictly positive."""
    n = len(mat)
    need(
        all(len(row) == n for row in mat)
        and all(mat[i][j] == mat[j][i] for i in range(n) for j in range(n)),
        "shape",
        where,
    )
    pivots = []
    while mat:
        b = mat[0][0]
        need(b > 0, "pivot", where, len(pivots), b)
        pivots.append(b)
        mat = [
            [x - y * v[0] / b for x, y in zip(v[1:], mat[0][1:], strict=True)]
            for v in mat[1:]
        ]
    return pivots


def proof(q, row):
    def get(k):
        return [[F(a, UNIT) for a in m] for m in row[k]]

    H, G, A = map(get, "HGA")
    z = [F(x, UNIT) for x in row["z"]]
    levels = [q + 2 * i for i in idx]
    need(max(levels) <= 56 and (92 - 56 - 4) ** 2 > 16 * (56 + 4), "upper cutoff")
    U = [[2 - A[i][j] - A[j][i] for j in idx] for i in idx]
    p = positive(H, "pressure") + positive(G, "gradient") + positive(U, "band")
    for k in range(q % 2, 92, 2):
        K = [
            [
                H[i][j]
                + N(k) * (X + F(2 * k - levels[i] - levels[j], 8)) * G[i][j] / 100
                for j in idx
            ]
            for i in idx
        ]
        if k in levels:
            t = levels.index(k)
            K = [r + [a] for r, a in zip(K, A[t], strict=True)] + [A[t] + [z[t]]]
        elif k > max(levels):
            K = [[x - 1 for x in r] for r in K]
        p.extend(positive(K, ("target", k)))
    slack = []
    for i, a in enumerate(levels):
        c = C[i] * a
        used = N(a) * (H[i][i] + z[i]) + F(216, 100) * G[i][i] + c * U[i][i]
        slack.append((F(5, 4) - PROFIT[i]) * N(a) + c - used)
    need(min(slack) > 0, "gains", slack)
    print(
        q,
        "pivots",
        len(p),
        "min pivot floor x1e12",
        min(p) * 10**12 // 1,
        "min slack floor x1e9",
        min(slack) * 10**9 // 1,
    )
    return slack


def independent(q, row):
    """Contract scalar blocks in integer units, testing charpoly coefficients."""
    from flint import fmpq as R, fmpq_mat as M

    H, G, A = (M(row[k]) for k in "HGA")
    allones = M([[1] * 6] * 6)
    U = 2 * UNIT * allones - A - A.transpose()

    def check(K):
        need(K == K.transpose() and min((-K).charpoly().coeffs()) > 0, "polynomial", q)

    for K in (G, H, U):
        check(K)
    E = M([[R(q + 2 * i, 4) if i == j else 0 for j in idx] for i in idx])

    def n(k):
        return R(125000 * k + 54 * 60341, 595000)

    for k in range(92):
        if (k + q) % 2:
            continue
        K = H + (G * (R(k, 4) + R(2, 27)) - (E * G + G * E) / 2) * (n(k) / 100)
        if q <= k < q + 12:
            j = (k - q) // 2
            T = M(7, 7)
            for i in idx:
                T[6, i] = T[i, 6] = A[j, i]
                for colno in idx:
                    T[i, colno] = K[i, colno]
            T[6, 6] = row["z"][j]
            check(T)
        else:
            check(K if k < q else K - UNIT * allones)
    slack = []
    for i in idx:
        k = q + 2 * i
        c = R(k, [6, 6, 6, 9, 7, 7][i]) * (1 + (i >= 3))
        cost = (H[i, i] + row["z"][i]) * n(k) + R(54, 25) * G[i, i] + c * U[i, i]
        x = n(k) * R([1073, 1110, 1151, 1202, 1212, 1245][i], 1000) + c - cost / UNIT
        slack.append(F(int(x.numerator), int(x.denominator)))
    return slack


def compare(q, e, b, goal, limit):
    # Compression using just the pressure line and strip data.
    n = N(q)
    c = F(q, 6) / n
    r = N(q + 12)
    t = F(q, 4) + F("4.47")
    det = (t - limit - n * c) * (t + 3 - limit + c * r) - n * r * (1 - c * c)
    need(det < 0 and 0 < c < 1 and c * r <= (q + 12) * F(1, 6), "two levels")
    # Optimistic cost allowing arbitrary extra lower and upper levels.
    h = F(q, 4)
    d = (h + B - X) ** 2 / (4 * L)
    cap = (216 + d * n - (X + d / n) * (q * F(1, 6)) ** 2) / (3 + X + d / r)
    need(cap < (F("168.350") if q == 45 else F("170.288")))
    # Verify the new high compression including the infinite complement.
    a = 2 * e - e * e
    theta = e * e / b
    need(a >= 2 * theta > 0 and 1 + b < L)
    diag = [t + 3 - (1 + b) * r]
    for i in idx:
        k = q + 2 * i
        diag.append(
            F(k, 4)
            + F("4.47")
            - (1 - a + theta * (F(5, 4) - PROFIT[i])) * N(k)
            - (a - theta) * C[i] * k
        )
    need(min(diag) > goal, "compression", q)
    print(
        q,
        "old ceiling",
        limit,
        "new floor",
        goal,
        "minimum floor x1e8",
        min(diag) * 10**8 // 1,
        "transition cap ceil x1e6",
        -((-cap * 10**6) // 1),
    )


def main(alternate):
    data = json.loads((HERE / "dual.json").read_text())
    for q in (45, 46):
        row = data[str(q)]
        slack = proof(q, row)
        if alternate:
            need(independent(q, row) == slack, "alternate")
    compare(45, F(172, 10000), F(201, 10000), F(".91788"), F(".89451"))
    compare(46, F(170, 10000), F(199, 10000), F(".95716"), F(".93372"))
    print(
        "PASS rational high bounds",
        "with independent characteristic polynomials" if alternate else "",
    )


if __name__ == "__main__":
    main(sys.argv[1:] == ["--alternate"])
