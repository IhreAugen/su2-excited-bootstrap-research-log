"""Two audits of the high-band response with a kinetic-energy-dependent cap.
All discovery arrays are frozen as integers. No floating input is needed.
"""

from fractions import Fraction as F
from pathlib import Path
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from response.curvature import positive, need, C, UNIT, PROFIT as BEFORE

PROFIT = tuple(F(i, 1000) for i in (251, 211, 166, 93, 54, 5))
IDS = range(6)


def cap(q):
    return 97 + F(3, 5) * q


def primary(q, row, N, gain, stop):
    levels = [q + 2 * i for i in IDS]
    need(
        stop > max(levels) + 4
        and (stop - max(levels) - 4) ** 2 > 16 * (max(levels) + 4),
        "coverage",
    )

    def get(y):
        return [[F(t, UNIT) for t in v] for v in row[y]]

    H, G, A = map(get, "HGA")
    z = [F(t, UNIT) for t in row["z"]]
    U = [[2 - A[i][j] - A[j][i] for j in IDS] for i in IDS]
    pivots = positive(H, "pressure") + positive(G, "cap") + positive(U, "strip")
    for k in range(q % 2, stop, 2):
        K = [
            [
                H[i][j]
                + N(k)
                * G[i][j]
                * (F(2, 27) + F(2 * k - levels[i] - levels[j], 8))
                / 100
                for j in IDS
            ]
            for i in IDS
        ]
        if k in levels:
            h = levels.index(k)
            K = [r + [t] for r, t in zip(K, A[h], strict=True)] + [A[h] + [z[h]]]
        elif k > max(levels):
            K = [[t - 1 for t in r] for r in K]
        pivots += positive(K, ("level", k))
    slack = []
    for i, t in enumerate(levels):
        lhs = N(t) * (H[i][i] + z[i]) + cap(t) * G[i][i] / 100 + C[i] * t * U[i][i]
        slack.append((F(5, 4) - gain[i]) * N(t) + C[i] * t - lhs)
    need(min(slack) > 0, "scalar residuals", slack)
    print(
        "start",
        q,
        "pivots",
        len(pivots),
        "min floor x1e12",
        min(pivots) * 10**12 // 1,
        "slack floor x1e9",
        min(slack) * 10**9 // 1,
    )
    return slack


def alternate(q, row, lam, cost, gain, stop):
    from flint import fmpq as R, fmpq_mat as M

    def rat(t):
        return R(t.numerator, t.denominator)

    def n(k):
        return (R(k, 4) + rat(cost)) / rat(lam)

    def check(K):
        need(
            K == K.transpose() and min((-K).charpoly().coeffs()) > 0,
            "characteristic polynomial",
            q,
        )

    allones = M([[1] * 6] * 6)
    A, H, G = (M(row[t]) for t in "AHG")
    T = 2 * UNIT * allones - A - A.transpose()
    for K in (H, G, T):
        check(K)
    E = M([[R(q + 2 * i, 4) if i == j else 0 for j in IDS] for i in IDS])
    for k in range(stop):
        if (q - k) % 2:
            continue
        K = H + (G * R(27 * k + 8, 108) - (G * E + E * G) / 2) * (n(k) / 100)
        if k < q:
            check(K)
        elif k >= q + 12:
            check(K - UNIT * allones)
        else:
            B = M(7, 7)
            a = (k - q) // 2
            B[6, 6] = row["z"][a]
            for r in IDS:
                for s in IDS:
                    B[r, s] = K[r, s]
                B[6, r] = B[r, 6] = A[a, r]
            check(B)
    out = []
    for j in IDS:
        t = q + 2 * j
        strip = R(t, [6, 6, 6, 9, 7, 7][j]) * (1 + (j > 2))
        charge = (
            (row["z"][j] + H[j, j]) * n(t)
            + R(3 * t + 485, 500) * G[j, j]
            + T[j, j] * strip
        )
        val = strip + n(t) * (R(5, 4) - rat(gain[j])) - charge / UNIT
        out.append(F(int(val.numerator), int(val.denominator)))
    return out


def levels(q, N, gain, eps, b, lam):
    a = eps * (2 - eps)
    theta = eps**2 / b
    need(a >= 2 * theta > 0 and 1 + b < lam, "tail")
    heights = [F(q + 12, 4) + F("4.47") - (1 + b) * N(q + 12)]
    for i in IDS:
        t = q + 2 * i
        heights.append(
            F(t, 4)
            + F("4.47")
            - (1 - a + (F(5, 4) - gain[i]) * theta) * N(t)
            - (a - theta) * t * C[i]
        )
    return heights


def main(use_alt=False):
    lam = F("1.19")
    cost = 54 * F("0.120682")

    def N(q):
        return (F(q, 4) + cost) / lam

    data = json.loads((HERE / "dual.json").read_text())
    for q, e, b, goal in [(45, 190, 193, 93085), (46, 188, 191, 97015)]:
        row = data[str(q)]
        res = primary(q, row, N, PROFIT, 92)
        if use_alt:
            need(alternate(q, row, lam, cost, PROFIT, 92) == res, "independent sum")
        values = []
        for gain in (BEFORE, PROFIT):
            h = levels(q, N, gain, F(e, 10000), F(b, 10000), lam)
            values.append(min(h))
        need(values[0] * 100000 < goal < values[1] * 100000, "compression")
        print(
            q,
            "minimum floor x1e9 old and new at fixed weights",
            *[z * 10**9 // 1 for z in values],
        )
    print("PASS high only", "with independent charpoly" if use_alt else "")


if __name__ == "__main__":
    main(sys.argv[1:] == ["--alternate"])
