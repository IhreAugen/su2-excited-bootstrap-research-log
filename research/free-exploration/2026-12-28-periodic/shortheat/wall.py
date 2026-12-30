"""Necessary conditions for the current high-diagonal test. Inputs are
trial directions, never optimized or claimed to be eigenstates at verification.
"""

from fractions import Fraction as Q
from pathlib import Path
import argparse
import sys
import json
from math import ceil

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "cube2"))
from moments import data, IDS
from sector_heat import decay, need

BASE = 54 * Q(".0836548")
SPEED = Q("4.168298720465")
TARGETS = [42, 45, 48, 49, 51, 52]


def choose(path):
    import numpy as np
    from scipy.linalg import eigh
    from scipy.optimize import brentq

    _, N, H, W, _ = data()

    def array(mat):
        return np.array([[float(mat[i, j]) for j in IDS] for i in IDS])

    n, h, w = map(array, (N, H, W))

    def trial(lam):
        v = eigh(h - lam * w, n, subset_by_index=[0, 0])[1][:, 0]
        return v / v[0], (v @ h @ v) / (v @ n @ v) * 54 / 24

    result = {}
    for q in TARGETS:
        t = brentq(lambda z: trial(z)[1] - q / 4 + 0.00005, 1.0, 2.0)
        v, _ = trial(t)
        result[str(q)] = [round(float(r) * 10**9) for r in v]
    with path.open("x") as f:
        print(json.dumps(result, indent=2), file=f)


def bound(z, rows):
    _, N, H, W, _ = rows

    def form(A):
        return sum(z[i] * z[j] * A[i, j] for i in IDS for j in IDS)

    n = form(N)
    need(n > 0, "norm")
    return tuple(Q(54, 24) * form(a) / n for a in (H, W))


def test(ceilings):
    # Delta <= 'a' in this particular family of certificates, not in the spectrum.
    for t, q, n in [(6, 42, 90), (6, 45, 90), (5, 49, 102)]:
        a = ceilings[q]
        cost = Q(3 * n, 2) * decay(a * t - SPEED, False)
        need(cost > 1, "early", t, q)
        print("early", t, q, n, "ratio_floor_x1e6", cost * 10**6 // 1)
    for t, q, n in [(6, 48, 102), (5, 51, 102)]:
        number = n * decay(ceilings[q] * t, False)
        need(number > Q(".003"), "plus", t, q)
        print("plus", t, q, n, "floor_x1e9", number * 10**9 // 1)
    # Keep the existing weaker ground shift to quantify the 52 case.
    a = ceilings[52] - BASE + Q("4.472518")
    number = 102 * decay(a * 5, False)
    need(number > Q(".003"), "current shift")
    print("plus with old shift", 5, 52, 102, "floor_x1e9", number * 10**9 // 1)
    # Common boundary required even to pay for the 102 explicit positive charges.
    lines = [
        (Q(53, 50), 54 * Q(".09459")),
        (Q("1.065"), 54 * Q(".095514")),
        (Q("1.072"), 54 * Q(".097114")),
    ]

    def best(q):
        return BASE + Q(q, 4) - min((Q(q, 4) + cost) / lam for lam, cost in lines)

    for t in [5, 6]:
        x = next(
            q for q in range(42, 300) if 102 * decay(t * best(q), True) < Q(".003")
        )
        need(102 * decay(t * best(x - 1), False) > Q(".003"), "prior")
        print("published lines positive gate T first_q", t, x)


def verify(path, other):
    cases = json.loads(path.read_text())
    table = data()
    if other:
        from crosscheck import gram
        from flint import fmpq_mat

        _, _, N, H, W = gram()
    U = {}
    print("q h_x1e6_ceil W_x1e6_floor a_x1e6_ceil")
    for q in TARGETS:
        z = cases[str(q)]
        need(len(z) == len(IDS) and all(type(t) is int for t in z), "vector")
        h, w = bound(z, table)
        need(h < Q(q, 4), "kinetic load")
        if other:
            v = fmpq_mat([z])

            def form(M):
                p = (v * M * v.transpose())[0, 0]
                return Q(int(p.numerator), int(p.denominator))

            need(
                24 * h * form(N) == 54 * form(H) and 24 * w * form(N) == 54 * form(W),
                "alternate",
            )
        a = Q(q, 4) + BASE - w
        U[q] = a
        print(q, ceil(h * 10**6), w * 10**6 // 1, ceil(a * 10**6))
    test(U)
    if other:
        print(
            "PASS exact agreement on H, W quotients via independent Gram reconstruction"
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--choose", type=Path)
    p.add_argument("--data", type=Path, default=HERE / "wall.json")
    p.add_argument("--alternate", action="store_true")
    a = p.parse_args()
    if a.choose:
        choose(a.choose)
    else:
        verify(a.data, a.alternate)
