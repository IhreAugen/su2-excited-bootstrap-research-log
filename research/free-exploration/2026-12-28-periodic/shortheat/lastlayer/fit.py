"""Floating search for two 9-component vectors. Save exact decimal grids."""

from trialdata import compute, HERE
import numpy as np
from scipy.linalg import eigh
import json, sys


def fit(tag, s):
    N, H, W, M, last, size = compute(tag, s)

    def mat(a):
        return np.array([[a[i, j] for j in range(9)] for i in range(9)], float)

    q = np.array(sorted(last))
    g = np.array([[M.get((8, j, int(v)), 0) for j in range(9)] for v in q], float)
    d = np.array([last[v] for v in q], float)
    a = mat(W) - mat(H)
    b = mat(N)
    E, U = eigh(a, b)
    base = E[-1]
    v0 = U[:, -1] / U[0, -1]
    value = base
    l, t = 1.19, 0.120682
    B = (mat(H) + size * t * b) / l + mat(W)
    T = (q / 4 + size * t) / l
    f = d + T[:, None] * g
    left, right = base, base + 0.001
    for _ in range(36):
        value = (left + right) / 2
        D = (q / 4 + value + T) * g[:, -1]
        R = d - (q / 4 + value)[:, None] * g
        A = f / D[:, None]
        Y = B - f.T @ A
        scale = np.linalg.solve(Y, A.T @ R)
        eff = R.T @ (R / D[:, None]) + R.T @ A @ scale
        # The q-resolved column already contains psi_8. On B it
        # also contains psi_1. Exclude duplicate trial coordinates in
        # this search; the check below allows any nine coefficients.
        ids = [i for i in range(8) if tag == "A" or i != 1]
        ix = np.ix_(ids, ids)
        E, U = eigh((a + (eff + eff.T) * 0.5)[ix], b[ix])
        if E[-1] > value:
            left = value
        else:
            right = value
    v = np.zeros(9)
    v[ids] = U[:, -1] / U[0, -1]
    ell = scale @ v
    print(
        tag,
        s,
        "levels",
        len(q),
        "base",
        base,
        "trial",
        value,
        "correction",
        value - base,
        flush=True,
    )
    return [[round(float(x) * 10**10) for x in w] for w in (v0, v, ell)]


if __name__ == "__main__":
    book = {
        tag + str(s): fit(tag, s) for tag, s in (("A", 0), ("A", 1), ("A", 2), ("B", 0))
    }
    with (HERE / sys.argv[1]).open("x") as f:
        json.dump(book, f, indent=2)
        f.write("\n")
