"""Float proposals for the twisted C bounds only. Requires scipy."""

from signs import HERE, moments
from scipy.linalg import eigh
import numpy as np
import json


def fit(j):
    p, N, H, W, C = moments.data(HERE / f"m{j}.txt")
    n = 7
    r = range(n + 1)
    p = np.array(list(map(float, p)))

    def arr(B):
        return np.array([[float(B.get((i, k), 0)) for k in r] for i in r])

    N = arr(N)
    G = arr(H) - arr(W)
    G0, U = eigh(G, N)
    v = U[:, 0] / U[0, 0]
    B = -G0[0]
    q = np.array([t for t in sorted({q for _, _, q in C}) if t])
    X = np.array([[[float(C.get((i, k, t), 0)) for k in r] for i in r] for t in q])

    def schur(b):
        L = np.eye(n + 1)[:, :n]
        F = (
            q[:, None, None] / 4 * (L - np.roll(L, 1, axis=0))
            + b * L
            - np.array([[p[k + 1 - i] if k > i else 0 for k in range(n)] for i in r])
        )
        residual = F.transpose(0, 2, 1) @ X @ F
        gap = b - 2 + 1.04723
        aug = G[:n, :n] + b * N[:n, :n] - residual.sum(axis=0) / gap
        mx, U = eigh(aug, N[:n, :n])
        return mx[-1], U[:, -1] / U[0, -1]

    a = B
    b = B + 0.2
    for k in range(40):
        mid = (a + b) * 0.5
        margin, _ = schur(mid)
        if margin > 0:
            b = mid
        else:
            a = mid
    print("proposal", j, B, b)
    hi = int(b * 10**6) + 2
    vec = schur(hi / 10**6)[1]

    def ints(values):
        return [round(float(x) * 10**9) for x in values]

    return [int(B * 10**6) - 1, hi, ints(v), ints(vec)]


if __name__ == "__main__":
    result = [fit(n) for n in range(1, 4)]
    print(json.dumps(result))
