"""Discovery only. Tune a support at fixed electric energies and round a trial pair.

Usage: python generate.py FRESH_DIRECTORY
Verify the files with rows52.py and alternate.py. The release uses their frozen
integer weights and does not depend on these floating iterates or a convergence claim.
"""

import json
import gzip
from pathlib import Path
import sys
from functools import cache

import numpy as np
from scipy.sparse import csr_matrix, diags
from scipy.optimize import brentq

from rows52 import geometry
from support22 import BETA, STAR, UNIT
from design import floating


@cache
def blocks():
    scale, m, q, rows, parts, active = geometry()
    n = len(rows)
    i, j, v = zip(*[(i, j, t) for i in active for j, t in rows[i].items()], strict=True)
    a = csr_matrix((np.asarray(v) / scale, (i, j)), shape=(n, len(q)))[active, :]
    h = np.array(q) / 4
    K = a[:, active]
    U = a[:, n:]
    reverse = diags(1 / np.array(m[n:])) @ U.T @ diags(np.array(m, dtype=float)[active])
    return h[active], h[n:], K, U, reverse.tocsr()


@cache
def grouped():
    scale, m, q, rows, parts, active = geometry()
    n = len(rows)
    ids = np.zeros(len(q), dtype=int) - 1
    ids[active] = np.arange(len(active))
    ids[n:] = np.arange(len(active), len(active) + len(q) - n)
    records = [
        (ids[i], ids[j], 8 * i + x, p, a, b)
        for i in active
        for j, x, p, a, b in parts[i]
        if ids[j] >= 0
    ]
    i, j, x, p, a, b = np.array(records).T
    sites, ix = np.unique(x, return_inverse=True)
    return i, j, ids[sites // 8], ix * 3 + p, a / (scale * UNIT), b / (scale * UNIT)


def reduction(x, y, z):
    i, j, rows, p, a, b = grouped()
    xx = np.r_[x, z]
    yy = np.r_[y, z]
    w = x[i] * xx[j] - y[i] * yy[j]
    d = np.bincount(p, w * (a - b), minlength=len(rows) * 3).reshape(-1, 3)
    trace = np.bincount(p // 3, w * (a + b), minlength=len(rows))
    spread = np.sqrt(np.maximum(0, 1.5 * (d * d).sum(1) - 0.5 * d.sum(1) ** 2))
    return np.bincount(rows, 0.5 * (trace - spread), minlength=len(x))


def preset(lam, b):
    """Return a function evaluating the residual norms, Schur margin and trial for S."""
    p, N, H, W, planes = floating()
    Z = H - lam * W + 24 * b * N
    base = Z[1:7, 1:7] - np.outer(Z[0, 1:7], Z[0, 1:7]) / (24 * b)
    M = np.eye(8, 7, k=0) - lam * np.eye(8, 7, k=-1)
    T = 24 * b * np.eye(8, 7)
    for i in range(1, 7):
        for j in range(i + 1, 7):
            T[i, j] -= lam * p[j + 1 - i]
    B = np.zeros((401, 6, 6))
    for q, X in planes.items():
        F = (M * q / 4 + T)[:, 1:]
        B[q] = F.T @ X @ F

    def best(S):
        F = base - np.einsum("kij,k->ij", B, 1 / np.maximum(S, 1e-10))
        y = np.r_[1, np.linalg.solve(F[1:, 1:], -F[1:, 0])]
        g = np.sqrt(np.maximum(0, np.einsum("kij,i,j->k", B, y, y)))
        return g, F[0] @ y, y

    return best


class Cmodel:
    """Alternate positive weights with a support update at fixed weights and residual."""

    def __init__(self, lam, b):
        self.lam = lam
        self.b = b
        self.fn = preset(lam, b)
        self.Q = np.arange(401)
        self.H = self.Q / 4 + 24 * b
        self.L = lam * (self.Q / 4 + float(BETA)) / float(STAR)
        self.D = self.H - self.L
        self.h, self.hh, K, U, R = blocks()
        self.q = np.rint(self.h * 4).astype(int)
        self.hq = np.rint(self.hh * 4).astype(int)
        self.low = np.unique(self.q)
        self.hi = np.unique(self.hq)
        s, m, q, rows, _, active = geometry()
        self.m = np.array(m)[active]
        self.m2 = np.array(m[len(rows) :])
        self.K = K * lam
        self.U = U * lam
        self.R = R * lam
        self.x = np.ones(len(self.q))
        self.y = self.x * 0.3
        self.factor = self.x.copy()
        self.S = np.maximum(0.01, self.D - 0.0001)
        self.S[self.low] = 0.032
        self.S[self.hi] = np.minimum(0.095, 0.45 * self.D[self.hi])

    def tune(self, count=450, change=True, verbose=False, eps=1.0e-6):
        q = self.q
        k = self.hq
        h = self.H[q]
        L = self.L[q]
        S = self.S
        lo, hi = self.low, self.hi
        n = len(S)
        x, y, factor = self.x, self.y, self.factor
        for i in range(count):
            X = self.K @ x
            Y = self.K @ y
            Z = self.R @ (x - y)
            u = Z / (self.D[k] - S[k])
            z = self.U @ u
            p, w = X + z, Y + z
            if i % 5 == 0 or (not change and i >= min(130, count - 10)):
                saved = reduction(x, y, u)
                factor = np.clip(1 - self.lam * saved / np.maximum(p * x - w * y, 1e-12), 0.05, 1.0)
            if change and i % 5 == 0:
                c, gain, trial = self.fn(S)
                d = np.bincount(q, self.m * x * x, minlength=n)
                t = np.bincount(k, self.m2 * Z**2, minlength=n)
                B = (self.m @ (h * x * x - L * y * y - X * x + Y * y + self.lam * saved)) - sum(
                    t[hi] / self.D[hi]
                )
                A = (np.sqrt(d[lo]) @ c[lo]) + np.sqrt(t[hi]) @ (c[hi] / self.D[hi])
                # Equalize marginal costs for the low levels and Schur denominators.
                mult = max(0.0001, B) / A
                a1 = np.clip(mult * c[lo] / np.sqrt(d[lo]), 0.0004, h.max())
                a1 = np.minimum(a1, np.minimum(1.55, self.H[lo] - 1))
                a2 = np.clip(
                    self.D[hi] * c[hi] * mult / (c[hi] * mult + np.sqrt(t[hi]) + 1.0e-14),
                    0.0004,
                    self.D[hi] - 0.001,
                )
                S[lo] += 0.085 * (a1 - S[lo])
                S[hi] += 0.085 * (a2 - S[hi])
            r = (factor * p + eps) / (h - S[q])
            z = np.minimum(r, factor * w / L)
            rho = r.max()
            x = x * 0.4 + 0.6 * r / rho
            y = y * 0.4 + 0.6 * z / rho
            if verbose and (i % 100 == 0 or i == count - 1):
                print("iter", i, rho, self.fn(S)[1], np.round(S[lo], 4), flush=True)
        self.x, self.y, self.factor = x, y, factor
        X = self.K @ x
        Y = self.K @ y
        Z = self.R @ (x - y)
        u = Z / (self.D[k] - S[k])
        z = self.U @ u
        c = (
            (h - S[q])
            - L * (y / x) ** 2
            - (X * x - Y * y + z * (x - y) - self.lam * reduction(x, y, u)) / x**2
        )
        return rho, min(c), self.fn(S)[1]

    def fix(self):
        low = self.low
        result = self.tune(count=300, change=False)
        print("untuned", result, self.S[self.low], flush=True)
        for i in range(15):
            rho, c, g = result
            if c > 1.0e-5:
                break
            if max(1 - rho, c) < -0.003:
                return False
            d = max(8.0e-5, (rho - 1) * 8 + 0.00015)
            self.S[low] = np.maximum(0.0002, self.S[low] - d)
            self.S[self.hi] = np.maximum(0.0002, self.S[self.hi] - d)
            result = self.tune(160, False)
        print("adjusted", result, flush=True)
        return result[1] > 0


def search(out):
    out.mkdir()
    lam, b = 1.06, 0.09454
    c = Cmodel(lam, b)
    c.tune(450, True, False, 1.0e-8)
    if not c.fix():
        raise ArithmeticError("could not fit rows")

    def residual(B):
        return preset(lam, B)(c.S + 24 * (B - b))[1]

    root = brentq(residual, b, b + 0.03)
    height = np.ceil(root * 10**5) / 10**5
    print("seed", b, "root", root, "height", height)
    idx = np.r_[c.low, c.hi]
    row = np.rint((c.S + 24 * (height - b)) * 10**7).astype(int)
    _, e, u = preset(lam, height)(row / 1.0e7)
    o = {
        "lambda": str(lam),
        "upper": str(height),
        "support_1e7": {str(q): int(row[q]) for q in idx},
        "trial_1e9": [round(float(t) * 1e9) for t in u],
    }
    with (out / "106.json").open("x") as f:
        print(json.dumps(o, indent=2), file=f)
    pairs = [
        str(round(1.0e12 * float(x))) + ":" + str(round(1.0e12 * float(y)))
        for x, y in zip(c.x, c.y, strict=True)
    ]
    with (out / "106.gz").open("xb") as f:
        f.write(gzip.compress((" ".join(pairs) + "\n").encode(), mtime=0))
    print("rounded proposal", e, len(pairs))


if __name__ == "__main__":
    search(Path(sys.argv[1]))
