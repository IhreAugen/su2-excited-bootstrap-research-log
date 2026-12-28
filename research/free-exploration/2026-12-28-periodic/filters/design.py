"""Propose positive low weights. Only support.verify decides if a proposal is valid."""

from pathlib import Path
import sys
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import bicgstab
from support import F, parameters, read, system, verify, need


def connections(data):
    scale, labels, rows, high = data
    src = []
    dst = []
    level = []
    counts = []
    for i, line in enumerate(rows):
        for j, q, t in line:
            src.append(i)
            dst.append(j)
            level.append(q)
            counts.append(t)
    return np.array(src), np.array(dst), np.array(level), np.array(counts, dtype=float)


def propose(data, bonds, p):
    _, labels, _, high = data
    used, w, D, u, v, _ = system(data, p)
    n = len(w)
    f = np.array(w, dtype=float)
    a, b, q, z = bonds
    factors = np.zeros(max(high) + 1)
    for level, t in v.items():
        factors[level] = float(t)
    apply = np.where(q == 0, float(u) * (F**2 - f[a] * f[b]), factors[q] * (F - f[a]) * (F - f[b]))
    inv = np.array([1 / float(D.get(lev, 1)) for _, _, lev in labels])
    A = sp.csr_matrix((z * apply * inv[a], (a, b)), shape=(n, n))
    B = sp.eye(len(used), format="csr") - A[used, :][:, used]
    sol, info = bicgstab(B, np.ones(len(used)), rtol=1e-11, maxiter=800)
    need(info == 0 and np.all(sol > 0), "iteration", p, info, sol.min())
    return [round(float(x) * 100000) for x in sol]


if __name__ == "__main__":
    data = read()
    bonds = connections(data)
    with Path(sys.argv[1]).open("x") as f:
        for p in parameters():
            w = propose(data, bonds, p)
            print(*p, *verify(data, p, w), flush=True)
            print(*p, *w, file=f, flush=True)
