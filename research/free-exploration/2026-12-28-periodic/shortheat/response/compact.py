"""Load all raw edges as sparse matrices for proposal only.
This is not used for either verification of the integer certificate."""

from array import array
from functools import cache
from pathlib import Path
import numpy as np
from scipy.sparse import csr_matrix
import gzip


@cache
def operators():
    with gzip.open(Path("graph.txt.gz"), "rb") as f:
        n, N, E, unit = map(int, next(f).split())
        m = np.empty(N, dtype=np.int32)
        h = np.empty(N, dtype=np.int32)
        for i in range(N):
            j, a, s, q, _ = next(f).split(maxsplit=4)
            if int(j) != i or int(s):
                raise ValueError("low")
            m[i] = int(a)
            h[i] = int(q)
        x = array("i")
        y = array("i")
        z = array("q")
        for line in f:
            i, j, w = map(int, line.split())
            x.append(i)
            y.append(j)
            z.append(w)
    if len(x) != E or x[0] != 0 or x[1] == 0 or z[0] != 12 * unit or m[y[0]] != 24:
        raise ValueError("column")
    keep = np.arange(n, dtype=np.int32)
    keep = keep[(keep != 0) & (keep != y[0])]
    S = np.full(n, -1, dtype=np.int32)
    S[keep] = np.arange(n - 2)
    a = S[np.asarray(x)]
    b = np.asarray(y)
    w = np.asarray(z) / unit
    flag = (a >= 0) & (b >= n)
    i = a[flag]
    j = b[flag] - n
    t = w[flag]
    U = csr_matrix((t, (i, j)), shape=(n - 2, N - n))
    R = csr_matrix((t * m[keep[i]] / m[n + j], (j, i)), shape=(N - n, n - 2))
    flag = (a >= 0) & (b < n)
    i = a[flag]
    j = S[b[flag]]
    t = w[flag]
    good = j >= 0
    K = csr_matrix((t[good], (i[good], j[good])), shape=(n - 2, n - 2))
    return m, h, n, keep, K, U, R


def blocks():
    m, h, n, active, K, U, R = operators()
    return h[active] / 4, h[n:] / 4, K, U, R
