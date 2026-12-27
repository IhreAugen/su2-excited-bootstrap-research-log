"""Find positive low weights by floating-point sparse elimination. No numerical decisions certify a bound."""

from pathlib import Path
import argparse
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import spsolve

import dominance


def propose(data, case):
    h, s, nlow, rows, _ = data
    used, f, D, den, t, mask = dominance.system(data, case)
    # Matrix of weighted couplings divided by diagonal, in actual row
    # normalisation (orbit multiplicities need not be equal).
    i0 = []
    i1 = []
    vals = []
    for i in used:
        a = 1.0 / D[h[i]]
        for j, v in rows[i].items():
            if mask[j]:
                i0.append(i)
                i1.append(j)
                vals.append(a * (t * v * (dominance.F**2 - f[h[i]] * f[h[j]])))
    M = sp.csr_matrix((vals, (i0, i1)), shape=(len(h), len(h)))
    K, U, V = M[:nlow, :nlow], M[:nlow, nlow:], M[nlow:, :nlow]
    # Seek slack one on both low and high states before rounding.
    A = sp.eye(nlow) - K - U @ V
    y = spsolve(A, np.ones(nlow) + U @ np.ones(len(h) - nlow))
    low = [round(float(y[i]) * 10000) for i in used if i < nlow]
    dominance.verify(data, case, low)
    return low


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("target", type=Path)
    opt = parser.parse_args()
    data = dominance.graph()
    with opt.target.open("x") as out:
        for case in dominance.cases():
            w = propose(data, case)
            print(*case, *w, file=out, flush=True)
            print(*case, len(w), max(w), flush=True)
