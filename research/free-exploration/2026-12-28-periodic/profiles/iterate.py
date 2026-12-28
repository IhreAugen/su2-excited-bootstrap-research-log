"""Generate trial weight pairs. The rigorous test is the integer inequality in rows.py."""

import gzip
import sys
from pathlib import Path
import numpy as np
from scipy.sparse import csr_matrix
from rows import geometry, read, targets, verify


def edges(data):
    starts, ends, energies, values = [], [], [], []
    for i, row in enumerate(data[2]):
        for j, q, t in row:
            starts.append(i)
            ends.append(j)
            energies.append(q)
            values.append(t)
    return tuple(np.array(t, dtype=int) for t in (starts, ends, energies)) + (
        np.array(values, dtype=float),
    )


def propose(data, bonds, case, *, forms=geometry):
    scale, labels, _, levels = data
    used, p, w, high = forms(case, labels, levels)
    P = np.array([float(p[labels[i][2]]) for i in used])
    W = np.array([float(w[labels[i][2]]) for i in used])
    i, j, q, t = bonds
    direct = q == 0
    rate = float(case[0]) / scale
    v = np.zeros(max(levels) + 1)
    for key, value in high.items():
        v[key] = rate * rate / float(value)

    def restrict(mask, factor):
        M = csr_matrix((t[mask] * factor, (i[mask], j[mask])), shape=(len(labels), len(labels)))
        return M[used, :][:, used]

    K = restrict(direct, rate)
    G = restrict(~direct, v[q[~direct]])
    x = np.ones(len(used))
    y = 0.6 * x
    for it in range(1600):
        g = G @ (x - y)
        new = (K @ x + g + 1.0e-6) / P
        other = np.minimum(new, (K @ y + g) / W)
        rho = np.max(new)
        u, z = new / rho, other / rho
        if max(np.max(abs(u - x)), np.max(abs(z - y))) < 1.0e-12:
            break
        x, y = u, z
    # A cycle or a poor estimate cannot certify anything on its own.
    pairs = [(round(float(a) * 10**11), round(float(b) * 10**11)) for a, b in zip(x, y, strict=True)]
    return pairs, it, float(rho)


def make(path):
    data = read()
    graph = edges(data)
    with (
        Path(path).open("xb") as out,
        gzip.GzipFile(filename="", mode="wb", fileobj=out, mtime=0, compresslevel=6) as f,
    ):
        for case in targets():
            pairs, it, rho = propose(data, graph, case)
            print(*case, it, round(rho, 8), flush=True)
            print("accepted", *verify(data, case, pairs), flush=True)
            line = " ".join([*map(str, case), *(f"{u}:{v}" for u, v in pairs)])
            f.write((line + "\n").encode("ascii"))


if __name__ == "__main__":
    make(sys.argv[1])
