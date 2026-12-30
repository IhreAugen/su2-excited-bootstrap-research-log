"""Propose integer gains from floating eigenvalues. Arguments C60 pc.txt case_dir."""

from pathlib import Path
import sys
import gzip
import numpy as np
from crush import point, unity, pieces
from case import inputs
from math import floor


def propose(cap, raw, lam, x, y, base, rows):
    margin = base.copy()
    count = 0
    parts = 0
    left = 0
    ret = []
    for i, d, items in pieces(cap, raw):
        if i not in base:
            continue
        if base[i] > 10**4 * x[i] ** 2:
            continue
        M = np.zeros((d, d))
        for j, w, m, k in items:
            weight = w * (x[i] * x[j] - y[i] * y[j]) / m
            M += weight * (unity(d) - point(k))
        z = np.linalg.eigvalsh(M)[0] / (1000 * x[i] ** 2)
        if z < -1.0e-5:
            raise ArithmeticError(i, z)
        g = max(0, floor(z) - 1)
        ret.append(str(g))
        margin[i] += g * 1000 * x[i] ** 2
        count += 1
        parts += bool(g)
        left += len(items)
    t = sorted(
        (v * lam * 10**12 // (10**9 * x[i] * x[i]), i) for i, v in margin.items()
    )
    print("proposal", count, parts, left, "worst", t[:3], flush=True)
    return (" ".join(ret) + "\n").encode()


if __name__ == "__main__":
    z = Path(__file__).resolve().parents[1]
    case = Path(sys.argv[3])
    cap = 32
    from tape import verify

    tape = Path(sys.argv[2])
    verify("C", tape)
    data = inputs(z, Path(sys.argv[1]), case)
    with (case / "target.gz").open("xb") as f:
        f.write(gzip.compress(propose(cap, tape, *data), mtime=0))
