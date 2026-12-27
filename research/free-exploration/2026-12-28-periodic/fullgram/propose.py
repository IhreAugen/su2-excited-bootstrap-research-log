"""Generate candidate intervals and small-box vectors; the rational verifier makes all decisions."""

import sys
import csv
import numpy as np
from scipy.linalg import eigh
from restriction import boxes, window, records


def candidate(tag, d, a, b, out):
    (_, g, h, w), k, *_ = boxes(tag)

    def mat(z):
        return np.array([[float(z[i, j]) for j in range(k + 1)] for i in range(k + 1)])

    mid = (a + b) / 2
    _, vec = eigh(mat(h) - float(mid) * mat(w), mat(g), subset_by_index=[0, 0])
    v = [int(round(x / vec[0, 0] * 10**9)) for x in vec[:, 0]]
    try:
        window(tag, d, a, b, v)
    except ValueError:
        if b - a < 1e-5:
            raise
        candidate(tag, d, a, mid, out)
        candidate(tag, d, mid, b, out)
        return
    out.writerow([tag, a, b, *v])


if __name__ == "__main__":
    from fractions import Fraction as Q

    with open(sys.argv[1], "x") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        for tag, lo, d in records():
            print(tag, lo, d, flush=True)
            candidate(tag, d, lo, Q(1), writer)
