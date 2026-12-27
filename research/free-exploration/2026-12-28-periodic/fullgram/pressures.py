"""Short rational enclosures for Ritz values, not upper bounds on the unrestricted pressures."""

from fractions import Fraction as Q
from pathlib import Path
import csv
import sys
from seventh import guard, cube, HERE
from restriction import small_box, positive, charge

SCALE = 10**10


def samples():
    for name, box, k in [
        ("A", small_box(), 6),
        ("B", cube(3), 6),
        ("B", cube(3), 7),
        ("C", cube(4), 7),
    ]:
        for r in (".45", ".5", ".55", ".6", ".65", ".7", ".75", ".8", ".9", "1"):
            yield name, box, k, Q(r)


def propose(dst):
    from scipy.linalg import eigh
    import numpy as np

    with dst.open("x") as f:
        wr = csv.writer(f, lineterminator="\n")
        for name, box, k, r in samples():
            _, g, h, w = box

            def block(X):
                return np.array([[float(X[i, j]) for j in range(k + 1)] for i in range(k + 1)])

            E, z = eigh(block(h) - float(r) * block(w), block(g))
            wr.writerow([name, k, r, int(-E[0] * SCALE), *(round(float(c) * 10**9) for c in z[:, 0])])


def check():
    print("short_box last_index r floor_total_negative_Ritz_energy_x1e10")
    with (HERE / "energies.csv").open() as file:
        for (nm, box, k, r), row in zip(samples(), csv.reader(file), strict=True):
            label, n, z, lo, *w = row
            v = list(map(int, w))
            guard((label, int(n), Q(z), len(v)) == (nm, k, r, k + 1), "sample")
            a = charge(box, v, r)
            low = Q(int(lo), SCALE)
            guard(a > low, ("lower", nm, r))
            positive(box, k, r, low + Q(1, SCALE))
            print(nm, k, r, lo, flush=True)


if __name__ == "__main__":
    if len(sys.argv) > 1:
        propose(Path(sys.argv[1]))
    else:
        check()
