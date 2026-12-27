"""Recompute span inequalities from antidiagonal wave data using rational determinants."""

from flint import fmpq_mat, arb, ctx
from tempfile import TemporaryDirectory
from pathlib import Path
import csv
from seventh import HERE, prepare, audit
from inputs5 import streams
from intervals import slab, exact, Q, verify

ctx.prec = 448


def mat(b, k):
    return fmpq_mat([[b[i, j] for j in range(k + 1)] for i in range(k + 1)])


def trial(a, k, r, z):
    n, h, w = [mat(b, k) for b in a[1:]]
    v = fmpq_mat([[int(y)] for y in z])
    u = (v.transpose() * n * v)[0, 0]
    verify(u > 0, "norm")
    return (v.transpose() * (w * r - h) * v)[0, 0] / u


def certify(B, k, r, p):
    n, h, w = [mat(b, k) for b in B[1:]]
    m = h + n * p - w * r
    verify(m == m.transpose(), "symmetric")
    for d in range(1, k + 2):
        block = fmpq_mat([[m[i, j] for j in range(d)] for i in range(d)])
        verify(block.det() > 0, ("minor", r, d))


def check():
    A = slab(*streams(), 13)
    with TemporaryDirectory() as d:
        work = Path(d)
        prepare(work)
        (work / "gram.csv").write_bytes((HERE / "gram.csv").read_bytes())
        B, C = [audit(work, L) for L in (3, 4)]
    tab = {"A": A, "B": B, "C": C}
    used = set()
    with (HERE / "energies.csv").open() as f:
        for label, n, u, j, *v in csv.reader(f):
            k, r = int(n), exact(u)
            a = tab[label]
            verify((label, k, u) not in used, "duplicate")
            used.add((label, k, u))
            verify(trial(a, k, r, v) > Q(int(j), 10**10), "trial")
            certify(a, k, r, Q(int(j) + 1, 10**10))
    print("Ritz brackets", len(used))
    with (HERE / "spans.csv").open() as f, (HERE / "windows.csv").open() as g:
        rows = csv.reader(g)
        for tag, begin, defect in list(csv.reader(f))[1:]:
            a, b = tag.split("-")
            first, last = tab[a[0]], tab[b[0]]
            cubical = a[0] == "B"
            k, j = int(a[1]), int(b[1])
            z = Q(27, 64) if cubical else Q(2, 3)
            x, d = exact(begin), exact(defect)
            number = 0
            while True:
                key, lo, hi, *v = next(rows)
                y = exact(hi)
                verify(tag == key and exact(lo) == x and y <= 1 and (x < y or x == 1), "interval")
                for r in [x, y]:
                    val = trial(first, k, r, v)
                    certify(last, j, r, (val - d) / z)
                x = y
                number += 1
                if x == 1:
                    break
            g0 = Q(9, 4) if cubical else Q(3, 2)
            m = 27 if cubical else 9
            rate = Q(256, 81) if cubical else Q(3, 2)
            limit = exact(".0039" if cubical else ".008145")
            # Direct stationary point, without the entropy-series transformation.
            v = (arb(m) * (g0 - d) / d).log() / g0
            early = arb(rate) * (1 + m * arb(Q(-9, 2)).exp()).log()
            stationary = arb(rate) * (v * d + (1 + m * (-v * g0).exp()).log())
            verify(early > limit and stationary > limit, "thermal budget")
            low = min(early, stationary)
            print(tag, begin, defect, number, (low * 10**9).floor().unique_fmpz(), flush=True)
        verify(next(rows, None) is None, "extra window")


if __name__ == "__main__":
    check()
