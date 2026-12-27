"""Aggregate exact connected logarithms. Reconstruct the two-variable Gram series."""

from inputs import Q, BULK, PERIODS, LENGTHS, guard
from pathlib import Path
from collections import defaultdict
import csv
import argparse


def archive_pressure(L):
    # Compare only after rebuilding from signed words.
    p = [Q() for _ in range(15)]
    for folder in (BULK, BULK / "fourteen"):
        with (folder / "energy.csv").open() as f:
            for r in csv.DictReader(f):
                if r["kind"] == "all":
                    p[int(r["n"])] = Q(r["P"])
    with (PERIODS / "pressure.csv").open() as f:
        for row in csv.DictReader(f):
            if int(row["L"]) == L:
                p[int(row["n"])] += Q(row["excess_L"])
    return [c * (3 * L**3) for c in p]


def power(logn, maximum):
    """Formal exponential by bidegree. N_{00}=1."""
    v = {(0, 0): Q(1)}
    for d in range(1, maximum + 1):
        for i in range(d + 1):
            j = d - i
            v[i, j] = sum(
                (a + b) * p * v[i - a, j - b]
                for (a, b), p in logn.items()
                if a <= i and b <= j and a + b > 0
            ) / Q(d)
    return v


def read(path, cut=14):
    state = {L: ([Q() for _ in range(15)], defaultdict(Q)) for L in LENGTHS}
    with (path / "resolvent.out").open() as f, (path / "weights.csv").open() as g:
        num = 0
        for row in csv.DictReader(g):
            n = int(row["n"])
            if n > cut:
                continue
            raw = f.readline().split()
            guard(raw and int(raw[0]) == num == int(row["id"]) and len(raw) == n // 2 + 2, ("row", num))
            x, *co = map(Q, raw[1:])
            guard(x == 3 * co[0], ("first bidegree", num))
            for L, (p, logs) in state.items():
                scaling = 3 * L**3 * Q(row["L" + str(L)])
                p[n] += x * scaling
                for i, y in enumerate(co, 1):
                    logs[i, n - i] += y * scaling
                    if i * 2 != n:
                        logs[n - i, i] += y * scaling
            num += 1
        if cut == 14:
            guard(f.readline() == "", "excess words")
    for L, (p, logs) in state.items():
        other = archive_pressure(L)
        guard(p[: cut + 1] == other[: cut + 1], ("pressure mismatch", L))
        if cut < 14:
            p[cut + 1 :] = other[cut + 1 :]
        if L == 4:
            guard(all(not v for (a, b), v in logs.items() if (a + b) % 2), "even torus")
        print("matched pressure", L, "through", cut, "orders")
    return state


def matrices(p, N, k):
    """Kinetic and magnetic forms from the two eigenequations, through matrix size k+1."""
    h, w = {}, {}
    for i in range(k + 1):
        for j in range(k + 1):
            h[i, j] = sum(p[a + b] * N[i - a, j - b] for a in range(1, i + 1) for b in range(1, j + 1))
            if i + j + 1 < len(p):
                w[i, j] = sum(
                    p[a + b + 1] * N[i - a, j - b]
                    for a in range(i + 1)
                    for b in range(j + 1)
                    if a + b >= 1
                )
    return h, w


def check_gram(N, h, L, k):
    """Leading Gram matrices and the electric gap on the excited columns."""

    def pivots(A):
        n = len(A)
        for j in range(n):
            d = A[j][j]
            guard(d > 0, ("positive", L, j))
            for i in range(j + 1, n):
                t = A[i][j] / d
                for m in range(j + 1, n):
                    A[i][m] -= t * A[j][m]

    ids = range(1, k + 1)
    pivots([[N[i, j] for j in ids] for i in ids])
    pivots([[h[i, j] - 3 * N[i, j] for j in range(2, k + 1)] for i in range(2, k + 1)])
    guard(all(h[i, 1] == 3 * N[i, 1] == h[1, i] for i in ids), "first state")


def collect(path, cut=14):
    values = read(path, cut)
    with (path / "gram.csv").open("x") as f:
        print("L,left,right,log_overlap,overlap,total_pressure_at_sum", file=f)
        for L, (p, logs) in values.items():
            N = power(logs, cut)
            k = cut // 2
            h, _ = matrices(p, N, k)
            check_gram(N, h, L, k)
            print("L", L, "Nii", *[f"{float(N[i, i]):.9f}" for i in range(k + 1)])
            print("L", L, "Hii", *[f"{float(h[i, i]):.9f}" for i in range(k + 1)])
            for d in range(cut + 1):
                for i in range(d // 2 + 1):
                    print(L, i, d - i, logs[i, d - i], N[i, d - i], p[d], sep=",", file=f)
    return values


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("path", type=Path)
    ap.add_argument("--cut", type=int, default=14)
    arg = ap.parse_args()
    collect(arg.path, arg.cut)
