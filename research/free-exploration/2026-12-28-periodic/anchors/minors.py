"""Alternative obstruction check. Leading rational determinants and direct Arb logarithms."""

from product import HERE, arb, Q, exact, verify, large_box, short_data, recover
from flint import fmpq_mat
import csv
import json


def span(A, B, dev, k, v, r):
    def mat(M, n):
        return fmpq_mat([[M[i, j] for j in range(n)] for i in range(n)])

    u = fmpq_mat([[int(z)] for z in v])
    n, h, w = [mat(M, 8) for M in A[1:]]
    norm = (u.transpose() * n * u)[0, 0]
    verify(norm > 0, "small trial")
    reward = (u.transpose() * (r * w - h) * u)[0, 0]
    N, H, W = [mat(M, k + 1) for M in B[1:]]
    test = 2 * norm * (H - r * W) + 3 * (reward - norm * dev) * N
    verify(test == test.transpose(), "symmetry")
    for j in range(1, k + 2):
        verify(fmpq_mat([[test[i, b] for b in range(j)] for i in range(j)]).det() > 0, "minor")


def time():
    table = json.loads((HERE.parent / "separate" / "paths.json").read_text())
    for k in ("start", "budget"):
        verify(all(exact(p[k]) > 0 for p in table), k)
    x = min(exact(p["start"]) for p in table)
    cap = max(exact(p["budget"]) for p in table)
    t = 2 * cap / (3 * Q(1645, 10**6))
    verify(
        t > 2 and (1 + 27 * (-arb(9 * t / 4)).exp()).log() > (1 + (-arb(x)).exp()).log(), "thermal cube"
    )
    d = Q(13, 12500)
    Tmax = 2 * cap / (3 * d)
    steps = 1600
    for i in range(steps):
        left = Tmax * i / steps
        right = Tmax * (i + 1) / steps
        terms = []
        for length in (2, 3, 3):
            rate = Q(3 * length, 4)
            stop = 6 // length
            count = 18 // length
            verify(
                (1 + arb(Q(9, 2)) * (count - 1)) < arb(Q(9, 2) * (1 - Q(1, count))).exp(),
                "line tangent",
            )
            a = (-arb(rate * right)).exp()
            b = count * (-arb(rate * max(stop, right))).exp()
            terms.append(max(a, b))
        charge = 3 * (d * left + (1 + sum(terms)).log()) / 2
        verify(charge > (1 + (-arb(x * left / Tmax)).exp()).log(), "time")
    print("direct logarithms", steps, "cells and one cube estimate")


def run():
    time()
    A, B = short_data(), large_box()
    layers = recover(A)
    A[1][7, 7] = sum(m.get((7, 7), Q(0)) for m in layers.values())
    total = 0
    with (HERE / "vectors.csv").open() as f:
        rows = csv.reader(f)
        for key, order, cut, d in [
            ("late", 6, ".695", ".001645"),
            ("late", 7, ".793", ".001645"),
            ("early", 6, ".665", ".00104"),
            ("early", 7, ".758", ".00104"),
            ("point", 6, "1", ".05329"),
            ("point", 7, "1", ".017925"),
        ]:
            start = exact(cut)
            n = 0
            while True:
                name, k, a, b, *v = next(rows)
                stop = exact(b)
                verify(
                    int(k) == order and name == key and start == exact(a) and start <= stop <= 1,
                    "match",
                )
                for y in {start, stop}:
                    span(A, B, exact(d), order, v, y)
                    total += order + 1
                n += 1
                if stop == 1:
                    break
                start = stop
            print(key, order, cut, d, n, flush=True)
        verify(next(rows, None) is None, "trailer")
    print("leading minors", total)


if __name__ == "__main__":
    run()
