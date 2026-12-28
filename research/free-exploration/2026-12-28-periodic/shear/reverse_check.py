"""Check obstruction interval endpoints by leading minors and direct log enclosures."""

import csv
from pathlib import Path
import sys
import json

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "anchors"))
from minors import span, short_data, large_box, recover, Q, exact, arb, verify  # noqa: E402


def clock():
    rows = json.loads((HERE / "paths.json").read_text())
    x = min(exact(v["start"]) for v in rows)
    s = max(exact(v["budget"]) for v in rows)
    d = Q(3017, 10**6)
    t = 2 * s / (3 * d)
    verify(t > 2 and (1 + 27 * arb(-9 * t / 4).exp()).log() > (1 + arb(-x).exp()).log(), "cube")
    d = Q(1876, 10**6)
    T = 2 * s / (3 * d)
    n = 10000
    least = 10**12
    for i in range(n):
        u = T * i / n
        v = T * (i + 1) / n
        w = arb(0)
        for length in [2, 3, 3]:
            m = 18 // length
            y = Q(length * 3, 4)
            a = arb(-y * v).exp()
            b = m * arb(-y * max(v, 6 // length)).exp()
            w += a.max(b)
        fee = 3 * (d * u + (1 + w).log()) / 2
        excess = fee - (1 + arb(-x * u / T).exp()).log()
        verify(excess > 0, "thermal obstruction")
        least = min(least, int((excess * 10**12).floor().unique_fmpz()))
    print("direct time cells and floor_1e12", n, least)


def run():
    clock()
    A, B = short_data(), large_box()
    layers = recover(A)
    A[1][7, 7] = sum(m.get((7, 7), Q(0)) for m in layers.values())
    basis = {
        ("cube", 6): (".7371", ".003017"),
        ("cube", 7): (".84", ".003017"),
        ("early", 6): (".7038", ".001876"),
        ("early", 7): (".8025", ".001876"),
    }
    tallies = {k: 0 for k in basis}
    heads = {k: exact(v[0]) for k, v in basis.items()}
    with (HERE / "vectors.csv").open() as f:
        for name, order, a, b, *v in csv.reader(f):
            k = int(order)
            key = name, k
            m, n = exact(a), exact(b)
            verify(len(v) == 8 and heads[key] == m < n <= 1, "partition")
            for t in (m, n):
                span(A, B, exact(basis[key][1]), k, v, t)
                tallies[key] += k + 1
            heads[key] = n
    verify(set(heads.values()) == {Q(1)}, "endpoint")
    print("positive leading minors", sum(tallies.values()))
    for key, value in tallies.items():
        print(*key, value)


if __name__ == "__main__":
    run()
