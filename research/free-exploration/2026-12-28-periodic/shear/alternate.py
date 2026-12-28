"""Independently count nonbacktracking walks and check model inputs using Arb and FLINT."""

from collections import Counter
from math import comb
from functools import cache
from itertools import product
from pathlib import Path
import sys
import csv
import json
from complex_pair import audit

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "lever"))
from alternate_check import (  # noqa: E402
    floor,
    A0,
    B,
    C0,
    short_data,
    large_box,
    recover,
    check_energy,
    Q,
    exact,
    arb,
    verify,
)


@cache
def majorant():
    n = 48
    d = {}
    for point in product(range(2), range(3), range(3)):
        d[point] = []
    label = 0
    for p in d:
        for i, s in enumerate((2, 3, 3)):
            x = list(p)
            x[i] = (x[i] + 1) % s
            label += 1
            d[p].append((label, tuple(x)))
            d[tuple(x)].append((-label, p))
    moves = {a: [b for b, r in d[q] if b != -a] for start in d for a, q in d[start]}
    trace = [0] * n
    for k in moves:
        w = {k: 1}
        for j in range(1, n):
            v = Counter()
            for m, y in w.items():
                for edge in moves[m]:
                    v[edge] += y
            trace[j] += v[k]
            w = v
    p = [0]
    series = [1] + [0] * (n - 1)
    b = Q(0)
    for j in range(1, n):
        proper = [t for t in range(1, j) if j % t == 0]
        u, r = divmod(trace[j] - sum(2 * t * p[t] for t in proper), 2 * j)
        verify(r == 0 and u >= 0, "trace formula")
        p.append(u)
        m = u + sum(p[t] for t in proper)
        if not m:
            continue
        b += Q(m, 7**j)
        series = [
            sum(comb(m + i - 1, i) * series[z - i * j] for i in range(z // j + 1)) for z in range(n)
        ]
    b += Q(len(moves) * 5 ** (n - 1), 2 * 7 ** (n - 1))
    verify(2 * b < 1, "ordered sum")
    return series


@cache
def groups():
    exact_by = Counter()
    rem = majorant().copy()
    for s in (HERE / "free.txt").read_text().splitlines():
        q, j, d = map(int, s.split())
        verify(q <= 60 and d > 0 and q >= 3 * j and not (q - j) % 2, "reported degree")
        exact_by[q] += d
        rem[j] -= d
    verify(exact_by[0] == 1 and min(rem) >= 0, "coverage")
    for j in range(21):
        exact_by[62 - j % 2] += rem[j]
    for j in range(21, 48):
        exact_by[3 * j] += rem[j]
    exact_by[144] += 2 * 7**48
    return sorted((q, d) for q, d in exact_by.items() if q and d)


def thermal(R, t):
    rate = (1 - R * A0) / 4
    verify((-arb(3 * rate * t)).exp() * 7 < 1 and 2 * B * R < C0 + 37 * A0 / 4, "tail")
    out = arb(0)
    for q, d in groups():
        if q <= 36:
            k = sum(q > j for j in (6, 12, 27))
            u = floor(R, ["gap", "gt6", "gt12", "gt27"][k])
        else:
            u = rate * q + B * R**2 - R * C0
        out += d * (-arb(t * u)).exp()
    return out


@cache
def route(s):
    (p,) = [p for p in json.loads((HERE / "paths.json").read_text()) if exact(p["budget"]) == s]
    n = audit(p)
    first = min(exact(v[1]) for v in p["space"] if v[2] < 0)
    verify(first >= 2, "delay")
    return exact(p["start"]), exact(p["gap"]), n


def check_heat(R, e, u, T, s, g):
    x, b, n = route(s)
    verify(T >= u > 0, "time order")
    early = (1 + arb(-x * u / T).exp()).log() - u * e - 3 * thermal(R, u) / 2
    late = 2 * (s - T * e) - 3 * thermal(R, 2 * T) / 2
    verify(early > 0 and ((0 < g <= b / T and late > 0) or (g == 0 and late < 0)), "sign")
    return [(y * 10**12).floor().unique_fmpz() for y in (early, late)] + [n]


def run():
    A, L = short_data(), large_box()
    layers = recover(A)
    print("R T floor_1e12 (early late) periods cells gap")
    with (HERE / "table.csv").open() as f:
        for row in list(csv.reader(f))[1:]:
            R, T, u, w, e, s, g = map(exact, row)
            m = check_energy(A, L, layers, R, w, e)
            print(R, T, *check_heat(R, e, u, T, s, g), sum(m), g, flush=True)


if __name__ == "__main__":
    run()
