"""Recompute the chord minima, occupation counts and polynomial tests with FLINT."""

import csv
import sys
from functools import cache
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "anchors"))
from product import tests  # noqa: E402
from blocks import cells, recover, short_data, large_box, form, sign, Q, arb, x, exact, verify  # noqa: E402
from secondary import coefficients, counts  # noqa: E402

B = Q(4483, 1000)


@cache
def values():
    b = Q(1, 2)
    y = coefficients(b)
    grid = {
        "gap": [(b, min(y[:2]) + (B - Q(223, 50)) * b * b)],
        "gt12": [(Q(0), Q(13, 4))],
        "gt27": [(Q(0), Q(7))],
        "ramp": [],
    }
    with (HERE / "targets.csv").open() as f:
        for r in csv.DictReader(f):
            R, m = exact(r["R"]), exact(r["value"])
            grid[r["kind"]].append((R, m))
    a, c = grid["ramp"][0]
    verify(Q(1) - Q(223, 150) * a * a >= max(c, 1 - a) > 0, "initial slope")
    return grid


@cache
def floor(R, key):
    table = values()[key]
    verify(table[0][0] <= R <= table[-1][0], "range")
    best = table[0][1]
    if key == "gap":
        best = min(best, min(coefficients(Q(1, 2))[:2]))
    for (a, m), (b, n) in zip(table, table[1:]):
        if R <= a:
            break
        k = (Q(223, 150) if key == "ramp" else B) * (b - a) ** 2
        t = min(Q(1), (R - a) / (b - a), max(Q(0), (m + k - n) / (2 * k)))
        best = min(best, m + (n - m - k) * t + k * t**2)
    verify(best > 0, "positive")
    return best


def electric(R, e):
    t = floor(R, "ramp")
    return (t * e + (1 - R - t) * max(e - 37, 0)) / 4


@cache
def sizes():
    h, _, D, _ = counts()
    m = [0] * 3
    z = [Q(0)] * 2
    with (HERE.parent / "filters" / "census.txt").open() as f:
        for line in f:
            _, q, j, _, d = map(int, line.split())
            verify((q - j) % 2 == 0 and q <= 36 and 0 < j <= 12, "index")
            m[(q > 12) + (q > 27)] += d
            z[q % 2] += d
    for k in range(2):
        z[k] = sum(h[2 - k : 13 : 2]) - z[k]
    verify(min(z) >= 0, "hidden")
    return m, z, h, D


def thermal(R, T):
    m, z, h, D = sizes()
    value = sum(
        n * (-arb(T * floor(R, key))).exp() for n, key in zip(m, ["gap", "gt12", "gt27"], strict=True)
    )
    offset = R * (Q(83997, 12500) - B * R)
    slope = (1 - R) / 4
    verify(2 * B * R <= Q(37, 4) + Q(83997, 12500) and 37 * slope > offset, "star")
    x = (-arb(3 * slope * T)).exp()
    verify(0 < x <= arb(1) / 10, "ratio")
    bulk = arb(D * 10**24)
    for coeff in reversed(h[13:]):
        bulk = x * bulk + coeff
    for n, q in [(z[1], 37), (z[0], 38), (bulk, 39)]:
        value += n * arb(T * (offset - q * slope)).exp()
    return value


def run():
    A = short_data()
    L = large_box()
    layers = recover(A)
    v = [x**j for j in range(7)]
    _, N, H, W = A
    last = values()["gap"][-1][0]
    print(
        "sixth Rayleigh", sign(x * form(W, v) - form(H, v) - B * x * x * form(N, v), last, "vacuum", 2)
    )
    print("R T gap ceil_thermal_x1e12")
    with (HERE / "trace_bound.txt").open() as f:
        for line in list(f)[2:]:
            a, b, *_ = line.split()
            R, T = exact(a), exact(b)
            print(R, T, floor(R, "gap"), (thermal(R, T) * 10**12).ceil().unique_fmpz(), flush=True)
    print("R T first_use early_floor_x1e12 late_floor_x1e12 periods gap")
    with (HERE / "table.csv").open() as f:
        for row in list(csv.reader(f))[1:]:
            R, T, u, w, e, s, g = map(exact, row)
            cells(A, L, layers, R, w, e, electric=electric)
            a, b, m, n, value = tests(R, e, u, T, s, thermal=thermal)
            verify(a > 0 and ((0 < g <= value and b > 0) or (g == 0 and b < 0)), ("sign", R))
            print(R, T, m, *[(q * 10**12).floor().unique_fmpz() for q in (a, b)], n, g, flush=True)


if __name__ == "__main__":
    run()
