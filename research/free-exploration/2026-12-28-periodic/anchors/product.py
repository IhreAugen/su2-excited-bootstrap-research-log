"""Recompute both time tests, then check the propagated products and the finite periods."""

from functools import cache
from pathlib import Path
import csv
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "tiers"))
from blocks import (  # noqa: E402
    Q,
    arb,
    exact,
    verify,
    short_data,
    large_box,
    recover,
    cells,
    heat,
    route,
)


@cache
def entry(s):
    book = json.loads((HERE.parent / "separate" / "paths.json").read_text())
    (path,) = [p for p in book if exact(p["budget"]) == s]
    first = min(exact(t) for a, t, j, i, w in path["space"] if j < 0)
    verify(first >= Q(19, 10), "timing")
    return exact(path["start"]), exact(path["gap"]), first, route(path)


def tests(R, e, u, T, s, *, thermal=heat):
    x, g, first, n = entry(s)
    verify(0 < u <= T, "cooling")
    early = (arb(u * e) + 3 * thermal(R, u) / 2).exp()
    M = Q(19, 10) * T
    late = arb(M * e) + 3 * thermal(R, M) / 2
    verify(early - 1 < (-arb(x * u / T)).exp(), "early")
    a = (1 + (-arb(x * u / T)).exp()).log() - early.log()
    b = arb(s * 19 / 10) - late
    return a, b, first, n, g / T


def run():
    A, B = short_data(), large_box()
    layers = recover(A)
    print("R T first floors_x1e12 (early late) periods gap")
    with (HERE / "table.csv").open() as f:
        for row in csv.DictReader(f):
            R, T, u, w, e, s, g = [
                exact(row[k]) for k in ("R", "T", "early", "loss", "eps", "budget", "gap")
            ]
            verify(min(R, T, u, w, e, s) > 0, "parameters")
            cells(A, B, layers, R, w, e)
            a, b, m, n, gap = tests(R, e, u, T, s)
            verify((b > 0 and 0 < g <= gap) or (g == 0 and b < 0), "late")
            print(R, T, m, *[(h * 10**12).floor().unique_fmpz() for h in (a, b)], n, g, flush=True)


if __name__ == "__main__":
    run()
