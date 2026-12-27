"""Four-direction certificates with no use of a 2 x 2 x 2 torus."""

import argparse
from fractions import Fraction as Q
import json
from pathlib import Path
from math import prod
import sys

BASE = Path(__file__).resolve().parent
sys.path.insert(0, str(BASE.parent / "ratios"))
from check import demand, two, exponential, SCALE  # noqa: E402


def build(cap, gap, rounds):
    from design import build as generate

    route = generate(2, 3, cap, gap, rounds)
    first = route["coverage"].pop(0)
    demand(first[0] == first[1] == 2, "drop virtual size")
    return route


def verify(c):
    demand(c["start"] == 2 and c["finish"] == 3, "geometry")
    s, g = map(Q, (c["cap"], c["gap"]))
    demand(0 < s < 1 and g > 0, "parameters")
    x = [(2,) * 4, (3,) * 4]
    # Upper bounds on drops in log partition function / volume, with
    # unit of length T/2 for time. Index 0 is a scalar reference.
    F = [Q(0), s / 81]

    def cost(i, j):
        return (F[j] - F[i]) * prod(x[j])

    for k, (end, index, low, u) in enumerate(c["path"], 1):
        side = (k - 1) % 4
        y = x[k]
        demand(type(index) is int and 0 <= index < k and type(end) is int and end > y[side], "growth")
        t, b = map(Q, (low, u))
        p = Q(y[side], x[index][side])
        q = Q(end, y[side])
        demand(p > 1 and t > 0 and b > 0, "witness")
        if index == 0:
            # All transverse lengths in this comparison are physical and >=3.
            demand(min(y) >= 3, "virtual transverse")
        demand(cost(index, k) < two(t, p)[0], "incoming")
        demand(two(p * t, q)[1] < b, "outgoing")
        new = y[:side] + (end,) + y[side + 1 :]
        x.append(new)
        F.append(F[-1] + b / prod(new))
    n = len(x) - 8
    v = x[n]
    demand(n >= 1 and n % 4 == 1 and v[1] == v[2] == v[3], "end box")
    for k in range(7):
        step = k % 4
        y = x[n + k]
        demand(x[n + k + 1] == y[:step] + (2 * y[step],) + y[step + 1 :], "binary tail")
    M = max(cost(k, k + 4) for k in range(n, n + 4))
    demand(0 < M <= Q(1, 32) and 8 * M * SCALE < exponential(g * v[0] / 2)[0], "tail")
    last = 2
    for lo, hi, i, j in c["coverage"]:
        demand(all(type(t) is int for t in (lo, hi, i, j)) and 0 <= i < j < len(x), "indices")
        a, b = x[i], x[j]
        demand(
            last + 1 == lo <= hi and max(a[1:]) <= lo and hi <= min(b[1:]) and a[0] < b[0], "bracket"
        )
        demand((F[j] - F[i]) * hi**3 * b[0] < two(g * a[0] / 2, Q(b[0], a[0]))[0], "period")
        last = hi
    demand(last == v[-1] - 1, "finite end")
    return last - 2, M


def parameters():
    return [
        ("0.0001", "5.5", 8),
        ("0.0005", "3.8", 9),
        ("0.001", "3.0", 10),
        ("0.002", "2.25", 11),
        ("0.003", "1.8", 12),
        ("0.004", "1.4", 12),
        ("0.005", "1.1", 12),
        ("0.006", "0.85", 12),
        ("0.007", "0.6", 12),
        ("0.008", "0.375", 12),
        ("0.009", "0.10", 12),
    ]


def main(path, design=False):
    if design:
        book = [build(*row) for row in parameters()]
        with path.open("x") as stream:
            print(json.dumps(book, separators=(",", ":")), file=stream)
        return
    entries = json.loads(path.read_text())
    print("S Tm steps finite M_ceiling_times_1e40")
    for c, w in zip(entries, parameters(), strict=True):
        demand((c["cap"], c["gap"]) == w[:2], "parameter record")
        count, M = verify(c)
        print(c["cap"], c["gap"], len(c["path"]), count, -(-M * 10**40 // 1))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("paths", nargs="?", type=Path, default=BASE / "paths.json")
    ap.add_argument("--design", action="store_true")
    opt = ap.parse_args()
    main(opt.paths, opt.design)
