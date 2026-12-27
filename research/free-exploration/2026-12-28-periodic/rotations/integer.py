"""Rational envelopes for the short-precursor theorem with spatial permutations."""

from pathlib import Path
from fractions import Fraction as Q
from math import prod
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "ratios"))
from check import demand, exponential, two, SCALE  # noqa:E402


def verify(row):
    s, g = Q(row["budget"]), Q(row["gap"])
    a = row["initial"]
    demand(type(a) is int and a > 100 and s > 0 and g > 0, "parameters")
    # Index 0 only supplies a density ceiling. Its three 2s are lower-length choices.
    boxes = [(100, 2, 2, 2), (a, 3, 3, 3)]
    drops = [Q(0), s / 2700]
    switched = 0
    for k, (i, m, j, lower, upper) in enumerate(row["path"], 1):
        demand(all(type(u) is int for u in (i, m, j)) and 0 <= i < 4 and 0 <= j < k, "input")
        x = boxes[k]
        old = boxes[j]
        pmin = min(old[1:]) if i else old[0]
        demand(pmin < x[i] < m, "lengths")
        if i and j:
            demand(max(old[1:]) <= min(x[1:]), ("transverse fit", k))
        if pmin < old[i]:
            switched += 1
        ratio = Q(x[i], pmin)
        step = Q(m, x[i])
        t, b = map(Q, (lower, upper))
        demand(t > 0 and b > 0, "witness")
        fee = (drops[-1] - drops[j]) * prod(x)
        demand(fee < two(t, ratio)[0], ("incoming", k))
        demand(two(t * ratio, step)[1] < b, ("outgoing", k))
        y = x[:i] + (m,) + x[i + 1 :]
        boxes.append(y)
        drops.append(drops[-1] + b / prod(y))
    tail = len(boxes) - 8
    demand(tail >= 1, "tail")
    t, h, w, d = boxes[tail]
    demand(h == w == d, "cube")
    # The order of the last seven steps must repeat with period four.
    for j in range(tail, tail + 4):
        demand(boxes[j + 4] == tuple(2 * q for q in boxes[j]), "doubling")
    M = max(prod(boxes[j + 4]) * (drops[j + 4] - drops[j]) for j in range(tail, tail + 4))
    demand(0 < M <= Q(1, 32) and 8 * M * SCALE < exponential(g * t / 100)[0], "rate")
    last = 2
    for lo, hi, i, j in row["cover"]:
        demand(all(type(u) is int for u in (lo, hi, i, j)) and 0 <= i < j < len(boxes), "indices")
        x, y = boxes[i], boxes[j]
        demand(lo == last + 1 and max(x[1:]) <= lo <= hi <= min(y[1:]) and x[0] < y[0], "interval")
        demand((drops[j] - drops[i]) * hi**3 * y[0] < two(g * x[0] / 100, Q(y[0], x[0]))[0], "coverage")
        last = hi
    demand(last == h - 1, "tail start")
    return switched, h, M


def routes():
    return json.loads((HERE / "paths.json").read_text())


if __name__ == "__main__":
    print("budget Tm steps rotations H Mceil_x1e35")
    for row in routes():
        used, h, M = verify(row)
        print(row["budget"], row["gap"], len(row["path"]), used, h, -(-M * 10**35 // 1))
