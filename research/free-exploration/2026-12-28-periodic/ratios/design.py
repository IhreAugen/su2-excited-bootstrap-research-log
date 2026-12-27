"""Propose comparison paths and binary-spectrum witnesses, without using any interacting trace.

Logarithmic seed, terminal aspect ratio and desired numerical lower bounds
are parameters to test. Only the separate checkers certify an implication.
"""

from argparse import ArgumentParser
from fractions import Fraction as F
from math import exp, log, log1p, prod
from pathlib import Path
import json


def geometric(start, steps, q):
    return [round(start * q**k) for k in range(1, steps + 1) for _ in range(4)]


def irregular():
    # An integer schedule selected by the optional stochastic search, then
    # extended to a box with equal spatial sides. No heat-trace values.
    rows = [
        [15, 14, 16, 17],
        [16, 19, 20, 18],
        [26, 25, 23, 28],
        [30, 27, 35, 31],
        [36, 43, 41, 45],
        [54, 50, 51, 57],
        [55, 51, 67, 58],
        [72, 76, 77, 76],
        [73, 86, 82, 96],
        [110, 96, 129, 111],
        [134, 157, 155, 175],
        [221, 202, 253, 250],
        [251, 309, 298, 330],
        [425, 499, 499, 499],
    ]
    return [n for row in rows for n in row]


# a and b are actual spatial periods. Time is in units of T/a.
# The fourth column is a proposed bound on T times the gap.
TARGETS = (
    (6, 12, "0.041", "0.10", None),
    (6, 12, "0.034", "0.25", 12),
    (6, 12, "0.025", "0.70", 10),
    (6, 12, "0.0214", "0.95", 12),
    (6, 12, "0.021", "0.97", 10),
    (6, 12, "0.0203", "1", 10),
    (6, 7, "0.0008", "0.20", 12),
    (3, 4, "0.0039", "0.15", 12),
    (3, 5, "0.016", "0.08", 12),
    (3, 6, "0.036", "0.15", 12),
    (4, 5, "0.002", "0.25", 12),
    (4, 6, "0.009", "0.10", 12),
    (4, 8, "0.035", "0.17", 12),
)


def cost(t, p):
    """D_p for two weights 1 and exp(-t)."""
    return p * log1p(exp(-t)) - log1p(exp(-p * t))


def inverse(v, p):
    """Find the dimensionless energy t giving log defect v at stretch p."""
    if v <= 0 or v >= (p - 1) * log(2):
        return 0.0
    lo, hi = 0.0, -log(v / p) + 1
    for _ in range(55):
        mid = (lo + hi) / 2
        if cost(mid, p) < v:
            hi = mid
        else:
            lo = mid
    return lo


def extend(a, b, schedule, s):
    """Each history entry is the accumulated log loss from one earlier box."""
    points = [(a,) * 4, (b,) * 4]
    history = [s, 0.0]
    witness = []
    for n, to in enumerate(schedule):
        i = n % 4
        x = points[-1]
        growth = to / x[i]
        if growth <= 1:
            raise ValueError(("nonincreasing side", n, x, i, to))
        choices = []
        for j, y in enumerate(points):
            if y[i] == x[i]:
                continue
            p = x[i] / y[i]
            t = inverse(history[j], p)
            if t:
                choices.append((cost(p * t, growth), j, p, t))
        if not choices:
            raise ValueError(("no admissible predecessor", n, x))
        _, j, p, t = min(choices)
        # Keep the direction of rounding testable after decimal printing.
        lower = format(t * (1 - 1e-9), ".14g")
        upper = format(cost(p * float(lower), growth) * (1 + 1e-9), ".14g")
        witness.append([to, j, lower, upper])
        points.append(x[:i] + (to,) + x[i + 1 :])
        history = [growth * h + float(upper) for h in history] + [0.0]
    return points, witness


def defects(points, values):
    data = {}
    for i in range(len(points) - 1):
        d = 0.0
        for j in range(i + 1, len(points)):
            d = d * prod(points[j]) / prod(points[j - 1]) + values[j - 1]
            data[i, j] = d
    return data


def cover(points, loss, a, end):
    """Bracket each integer size below the final cube using one pair of earlier boxes."""
    first = a
    rows = []
    for last in sorted({min(end - 1, min(y[1:])) for y in points}):
        if first > last:
            continue
        choices = []
        for i, x in enumerate(points):
            if max(x[1:]) > first:
                break
            for j in range(i + 1, len(points)):
                y = points[j]
                if y[0] == x[0] or min(y[1:]) < last:
                    continue
                e = inverse(loss[i, j] * last**3 / prod(y[1:]), y[0] / x[0])
                choices.append((e * a / x[0], i, j))
        value, left, right = max(choices)
        rows.append([first, last, left, right])
        first = last + 1
    return rows


def build(a, b, seed, gap, steps):
    q = F(14, 10) if (a, b) == (3, 5) else F(13, 10)
    schedule = geometric(b, steps, q) if steps else irregular()
    for _ in range(7):
        schedule.append(schedule[-4] * 2)
    points, witness = extend(a, b, schedule, float(seed))
    loss = defects(points, [float(seed)] + [float(w[-1]) for w in witness])
    tail = len(points) - 8
    rows = cover(points, loss, a, points[tail][-1])
    m = max(loss[i, i + 4] for i in range(tail, tail + 4))
    print(a, b, seed, "proposed", gap, "rounds", tail // 4, "tail", points[tail], "M", format(m, ".6g"))
    return dict(start=a, finish=b, cap=seed, gap=gap, path=witness, coverage=rows)


def write(dest):
    proposals = [build(*row) for row in TARGETS]
    with dest.open("x") as out:
        print("[", file=out)
        for k, doc in enumerate(proposals):
            print("  {", file=out)
            for key, value in doc.items():
                line = "    " + json.dumps(key) + ": "
                if not isinstance(value, list):
                    print(line + json.dumps(value) + ",", file=out)
                else:
                    print(line + "[", file=out)
                    print(",\n".join("      " + json.dumps(v) for v in value), file=out)
                    print("    ]" + ("" if key == "coverage" else ","), file=out)
            print("  }" + ("" if k + 1 == len(proposals) else ","), file=out)
        print("]", file=out)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("destination", type=Path)
    write(parser.parse_args().destination)
