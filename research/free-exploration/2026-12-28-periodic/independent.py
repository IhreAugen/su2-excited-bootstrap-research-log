"""Audit the scalar bounds by integer inequalities and integrate cycles by positive events.

This module imports neither the endpoint expansion nor the scalar iteration.
"""

import argparse
import csv
from collections import defaultdict
from fractions import Fraction
from pathlib import Path


def check_grid(rows):
    """The only input of this check is the sequence of integers in the CSV."""
    paths = defaultdict(list)
    scale = 10**18
    for seed, j, x in rows:
        if int(j) != len(paths[seed]):
            raise ValueError("missing, duplicated or out-of-order step")
        paths[seed].append(int(x))

    def rounded(z, top, bottom):
        if bottom <= 0 or not z - 1 <= (scale * top) // bottom <= z:
            raise ArithmeticError("invalid magnitude")
        if not (z - 1) * bottom < scale * top <= z * bottom:
            raise ArithmeticError("not an upward rounding to one grid unit")

    for seed, y in paths.items():
        p, q = map(int, seed.split("/"))
        if not 0 < p < q or min(y) < 0 or max(y) * 2 > scale or len(y) < 4 or len(y) % 4:
            raise ArithmeticError("early-scale coverage")
        rounded(y[0], p, q - p)
        for i, z in enumerate(y[1:], 1):
            if i < 4:
                v = y[i - 1]
                top = 2 * (scale + v) ** 2
                bottom = 2 * scale**2 - v**2
            else:
                top = (2 * scale**2) ** 15
                bottom = 1
                for j in range(4):
                    bottom *= (2 * scale**2 - y[i - 1 - j] ** 2) ** (2**j)
            rounded(z + scale, top, bottom)
        if max(y[-4:]) * 16 > scale:
            raise ArithmeticError("no quadratic regime")
    return {seed: len(y) // 4 - 1 for seed, y in paths.items()}


def verify_csv(path):
    with path.open() as stream:
        rows = list(csv.reader(stream))[1:]
    cert = check_grid(rows)
    if len(cert) != 4:
        raise ArithmeticError("unexpected number of examples")
    # Explicitly exercise the failure paths even under python -O.
    for cut in [0, 1, 2, 6, len(rows) - 1]:
        bad = [row[:] for row in rows]
        bad[cut][2] = str(int(bad[cut][2]) - 1)
        try:
            check_grid(bad)
        except ArithmeticError:
            continue
        raise ArithmeticError("tampered grid accepted")
    return len(rows), cert


def marks(n):
    """Positive independent integration via f = (3/4) exp(-t/2) * 1 * exp(3t/2).

    Event times consist of starts, two marks on every occupied edge, and ends.
    Each layer integrates one inter-event waiting time, then adds every legal event.
    Bits record starts, ends, first marks and second marks. Edge i joins i-1 and i.
    """
    if n < 3:
        raise ValueError(n)
    bits = [1 << i for i in range(n)]
    mask = (1 << n) - 1

    def rot(bits):
        return (bits >> 1) | ((bits & 1) << (n - 1))

    def back(bits):
        return ((bits << 1) & mask) | (bits >> (n - 1))

    layer = {(1, 0, 0, 0): Fraction(n, 4**n)}
    visits = 0
    for _ in range(4 * n - 1):
        nxt = defaultdict(Fraction)
        visits += len(layer)
        for (starts, ends, first, second), mass in layer.items():
            active = starts ^ ends
            common = active & back(active)
            cost2 = (
                6 * active.bit_count()
                + (common & ~first).bit_count()
                - 3 * (common & second).bit_count()
            )
            if cost2 <= 0 or mass <= 0:
                raise ArithmeticError("nonpositive weight or rate")
            step = 2 * mass / cost2
            available = active & second & rot(second)
            for b in bits:
                if not starts & b:
                    nxt[starts | b, ends, first, second] += step
                if available & b:
                    nxt[starts, ends | b, first, second] += step
                if common & b and not first & b:
                    nxt[starts, ends, first | b, second] += 3 * step / 4
                if common & b and first & b and not second & b:
                    nxt[starts, ends, first, second | b] += step
        layer = nxt
    if list(layer) != [(mask,) * 4]:
        raise ArithmeticError("endpoint check")
    return layer[(mask,) * 4], visits + 1


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("L", nargs="*", type=int, default=range(3, 9))
    args = ap.parse_args()
    rows, cert = verify_csv(Path(__file__).with_name("bounds.csv"))
    print("grid:", rows, "rows verified; 5 downward mutations rejected; rounds", cert, flush=True)
    print("L  states  B_L", flush=True)
    for n in args.L:
        b, size = marks(n)
        print(n, size, b, flush=True)
