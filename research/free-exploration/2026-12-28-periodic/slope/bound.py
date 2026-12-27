"""Kinetic support with zero intercept on neutral nonconstant states."""

from fractions import Fraction as Q
from pathlib import Path
import json
import argparse
import sys

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / "projections"
sys.path.insert(0, str(SOURCE))
from graph import FLOOR, shift, margins  # noqa:E402
from basis import check  # noqa:E402
from classes import classify  # noqa:E402
from combine import Catalog  # noqa:E402

GRID = tuple(Q(v, 100) for v in (40, 45, 50, 55, 57))
ALPHA = Q(78, 1000)
COST = Q(1, 20)


def slope(r, interpolate=True):
    check(GRID[0] <= r <= GRID[-1], "radius")
    _, k, d = shift(r)
    deficit = COST + (Q(3, 1000) if interpolate else 0)
    return k - (d + deficit) / 6


def make(book):
    rows = classify(book)
    values = []
    print("R slope directions iterations largest weight min_margin_floor_1e10")
    for r in GRID:
        support = slope(r, False)
        w = [0] * len(rows.ids)
        res = margins(rows, r, 0, Q(), support, ALPHA, witness=w)
        print(r, support, *res)
        sparse = [z for i, z in enumerate(w) if book.labels[i][0] == 0]
        check(all(i > 0 for i in sparse) and len(sparse) == 849, "weights")
        values.append([str(r), sparse])
    for lo, hi in zip(GRID, GRID[1:]):
        check(FLOOR * (hi - lo) ** 2 / 4 <= Q(3, 1000), "interpolation")
    check(slope(GRID[-1]) > 0 and 3 * (1 - slope(GRID[0])) > FLOOR * GRID[-1] ** 2, "positivity")
    return values


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("catalog", type=Path)
    cli.add_argument("--write", type=Path)
    opt = cli.parse_args()
    values = make(Catalog.load(opt.catalog))
    if opt.write:
        with opt.write.open("x") as stream:
            print(json.dumps(values, separators=(",", ":")), file=stream)
    else:
        check(values == json.loads((HERE / "weights.json").read_text()), "reconstruction")
