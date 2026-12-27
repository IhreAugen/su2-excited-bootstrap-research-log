"""Verify the same energy comparison with the rotated thresholds."""

import csv
import json
import sys
from fractions import Fraction as Q

from inputs5 import HERE, small, streams

ROT = HERE.parent / "rotations"
sys.path.insert(0, str(ROT))


def rational(stream):
    from bounds import cap, check_energy
    from sumgrams import guard
    from integer import verify, routes

    paths = routes()
    data = small()
    print("R T floor pivot norm trial difference (floors x1e12) delta_ceil_x1e12 gap")
    for row in csv.DictReader(stream):
        R, pen, eps, budget, g = map(Q, [row[s] for s in ("R", "loss", "eps", "budget", "gap")])
        k, T = int(row["k"]), int(row["T"])
        guard(0 < R <= Q(".57") and k == 5 and min(T, g, eps, pen, budget) > 0, "input")
        mins = check_energy(data, k, R, pen, eps)
        delta = Q(2, 3) * cap(R, T, eps)
        guard(0 < delta < budget, "thermal error")
        (path,) = [p for p in paths if Q(p["budget"]) == budget]
        verify(path)
        guard(g * T <= Q(path["gap"]), "gap")
        print(R, T, *(v * 10**12 // 1 for v in mins), -(-delta * 10**12 // 1), g)


def alternate(stream):
    from intervals import slab, large, test, bound, verify, exact
    from balls import audit

    paths = json.loads((ROT / "paths.json").read_text())
    data = slab(*streams(), 13)
    box = large()
    print("R subdivisions delta_ceil_x1e12 periods gap")
    for row in csv.DictReader(stream):
        R, pen, eps, t, s, g = map(exact, [row[a] for a in ("R", "loss", "eps", "T", "budget", "gap")])
        verify(0 < R <= exact(".57") and min(t, s, g, eps, pen) > 0 and row["k"] == "5", "parameters")
        intervals = test(data, box, R, 5, pen, eps)
        delta = 2 * bound(R, t, eps) / 3
        verify(delta < s, "delta")
        (path,) = [p for p in paths if exact(p["budget"]) == s]
        count = audit(path)
        verify(t * g <= exact(path["gap"]), "gap")
        print(R, *intervals, (delta * 10**12).ceil().unique_fmpz(), count, g)


if __name__ == "__main__":
    import argparse

    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--alternate", action="store_true")
    with (HERE / "rotated.csv").open() as f:
        (alternate if cli.parse_args().alternate else rational)(f)
