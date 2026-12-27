"""Verify all rational comparisons. Route design has a separate, optional entry point."""

import argparse
import csv
import json
from math import ceil
from pathlib import Path
from energy import Q, HERE, guard, verify
import shells
from assemble import read
from check import verify as path_check


def entries():
    with (HERE / "entries.csv").open() as f:
        return list(csv.DictReader(f))


def propose(dest):
    from design import build

    rows = [build(3, 4, c["S"], c["Tgap"], int(c["rounds"])) for c in entries()]
    with dest.open("x") as f:
        print(json.dumps(rows, separators=(",", ":")), file=f)


def verify_row(values, entry, route, cut=13):
    R, loss, a7, eps, mu, T, S, g = map(
        Q, (entry[k] for k in ("R", "loss", "a7", "eps", "mu", "T", "S", "Tgap"))
    )
    guard(R > 0 and mu > 0 and T > 0, "parameters")
    margins = verify(values, R, loss, a7, eps, cut)
    diag = shells.verify(R, mu, R / 5, R * Q(9, 50))
    _, _, bound = shells.trace(R, mu, T, eps)
    guard(bound < S, ("heat", float(bound)))
    guard(
        route["start"] == 3 and route["finish"] == 4 and Q(route["cap"]) == S and Q(route["gap"]) == g,
        "route",
    )
    path_check(route)
    return [
        R,
        *(a * 10**10 // 1 for a in margins[:4]),
        margins[4] * 10**15 // 1,
        *(a * 10**10 // 1 for a in diag),
        ceil(bound * 10**12),
        g / T,
    ]


def verify_all(values, book, cut=13):
    print("R floor dual norm trial compare line face higher S m")
    print("lower units 1e-10 except 1e-15 compare, upper 1e-12 for S, exact R and m")
    for entry, route in zip(entries(), book, strict=True):
        print(*verify_row(values, entry, route, cut), flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("directory", type=Path)
    ap.add_argument("--design", action="store_true")
    arg = ap.parse_args()
    if arg.design:
        propose(arg.directory / "paths.json")
    else:
        verify_all(read(arg.directory, 13), json.loads((HERE / "paths.json").read_text()))
