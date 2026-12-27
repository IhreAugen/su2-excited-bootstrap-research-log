"""Verify the five inequalities in a fresh process and compare all stored outputs."""

from pathlib import Path
import argparse
import subprocess
import sys
from fractions import Fraction as Q
import csv

HERE = Path(__file__).resolve().parent


def repeat(file, expected=None):
    data = subprocess.check_output([sys.executable, "-BO", HERE / (file + ".py")])
    if expected and data != (HERE / expected).read_bytes():
        raise ValueError(file)
    print("PASS", file, flush=True)
    return data


def main(opt):
    repeat("uniform", "uniform.txt")
    repeat("negative", "negative.txt")
    if opt.alternate:
        repeat("audit_half", "audit.txt")
        primary = [s.split() for s in (HERE / "uniform.txt").read_text().splitlines()[1:]]
        other = [s.split() for s in (HERE / "audit.txt").read_text().splitlines()[2:]]
        for x, y in zip(primary, other, strict=True):
            if x[:2] != y[:2] or x[-2:] != [y[-3], y[-1]]:
                raise ValueError((x, y))
    if opt.design:
        text = repeat("propose").decode("ascii").splitlines()
        table = [
            [Q(a[i]) for i in (0, 3, 1, 2, 4, 5)] for a in (row.split() for row in text) if Q(a[4]) > 0
        ]
        actual = [list(map(Q, row)) for row in list(csv.reader((HERE / "table.csv").open()))[1:]]
        if table != actual:
            raise ValueError("design")
    if opt.graph:
        subprocess.run(
            [sys.executable, "-BO", HERE.parent / "recouple" / "replay.py", "--full"], check=True
        )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    for a in ("alternate", "design", "graph"):
        ap.add_argument("--" + a, action="store_true")
    main(ap.parse_args())
