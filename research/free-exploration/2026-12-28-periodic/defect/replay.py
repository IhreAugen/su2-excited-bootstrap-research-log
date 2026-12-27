"""Recompute the marked kernels and verify the exact winding coefficients."""

import argparse
import csv
from fractions import Fraction as Q
from pathlib import Path
import subprocess
import sys

BASE = Path(__file__).resolve().parent


def check(ok, where):
    if not ok:
        raise ArithmeticError(where)


def replay(module, args=(), lines=None):
    run = [sys.executable, "-BOS", module + ".py", *map(str, args)]
    actual = subprocess.check_output(run, cwd=BASE, text=True)
    expected = (BASE / (module + ".txt")).read_text()
    if lines is not None:
        expected = "".join(
            row
            for row in expected.splitlines(True)
            if row.startswith("group ") or int(row.split()[1]) in lines
        )
    check(actual == expected, module)
    print("regenerated", module, *args, flush=True)


def join_check():
    belt = {}
    for line in (BASE.parent / "belt.txt").read_text().splitlines()[1:]:
        n, _, value, *_ = line.split()
        belt[int(n)] = 2 * Q(value) / int(n)
    with (BASE.parent / "periods" / "pressure.csv").open() as src:
        rows = {(int(r["L"]), int(r["n"])): Q(r["difference"]) for r in csv.DictReader(src)}
    parts = {}
    for row in (BASE / "joins.txt").read_text().splitlines():
        name, n, z = row.split()
        if name != "group":
            key = int(n), name
            check(key not in parts, key)
            parts[key] = Q(z)
    sizes = range(3, 9)
    names = ("self", "adjacent", "side")
    check(set(parts) == {(L, n) for L in sizes for n in (*names, "total")}, "missing record")
    for L in sizes:
        d = parts[L, "total"]
        check(sum(parts[L, k] for k in names) == d < 0, L)
        b = belt[L]
        check(b > 0, L)
        if L <= 7:
            check(rows[L, 2 * L] == b, (L, "leading"))
        if L <= 6:
            check(rows[L, 2 * L + 2] == d, (L, "next"))
        print(L, "d ~", format(float(d), ".12g"), "d/(L b) ~", format(float(d / (L * b)), ".12g"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true", help="also regenerate L=5 through 8")
    full = parser.parse_args().full
    join_check()
    replay("spin_check")
    replay("symbols")
    replay("limit", [17])
    sizes = range(3, 9 if full else 5)
    replay("joins", sizes, sizes)
