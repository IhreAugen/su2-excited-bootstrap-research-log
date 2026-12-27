"""Rebuild the wrapped pressure data and compare exact outputs.
Without --full use the archived geometry and the common word coefficients.
"""

import argparse
from collections import defaultdict
from fractions import Fraction
import gzip
import os
from pathlib import Path
import shlex
import subprocess
import sys

import compute
import sums

HERE = Path(__file__).resolve().parent
DATA = ("pressure.in", "lifts.csv", "shapes.csv", "weights.csv")


def compare(a, b):
    if a.read_bytes() != b.read_bytes():
        raise ArithmeticError(("different files", a, b))


def archive(name, path, restore):
    data = gzip.decompress((HERE / (name + ".gz")).read_bytes())
    if restore:
        with path.open("xb") as f:
            f.write(data)
    if path.read_bytes() != data:
        raise ArithmeticError(("archived data changed", name))


def save(work, name, args):
    path = work / name
    with path.open("xb") as f:
        subprocess.run([sys.executable, "-BOS", *args], stdout=f, check=True)
    return path


def check_sheet(work, lengths):
    path = save(work, "sheet.txt", [HERE / "sheet.py", *map(str, lengths)])

    def exact_rows(p):
        return [line.split()[:5] for line in p.read_text().splitlines()[1:]]

    if exact_rows(path) != exact_rows(HERE / "sheet.txt")[: len(lengths)]:
        raise ArithmeticError("sheet coefficients")
    print("sheet coefficients verified at", list(lengths), flush=True)


def geometry(work):
    path = save(work, "wind.txt", [HERE / "wind.py", work])
    compare(path, HERE / "wind.txt")
    cxx = shlex.split(os.environ.get("CXX", "c++"))
    exe = work / "closed"
    subprocess.run(
        [*cxx, "-O3", "-std=c++17", "-Wall", "-Wextra", HERE / "closed.cpp", "-o", exe], check=True
    )
    with (work / "closed.log").open("xb") as f:
        subprocess.run([exe, work / "physical.dat"], stderr=f, check=True)
    path = save(work, "orbit_audit.txt", [HERE / "orbit_audit.py", work])
    compare(path, HERE / "orbit_audit.txt")
    print(path.read_text().splitlines()[-1], flush=True)


def sanitize(work):
    sub = work / "sanitizer"
    sub.mkdir()
    words = defaultdict(list)
    for line in (work / "pressure.in").read_bytes().splitlines(keepends=True):
        words[int(line.split()[2])].append(line)
    sample = [
        line
        for n, q in words.items()
        for k, line in enumerate(q)
        if n % 2 or k in (0, len(q) // 2, len(q) - 1)
    ]
    feed = sub / "pressure.in"
    feed.write_bytes(b"".join(sample))
    for method in ("moments", "route"):
        compute.build(sub, method, sanitize=True)
        compute.execute(sub, method, feed, sub / (method + ".out"))
    compare(sub / "route.out", sub / "moments.out")
    ids = [int(line.split()[0]) for line in sample]
    data = (work / "route.out").read_bytes().splitlines(keepends=True)
    reference = list(map(int, (HERE / "sanitizer.txt").read_text().splitlines()[-1].split()[2:]))
    if ids != reference or b"".join(data[i] for i in ids) != (sub / "route.out").read_bytes():
        raise ArithmeticError("instrumented sample")
    print("instrumented sample matches", len(ids), flush=True)


def main(work, full, extra):
    if work.exists() and any(work.iterdir()):
        raise ValueError("choose a fresh output folder")
    work.mkdir(parents=True, exist_ok=True)
    if full:
        geometry(work)
    for name in DATA:
        archive(name, work / name, not full)
    if full:
        for method in ("route", "moments"):
            compute.build(work, method)
            compute.execute(work, method, work / "pressure.in", work / (method + ".out"))
        compare(work / "moments.out", work / "route.out")
        print("two fresh energy calculations agree", flush=True)
    else:
        print("reusing archived geometry and energies", flush=True)
    archive("coefficients.txt", work / "route.out", not full)
    diff = sums.coefficients(work)
    compare(work / "pressure.csv", HERE / "pressure.csv")
    check_sheet(work, range(2, 6 if full else 5))
    sums.audit(work, diff, HERE.parent / "belt.txt")
    for line in (work / "pressure.csv").read_text().splitlines()[1:]:
        data = line.split(",")
        if Fraction(data[4]) - Fraction(data[5]) != Fraction(data[6]):
            raise ArithmeticError("large-box subtraction")
    if extra:
        sanitize(work)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    parser.add_argument("--full", action="store_true")
    parser.add_argument("--sanitize", action="store_true")
    opt = parser.parse_args()
    main(opt.work.resolve(), opt.full, opt.sanitize)
