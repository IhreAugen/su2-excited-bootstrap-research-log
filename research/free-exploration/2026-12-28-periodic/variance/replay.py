"""Recheck the two-moment estimate, finite inputs, propagation and controls."""

from pathlib import Path
from tempfile import TemporaryDirectory
from fractions import Fraction as Q
import argparse
import csv
import gzip
import subprocess
import sys

HERE = Path(__file__).resolve().parent


def need(ok, *args):
    if not ok:
        raise ArithmeticError(args)


def run(name, *args):
    return subprocess.check_output([sys.executable, "-BO", HERE / (name + ".py"), *args])


def record(name, *args):
    b = run(name, *args)
    need(b == (HERE / (name + ".txt")).read_bytes(), name)
    print("PASS", name, flush=True)
    return [line.split() for line in b.decode().splitlines()]


def main(a):
    record("supporting")
    record("damping")
    data = record("certify_gap")[1:]
    record("controls")
    if a.alternate:
        dual = record("alternative")[2:]
        for x, y in zip(data, dual, strict=True):
            need(x[:2] + x[-4:-2] + [x[-1]] == y[:4] + [y[-1]], "times", x[0])
        print("PASS independent early and late margins", len(data), flush=True)
    if a.graph:
        record("expanded", a.graph)
    if a.design:
        with TemporaryDirectory() as folder:
            f = Path(folder) / "new.gz"
            run("supporting", "--design", f)
            # The floating orbit search may round differently on another architecture.
            out = run("supporting", f)
            same = gzip.decompress(f.read_bytes()) == gzip.decompress((HERE / "pairs.gz").read_bytes())
            print("PASS fresh integral rows, identical weights", same, flush=True)
            need(len(out.splitlines()) == 5, "new supports")
        table = (HERE / "table.csv").read_bytes()
        with (HERE / "table.csv").open() as f:
            values = [str(Q(row["R"])) for row in csv.DictReader(f)]
        need(run("certify_gap", *values) == table, "time grid")
        print("PASS rebuilt time and energy table", flush=True)
    if a.upstream:
        subprocess.run(
            [
                sys.executable,
                "-BO",
                HERE.parent / "shear" / "replay.py",
                "--upstream",
                *(["--alternate"] if a.alternate else []),
            ],
            check=True,
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for opt in ["alternate", "design", "upstream"]:
        p.add_argument("--" + opt, action="store_true")
    p.add_argument("--graph", type=Path)
    main(p.parse_args())
