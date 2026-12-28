"""Recheck low ranks, geometry, pressure, thermal bounds, routes and counterexamples."""

import argparse
import csv
import gzip
from pathlib import Path
from tempfile import TemporaryDirectory
import sys
import subprocess

ROOT = Path(__file__).resolve().parent


def run(script, *args):
    return subprocess.check_output([sys.executable, "-BO", ROOT / (script + ".py"), *args])


def record(script, *args):
    output = run(script, *args)
    if output != (ROOT / (script + ".txt")).read_bytes():
        raise ValueError(script)
    print("PASS", script, flush=True)
    return [row.split() for row in output.decode().splitlines()]


def compare(a):
    record("orbit")
    record("fourth")
    rows = record("enclose")[1:]
    record("controls")
    if a.graph:
        record("direct", a.graph)
    if a.design:
        with TemporaryDirectory() as tmp:
            out = Path(tmp) / "new.gz"
            run("orbit", "--design", out)
            rerun = run("orbit", out)
            if len(rerun.splitlines()) != 3:
                raise ValueError("design")
            print(
                "PASS new integer rows, same weights",
                gzip.decompress(out.read_bytes()) == gzip.decompress((ROOT / "pairs.gz").read_bytes()),
                flush=True,
            )
        table = ROOT / "table.csv"
        with table.open() as f:
            rs = [row["R"] for row in csv.DictReader(f)]
        if run("enclose", "--design", *rs) != table.read_bytes():
            raise ValueError("table")
        print("PASS regenerated table", flush=True)
    if a.alternate:
        checked = record("interval")[2:]
        for x, y in zip(rows, checked, strict=True):
            if x[:2] + x[-4:-2] + x[-1:] != y[:4] + y[-1:]:
                raise ValueError("different margins", x[0])
        print("PASS independent early/late checks", len(rows), flush=True)
    if a.upstream:
        subprocess.run(
            [
                sys.executable,
                "-BO",
                ROOT.parent / "variance" / "replay.py",
                "--upstream",
                *(["--alternate"] if a.alternate else []),
            ],
            check=True,
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--graph", type=Path)
    for name in ["design", "upstream", "alternate"]:
        p.add_argument("--" + name, action="store_true")
    compare(p.parse_args())
