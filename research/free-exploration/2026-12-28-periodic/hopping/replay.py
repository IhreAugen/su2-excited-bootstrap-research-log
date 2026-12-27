"""Reproduce the walking, crossover and rate certificates. --full also rebuilds the finite word tests."""

import argparse
import subprocess
import sys
from tempfile import TemporaryDirectory
from pathlib import Path

BASE = Path(__file__).resolve().parent


def compare(name, raw):
    if raw != (BASE / name).read_bytes():
        raise ValueError(("output differs", name, raw.decode()))
    print("reproduced", name, flush=True)


def compute(name, *args):
    return subprocess.check_output([sys.executable, "-BO", name + ".py", *args], cwd=BASE)


def run(full):
    for name in ("returns", "minimum", "unit"):
        compare(name + ".txt", compute(name))
    if full:
        with TemporaryDirectory() as path:
            work = Path(path)
            raw = compute("bent", work)
            timings = [
                r
                for r in raw.splitlines(True)
                if r.startswith((b"route seconds ", b"moments seconds "))
            ]
            if len(timings) != 2:
                raise ValueError(("timing format", raw))
            compare("bent.txt", b"".join(r for r in raw.splitlines(True) if r not in timings))
            compare("physical.in", (work / "pressure.in").read_bytes())
            for program in ("route", "moments"):
                compare("coefficients.txt", (work / (program + ".out")).read_bytes())


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--full", action="store_true", help="also compile and run both word methods")
    run(ap.parse_args().full)
