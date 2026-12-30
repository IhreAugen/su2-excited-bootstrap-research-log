"""Replay the 2x3x3 thermal comparison after the C68 pressure and A44 rows.
--primary skips the second check. --discover also recovers all witnesses.
"""

import argparse
import gzip
import os
from pathlib import Path
import shlex
import subprocess
import sys
from tempfile import TemporaryDirectory

C = Path(__file__).resolve().parent


def run(prog, data=None):
    print("checking", Path(prog[0]).name, prog[-1] if len(prog) > 1 else "", flush=True)
    return subprocess.check_output(prog, input=data, cwd=C)


def python(src):
    return [sys.executable, "-BO", src + ".py"]


def same(x, y):
    if x != y:
        raise ArithmeticError("witness or transcript mismatch")


def discover():
    with TemporaryDirectory() as tmp:
        binary = str(Path(tmp) / "colour")
        subprocess.run(
            [
                *shlex.split(os.environ.get("CXX", "c++")),
                "-std=c++17",
                "-Wall",
                "-Wextra",
                "-Werror",
                "-O3",
                "colour.cpp",
                "-o",
                binary,
            ],
            cwd=C,
            check=True,
        )
        raw = run([binary], run(python("orbit")))
        same(raw, gzip.decompress((C / "masks.gz").read_bytes()))
        same(run(python("exchange"), raw), (C / "trees.txt").read_bytes())
    print("PASS search and explicit reconstruction", flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--discover", action="store_true")
    p.add_argument("--primary", action="store_true")
    a = p.parse_args()
    if a.discover:
        discover()
    jobs = ["corner_masks", "sums", "propagate"]
    if not a.primary:
        jobs.extend(["incidence", "alternate"])
    for name in jobs:
        raw = run(python(name))
        print(raw.decode(), end="", flush=True)
        same(raw, (C / (name + ".txt")).read_bytes())
    print("PASS", "primary" if a.primary else "both", "surface and trace checks")


if __name__ == "__main__":
    main()
