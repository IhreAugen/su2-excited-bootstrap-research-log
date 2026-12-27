"""Run the Gram and all-time exclusion tests with standard Python, then optionally rebuild both algorithms."""

from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess
import argparse
import sys

from seventh import HERE, guard, prepare, compare
from build import rebuild


def repeat(name):
    actual = subprocess.check_output([sys.executable, "-BO", HERE / (name + ".py")])
    guard(actual == (HERE / (name + ".txt")).read_bytes(), name)
    print("PASS", name, flush=True)


def main(opt):
    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        if opt.full:
            rebuild(root, 14, opt.sanitize)
        else:
            prepare(root)
        compare(root)
        print("PASS archived raw rows, regenerated both:", opt.full, flush=True)
        for name in ("seventh", "pressures", "restriction", "negative"):
            repeat(name)
        if opt.alternate:
            repeat("independent")
        if opt.design:
            for script, filename in [("propose", "windows"), ("pressures", "energies")]:
                destination = root / (filename + ".csv")
                subprocess.run(
                    [sys.executable, "-BO", HERE / (script + ".py"), destination], check=True
                )
                same = (HERE / (filename + ".csv")).read_bytes() == destination.read_bytes()
                print(script, "proposal bytes equal", same)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    for name in ["full", "alternate", "sanitize", "design"]:
        ap.add_argument("--" + name, action="store_true")
    opt = ap.parse_args()
    guard(opt.full or not opt.sanitize, "--sanitize requires --full")
    main(opt)
