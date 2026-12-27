"""Rebuild input bounds before applying the same-box obstruction to the trial test."""

import argparse
from pathlib import Path
import subprocess
import sys

BASE = Path(__file__).resolve().parent


def run(where, name, check=False):
    path = BASE / where
    data = subprocess.check_output([sys.executable, "-BOS", name + ".py"], cwd=path)
    if check and data != (path / (name + ".txt")).read_bytes():
        raise ValueError(("archive mismatch", name))
    print("PASS", where, name, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--full", action="store_true", help="also regenerate the trial, ratio and spin-barrier inputs"
    )
    if p.parse_args().full:
        for d in ("face", "ratios", "entropy"):
            run("../" + d, "replay")
    for s in ("estimate", "independent"):
        run(".", s, True)
