"""Regenerate candidate barriers, then compare exact and independent acceptance."""

from pathlib import Path
from tempfile import TemporaryDirectory
import sys
import subprocess
import argparse

BASE = Path(__file__).resolve().parent


def run(name, *args):
    script = [sys.executable, "-BO" if name == "independent" else "-BOS", name + ".py", *args]
    answer = subprocess.check_output(script, cwd=BASE)
    if answer != (BASE / (name + ".txt")).read_bytes():
        raise ValueError(("different output", name, answer.decode()))
    print("reproduced", name, flush=True)


def main(full):
    with TemporaryDirectory() as root:
        path = Path(root) / "generated.csv"
        subprocess.run([sys.executable, "-BOS", "barriers.py", path], cwd=BASE, check=True)
        run("verify", path)
        if path.read_bytes() != (BASE / "barriers.csv").read_bytes():
            raise ValueError("generated barriers differ")
        print("input reproduced", flush=True)
        run("compare")
        run("controls")
        if full:
            run("independent", path)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--full",
        action="store_true",
        help="also evaluate the Haar integral and check barriers with Arb",
    )
    main(ap.parse_args().full)
