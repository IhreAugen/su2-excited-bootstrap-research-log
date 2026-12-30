"""Compare the short-time experiments against the saved transcripts."""

import argparse
from pathlib import Path
from subprocess import check_output
import sys

HERE = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--alternate", action="store_true", help="FLINT and Arb")
    args = parser.parse_args()
    for name in ("orders", "tail", "peel", "surface"):
        job = ("cross_" if args.alternate else "") + name
        run = [sys.executable, "-BO" if args.alternate else "-BOS", job + ".py"]
        result = check_output(run, cwd=HERE)
        if result != (HERE / (job + ".txt")).read_bytes():
            raise ArithmeticError(f"Transcript mismatch in {job}")
        print("PASS", job, len(result), "bytes")


if __name__ == "__main__":
    main()
