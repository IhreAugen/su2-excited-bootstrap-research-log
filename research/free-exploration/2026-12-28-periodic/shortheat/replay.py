"""Compare the short-time experiments against the saved transcripts."""

import argparse
from pathlib import Path
from subprocess import check_output
import sys

HERE = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--alternate", action="store_true", help="FLINT and Arb")
    parser.add_argument(
        "--ring", action="store_true", help="Also regenerate the ring via C++17 or Arb"
    )
    args = parser.parse_args()
    names = [
        ("cross_" if args.alternate else "") + s
        for s in ("orders", "tail", "peel", "surface")
    ]
    if args.ring:
        if args.alternate:
            table = check_output(
                [sys.executable, "-BO", "ring.py", "--generate"], cwd=HERE
            )
            if table != (HERE / "charge112.txt").read_bytes():
                raise ArithmeticError("charge table")
            print("PASS regenerated charge112.txt", len(table), "bytes")
        names.append("ring" if args.alternate else "ring_exact")
    for job in names:
        run = [sys.executable, "-BO" if args.alternate else "-BOS", job + ".py"]
        result = check_output(run, cwd=HERE)
        if result != (HERE / (job + ".txt")).read_bytes():
            raise ArithmeticError(f"Transcript mismatch in {job}")
        print("PASS", job, len(result), "bytes")


if __name__ == "__main__":
    main()
