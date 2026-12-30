"""Reproduce both calculations of the lifted short-box bounds."""

from pathlib import Path
import sys, subprocess

HERE = Path(__file__).resolve().parent


def main():
    for tag in ("axes", "orthogonal"):
        result = subprocess.check_output([sys.executable, "-BO", HERE / (tag + ".py")])
        if result != (HERE / (tag + ".txt")).read_bytes():
            print(result.decode(), flush=True)
            raise ArithmeticError(tag)
        print("PASS", tag, len(result), "bytes", flush=True)


if __name__ == "__main__":
    main()
