"""Recompute the magnetic C energy brackets, reusing only the published
cube2 signed-word integrals. No previous numerical search is required."""

from pathlib import Path
import sys, subprocess

HERE = Path(__file__).resolve().parent


def main():
    for tag in ("signs", "embeddings", "intervals", "derivatives"):
        result = subprocess.check_output([sys.executable, "-BO", HERE / (tag + ".py")])
        if result != (HERE / (tag + ".txt")).read_bytes():
            print(result.decode(), flush=True)
            raise ArithmeticError(tag)
        print("PASS", tag, len(result), "bytes", flush=True)


if __name__ == "__main__":
    main()
