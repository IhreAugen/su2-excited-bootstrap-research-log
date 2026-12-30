"""Reproduce paired transfer bounds from the two implementations."""

from pathlib import Path
import sys, subprocess

HERE = Path(__file__).resolve().parent


def main():
    arrays = []
    for tag in ("magnet", "paircheck"):
        result = subprocess.check_output([sys.executable, "-BO", HERE / (tag + ".py")])
        if result != (HERE / (tag + ".txt")).read_bytes():
            print(result.decode(), flush=True)
            raise ArithmeticError(tag)
        print("PASS", tag, len(result), "bytes", flush=True)
        rows = result.decode().splitlines()
        arrays.append(
            (
                [row.split()[-2:] for row in rows if row.startswith("direct ")],
                [row.split()[-1] for row in rows if "pressure" in row],
            )
        )
    if arrays[0] != arrays[1] or tuple(map(len, arrays[0])) != (15, 3):
        raise ArithmeticError("rounded direct bounds")
    print("PASS 30 rounded direct bounds and three vacuum endpoints")


if __name__ == "__main__":
    main()
