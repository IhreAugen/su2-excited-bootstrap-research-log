"""One command for the window enlargement. Python 3.13 and python-flint 0.9.0.
Without --cache DIR it builds both geometries and runs both highest-weight passes.
The older q=36 counted graph is checked against the archived elimination.
"""

import argparse
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from window_a import HERE, authenticate


def run(name, *args, expect=None):
    data = subprocess.check_output(
        [sys.executable, "-BO", HERE / name, *args], cwd=HERE
    )
    if expect:
        ref = (HERE / expect).read_bytes()
        if data != ref:
            sys.stdout.buffer.write(data)
            raise ArithmeticError(("different output", name, expect))
    else:
        sys.stdout.buffer.write(data)
    print("PASS", name, *args, flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    group = ap.add_mutually_exclusive_group()
    group.add_argument(
        "--keep",
        type=Path,
        help="full regeneration retaining the three graphs in a fresh folder",
    )
    group.add_argument(
        "--cache",
        type=Path,
        help="verified C60, A36 and A41 data; skip the geometry rebuilds",
    )
    args = ap.parse_args()
    with TemporaryDirectory() as tmp:
        root = (args.keep or args.cache or Path(tmp)).resolve()
        if args.keep:
            root.mkdir()
        if args.cache:
            run(
                "cube60/check.py",
                "--alternate",
                "--raw",
                root / "C60",
                expect="cube60/rows.txt",
            )
        else:
            run(
                "cube60/check.py",
                "--alternate",
                "--angles",
                "--keep",
                root / "C60",
                expect="cube60/full.txt",
            )
        for k in ("36", "41"):
            directory = root / ("A" + k)
            if not args.cache:
                run("window_a.py", directory, "--width", k, "--angles")
            authenticate(directory / "graph.txt", int(k))
            run("lift_rows.py", k, "--raw", directory, expect=f"lift_rows{k}.txt")
            run(
                "lift_direct.py",
                k,
                directory / "graph.txt",
                expect=f"lift_direct{k}.txt",
            )
    run("lift_heat.py", "--alternate", expect="lift_heat.txt")
    run("wall.py", "--alternate", expect="wall.txt")


if __name__ == "__main__":
    main()
