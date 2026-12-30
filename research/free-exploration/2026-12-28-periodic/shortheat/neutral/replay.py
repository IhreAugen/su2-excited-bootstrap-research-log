"""Check the projection obstruction and both q=12 cuts.
A cached directory is the output of multiplet/replay.py --keep DIR.
"""

from pathlib import Path
import sys
import subprocess
import argparse
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
PY = [sys.executable, "-BO"]


def check(log, program, *args):
    print("running", log, flush=True)
    s = subprocess.check_output([*PY, HERE / program, *args], text=True)
    print(s, end="", flush=True)
    if (HERE / (log + ".txt")).read_text() != s:
        raise ArithmeticError(("comparison", log))


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--cache", type=Path)
    a = cli.parse_args()
    check("obstruction", "obstruction.py", "--alternate")
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        root = a.cache or work / "graphs"
        if a.cache is None:
            subprocess.run(
                [*PY, HERE.parent / "multiplet/replay.py", "--keep", root], check=True
            )
        pairs = work / "integer.gz"
        for phase in ("weights", "exact", "direct"):
            check(phase, "refine.py", root, phase, pairs)
        check("envelope", "envelope.py")
    print("PASS compression limits, two rank refinements and thresholds")


if __name__ == "__main__":
    main()
