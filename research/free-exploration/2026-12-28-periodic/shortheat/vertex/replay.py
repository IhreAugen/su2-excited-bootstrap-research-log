"""Rebuild the pressure, the angular tapes and four thermal bounds.

Pass --keep DIR to retain raw data in a new directory or --cache DIR to use
the same data with digest checks. The exact proof never runs the optimizer.
"""

from argparse import ArgumentParser
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from tape import verify

HERE = Path(__file__).resolve().parent
PY = [sys.executable, "-BO"]


def run(program, *args, log=None):
    print("running", Path(program).name, flush=True)
    cmd = [*PY, HERE / program, *args]
    if log is None:
        subprocess.run(cmd, check=True)
        return
    result = subprocess.check_output(cmd, text=True)
    print(result, end="", flush=True)
    if result != (HERE / log).read_text():
        raise ArithmeticError(("transcript", log))


def main():
    cli = ArgumentParser(description=__doc__)
    group = cli.add_mutually_exclusive_group()
    group.add_argument("--keep", type=Path)
    group.add_argument("--cache", type=Path)
    args = cli.parse_args()
    with TemporaryDirectory() as tmp:
        root = args.cache or args.keep or Path(tmp)
        if args.keep:
            root.mkdir()
        c = root / "C60"
        tape = root / "pc.txt"
        run(
            "../cube60/check.py",
            "--alternate",
            "--angles",
            "--raw" if args.cache else "--keep",
            c,
        )
        if not args.cache:
            run("tape.py", "C", tape)
        verify("C", tape)
        run("histogram.py", "C", c / "graph.txt.gz", tape, log="geometry.txt")
        run("exact.py", c, tape, HERE / "1127", log="primary.txt")
        run("cross_blocks.py", c, tape, HERE / "1127", log="alternate.txt")
        run("thermal.py", log="thermal.txt")
        run("cross_thermal.py", log="cross_thermal.txt")
        print("PASS pressure, two angular proofs and four thermal pairs")


if __name__ == "__main__":
    main()
