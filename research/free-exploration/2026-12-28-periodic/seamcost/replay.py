"""Verify the pressure and time obstructions for the saved degrees."""

import argparse
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent


def run(name, *args):
    return subprocess.check_output([sys.executable, "-BO", HERE / f"{name}.py", *args])


def replay(opt):
    names = ["rates", "eleven"]
    if opt.alternate:
        names.extend(["entropy", "eleven_alt"])
    for key in names:
        out = run(key)
        if out != (HERE / f"{key}.txt").read_bytes():
            raise ArithmeticError((key, out.decode()))
        print("PASS", key, flush=True)
    for n in ("7", "8"):
        for key in ["barrier", "reverse"] if opt.alternate else ["barrier"]:
            out = run(key, n)
            if out != (HERE / f"{key}{n}.txt").read_bytes():
                raise ArithmeticError((key, n, out.decode()))
            print("PASS", key, n, flush=True)
        if opt.design:
            with TemporaryDirectory() as tmp:
                table = Path(tmp) / f"vectors{n}.csv"
                run("barrier", n, "--design", table)
                if table.read_bytes() != (HERE / table.name).read_bytes():
                    print("Different trial vectors also certified the requested intervals.")
                else:
                    print("PASS regenerated vectors", n, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--design", action="store_true")
    p.add_argument("--alternate", action="store_true")
    replay(p.parse_args())
