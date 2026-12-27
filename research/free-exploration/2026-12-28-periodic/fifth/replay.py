"""Verify the extension from degree 11 to 13 and the five-column comparison."""

from tempfile import TemporaryDirectory
from pathlib import Path
import argparse
import sys
import subprocess

from inputs5 import HERE, SHORT, frozen


def check(value, detail):
    if not value:
        raise ArithmeticError(detail)


def words(work, full, sanitize):
    # Geometry-only mode uses precisely the two enumeration checks from the slab.
    if full:
        cmd = [sys.executable, "-BOS", SHORT / "rebuild.py", work, "--cut", "13"]
        if sanitize:
            cmd += ["--sanitize"]
        subprocess.run(cmd, check=True)
        for method in ("marginals", "resolvent"):
            check((work / (method + ".out")).read_bytes() == frozen("connected"), method)
    else:
        subprocess.run(
            [
                sys.executable,
                "-BOS",
                "-c",
                "from rebuild import geometry; from pathlib import Path; import sys; geometry(Path(sys.argv[1]),13,sys.argv[2]=='1')",
                work,
                str(int(sanitize)),
            ],
            cwd=SHORT,
            check=True,
        )
    for src in ("reps", "weights.csv", "feed.in"):
        check((work / src).read_bytes() == frozen(src), src)
    print("PASS geometry and signed multiplicities", flush=True)


def verify(script, log, *args, flint=False):
    result = subprocess.check_output([sys.executable, "-BO" if flint else "-BOS", HERE / script, *args])
    check(result == (HERE / log).read_bytes(), log)
    print("PASS", log, flush=True)


def main(opt):
    if opt.geometry or opt.full:
        with TemporaryDirectory() as d:
            words(Path(d), opt.full, opt.sanitize)
    elif opt.sanitize:
        raise ValueError("--sanitize requires --geometry or --full")
    verify("report.py", "gram.txt", "--gram")
    verify("report.py", "check.txt")
    verify("negative.py", "negative.txt")
    verify("stronger.py", "rotated.txt")
    if opt.alternate or opt.full:
        verify("alternate5.py", "intervals.txt", flint=True)
        verify("stronger.py", "balls.txt", "--alternate", flint=True)
    print("PASS full physical gap, energy and heat bounds. Rebuilt kernels:", opt.full)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--geometry", action="store_true")
    parser.add_argument("--alternate", action="store_true")
    parser.add_argument("--full", action="store_true")
    parser.add_argument("--sanitize", action="store_true")
    main(parser.parse_args())
