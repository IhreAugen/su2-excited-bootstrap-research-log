"""Verify the short-box application of the vertex pressure.
Upstream: vertex/replay.py. Use --raw for authenticated A41 geometry.
Every run rebuilds the angle list unless --cache DIR is given.
"""

import argparse
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from table import HERE, Z, V
from tape import verify


def run(script, *args, log=None):
    print("running", script.name, flush=True)
    cmd = [sys.executable, "-BO", script, *args]
    if log is None:
        subprocess.run(cmd, check=True)
        return
    out = subprocess.check_output(cmd, text=True)
    print(out, end="", flush=True)
    if out != log.read_text():
        raise ArithmeticError(("transcript", script, log))


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    group = cli.add_mutually_exclusive_group()
    group.add_argument(
        "--keep", type=Path, help="retain A41, pa.txt and pairs.gz in a new folder"
    )
    group.add_argument("--raw", type=Path, help="use A41 data produced by window_a.py")
    group.add_argument(
        "--cache", type=Path, help="use A41 and pa.txt from a previous --keep run"
    )
    args = cli.parse_args()
    with TemporaryDirectory() as tmp:
        work = args.keep or Path(tmp)
        if args.keep:
            work.mkdir()
        base = args.cache or work
        raw = args.raw or base / "A41"
        if not (args.cache or args.raw):
            run(Z / "window_a.py", raw, "--angles")
        tape = base / "pa.txt"
        if not args.cache:
            run(V / "tape.py", "A", tape)
        verify("A", tape)
        run(V / "histogram.py", "A", raw / "graph.txt", tape, log=HERE / "geometry.txt")
        for s in ("strip", "cross_strip"):
            run(Z / (s + ".py"), log=Z / (s + ".txt"))
        pairs = work / "pairs.gz"
        run(HERE / "angular_fit.py", raw, pairs, log=HERE / "generate.txt")
        run(
            HERE / "condensed.py",
            raw,
            tape,
            pairs,
            HERE / "credits.gz",
            log=HERE / "condensed.txt",
        )
        run(
            HERE / "direct.py",
            raw / "graph.txt",
            tape,
            pairs,
            HERE / "credits.gz",
            log=HERE / "direct.txt",
        )
        run(HERE / "times.py", log=HERE / "times.txt")
        print("PASS all eighteen comparisons, six traces and adjacent thresholds")


if __name__ == "__main__":
    main()
