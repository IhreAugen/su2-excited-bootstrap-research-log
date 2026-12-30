"""Full gradient, pressure, spectrum and heat audit. No optimizer required.
Optional --cube and --box take authenticated raw input folders from vertex
and multiplet replays. --only is for testing a single stage, not a full proof.
"""

import argparse
from pathlib import Path
import sys
import subprocess
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
Z = HERE.parent
V = Z / "vertex"
M = Z / "multiplet"


def run(name, *args, ref=None):
    print("checking", name, *args[1:2], flush=True)
    cmd = [sys.executable, "-BO", HERE / name, *args]
    if ref is None:
        subprocess.run(cmd, check=True)
        return
    out = subprocess.check_output(cmd, text=True)
    print(out, end="", flush=True)
    if out != (HERE / ref).read_text():
        raise ArithmeticError(("transcript", ref))


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--cube", type=Path)
    cli.add_argument("--box", type=Path)
    cli.add_argument("--only", choices=["pressure", "spectrum", "trace"])
    a = cli.parse_args()
    with TemporaryDirectory() as td:
        tmp = Path(td)
        if a.only in (None, "pressure"):
            run("octahedron.py", ref="octahedron.txt")
            c = a.cube or tmp
            if not a.cube:
                run(Z / "cube60/check.py", "--angles", "--keep", c / "C60")
                run(V / "tape.py", "C", c / "pc.txt")
            run(
                V / "histogram.py",
                "C",
                c / "C60/graph.txt.gz",
                c / "pc.txt",
                ref=V / "geometry.txt",
            )
            for key in ["primary", "alternate"]:
                run("cluster.py", c, key, ref=key + ".txt")
        if a.only in (None, "spectrum"):
            d = a.box or tmp
            if not a.box:
                run(Z / "window_a.py", d / "A41", "--angles")
                run(V / "tape.py", "A", d / "pa.txt")
            run(
                V / "histogram.py",
                "A",
                d / "A41/graph.txt",
                d / "pa.txt",
                ref=M / "geometry.txt",
            )
            for key in ["strip", "cross_strip"]:
                run(Z / (key + ".py"), ref=Z / (key + ".txt"))
            for key in ["weights", "condensed", "direct"]:
                run("box.py", d, key, tmp / "base.gz", ref=key + ".txt")
            for key in ["weights", "exact", "direct"]:
                run(
                    "column.py", d, key, tmp / "column.gz", ref="column_" + key + ".txt"
                )
        if a.only in (None, "trace"):
            run("temperature.py", "primary", ref="thermal.txt")
            run("temperature.py", "alternate", ref="cross_thermal.txt")
            run("times.py", ref="times.txt")
    print("PASS", a.only or "pressure, spectrum and trace")


if __name__ == "__main__":
    main()
