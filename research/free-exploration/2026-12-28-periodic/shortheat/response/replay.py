"""Full neutral C68 pressure, commutator and thermal replay.
--reuse DIR uses raw files that match all four digests.
--rows-only skips the two long geometry reconstructions after authentication.
--only summary checks the six-layer bound and heat accounting given the upstream certificates.
"""

from pathlib import Path
import argparse
import subprocess
import sys
from tempfile import TemporaryDirectory
from digests import verify

HERE = Path(__file__).resolve().parent
Z = HERE.parent


def run(name, *args, ref=None):
    print("run", name, *args, flush=True)
    out = subprocess.check_output(
        [sys.executable, "-BO", HERE / name, *args], text=True
    )
    if ref and out != (HERE / ref).read_text():
        raise ArithmeticError(("changed transcript", ref))
    print(out, end="", flush=True)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    g = cli.add_mutually_exclusive_group()
    g.add_argument("--keep", type=Path)
    g.add_argument("--reuse", type=Path)
    cli.add_argument("--rows-only", action="store_true")
    cli.add_argument("--only", choices=["pressure", "trace", "summary"])
    a = cli.parse_args()
    if a.rows_only and not a.reuse:
        cli.error("--rows-only needs --reuse")
    if a.only in (None, "pressure"):
        run(Z / "star/octahedron.py", ref=Z / "star/octahedron.txt")
        with TemporaryDirectory() as tmp:
            raw = (a.keep or a.reuse or Path(tmp) / "C68").resolve()
            if not a.reuse:
                run("geometry.py", "build", raw)
            verify(raw)
            if not a.rows_only:
                run("geometry.py", "compare", raw, ref="chk.txt")
                run(
                    Z / "vertex/histogram.py",
                    "C",
                    raw / "graph.txt.gz",
                    raw / "pc.txt",
                    ref="hist.txt",
                )
            for name in ("primary", "alternate"):
                run("cluster.py", raw, name, ref=f"{name}.txt")
    if a.only in (None, "trace"):
        run("temperature.py", "primary", ref="thermal.txt")
        run("temperature.py", "alternate", ref="cross_thermal.txt")
    if a.only in (None, "summary"):
        for key in ("strip", "cross_strip"):
            run(Z / (key + ".py"), ref=Z / (key + ".txt"))
        run("curvature.py", "--alternate", ref="curvature.txt")
        run("anchors.py", ref="anchors.txt")
    print("PASS", a.only or "pressure, trace and commutator")


if __name__ == "__main__":
    main()
