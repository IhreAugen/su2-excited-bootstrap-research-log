"""Replay q<=44 on the original 2 x 3 x 3 box.
Run serially. The default includes the independent global reconstruction.
--reuse points to a directory created by --keep. --rows-only trusts the
archived geometry hashes but still checks both exact row proofs.
"""

import argparse
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from table import HERE, WIDTH, Z, need
from split import SECTORS, split
from inventory import inventory
from tape_build import build
from window_a import LOW, compile_and_run, once


def run(script, *args, ref=None):
    print("checking", script, *args[1:2], flush=True)
    v = subprocess.check_output(
        [sys.executable, "-BO", HERE / script, *args], text=True
    )
    print(v, end="", flush=True)
    if ref is not None:
        need((HERE / ref).read_text() == v, "transcript", ref)


def make(root, tmp):
    root.mkdir()
    compile_and_run(tmp, root, WIDTH)
    split(root)
    angles = build(tmp)
    code = once((LOW / "condense.py").read_text(), "CUT = 36", f"CUT = {WIDTH}")
    path = tmp / "eliminate.py"
    path.write_text(code)
    for s in SECTORS:
        d = root / str(s)
        with (d / "graph.txt").open("rb") as g, (d / "pa.txt").open("xb") as a:
            subprocess.run([angles, str(s)], check=True, stdin=g, stdout=a)
        run(path, d / "graph.txt", d / "low.gz")


def geometry(root):
    run("full.py", root, ref="full.txt")
    run("restore.py", root, ref="restore.txt")
    for s in SECTORS:
        run("angles.py", root / str(s), ref=f"{s}/angles.txt")


def rows(root, tmp, which):
    for name in ("strip", "cross_strip"):
        run(Z / (name + ".py"), ref=Z / (name + ".txt"))
    for s in which:
        bank = HERE / str(s)
        dest = tmp / f"pairs-{s}.gz"
        for mode in ("weights", "condensed", "direct"):
            run("box.py", root / str(s), mode, dest, bank, ref=bank / (mode + ".txt"))
    for name in ("vacuum_bound", "obstruction"):
        run(name + ".py", "--alternate", ref=name + ".txt")
    run("times.py", ref="times.txt")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    io = p.add_mutually_exclusive_group()
    io.add_argument("--keep", type=Path)
    io.add_argument("--reuse", type=Path)
    how = p.add_mutually_exclusive_group()
    how.add_argument("--rows-only", action="store_true")
    how.add_argument("--geometry-only", action="store_true")
    p.add_argument("--sector", type=int, choices=SECTORS)
    a = p.parse_args()
    if a.rows_only and not a.reuse:
        p.error("--rows-only requires --reuse")
    if a.geometry_only and a.sector is not None:
        p.error("geometry is global")
    with TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        root = (a.keep or a.reuse or tmp / "A44").resolve()
        if not a.reuse:
            make(root, tmp)
        need(
            inventory(root) == json.loads((HERE / "digests.json").read_text()),
            "inventory",
        )
        if not a.rows_only:
            geometry(root)
        if not a.geometry_only:
            rows(root, tmp, SECTORS if a.sector is None else (a.sector,))
    print(
        "PASS",
        "geometry" if a.geometry_only else "both row proofs",
        "all sectors" if a.sector is None else f"sector {a.sector}",
    )


if __name__ == "__main__":
    main()
