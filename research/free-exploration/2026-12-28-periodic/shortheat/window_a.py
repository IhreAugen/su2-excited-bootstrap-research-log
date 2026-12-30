"""Rebuild and authenticate short A geometry without modifying the 36-quarter archive.
Only the electric window changes. Bundle a fresh primary graph, its independent census
and the exact energy elimination. --angles adds the independent highest-weight check.
"""

import argparse
from pathlib import Path
import subprocess
import os
import sys
import gzip
import hashlib
import shlex
from tempfile import TemporaryDirectory
from cube60.check import once

HERE = Path(__file__).resolve().parent
D = HERE.parent
EDGES = D / "recouple"
LOW = D / "filters"
RAW = {
    36: "52a07481e323ae91c5792719c3d6b60854887b6aa0a1aac199073f8dad9d8e13",
    41: "54734f5e86b431639a8fb45ba9f9def9c7007171bee730358c67af21990acb50",
}
PACKED = {41: "e7297528bd561869aac4c8c06b653daa80b5d3c7787488a4e5bd1531672048d3"}


def authenticate(path, width, packed=False):
    if width == 44:
        import json

        inventory = json.loads((HERE / "bands/digests.json").read_text())
        sector = path.parent.name
        digest = inventory[sector]["packed" if packed else "raw"]
    else:
        digest = (PACKED if packed else RAW)[width]
    with (gzip.open if packed else open)(path, "rb") as stream:
        actual = hashlib.file_digest(stream, "sha256").hexdigest()
    if actual != digest:
        raise ArithmeticError((path, actual, digest))
    if not packed:
        with path.open() as f:
            header = next(f).split()
            if len(header) != 4 or header[-1] != "1000000000":
                raise ArithmeticError(header)
            if "".join(next(f) for i in range(370)) != (
                HERE / "anchors36.txt"
            ).read_text() or int(next(f).split()[4]) != (
                10 if width == 44 and sector not in ("2", "3") else 9
            ):
                raise ArithmeticError("anchors")
    print("authenticated", width, path.name, digest, flush=True)


def compile_and_run(tmp, root, width):
    for stem, file in [("count", "census.txt"), ("edges", "graph.txt")]:
        src = (EDGES / (stem + ".cpp")).read_text()
        if stem == "count":
            src = once(src, "limit=32;", f"limit={width};")
        else:
            src = once(src, "cut<=36", f"cut<={width}")
        path = tmp / (stem + ".cpp")
        path.write_text(src)
        subprocess.run(
            [
                *shlex.split(os.getenv("CXX", "c++")),
                "-O3",
                "-Wall",
                "-Wextra",
                "-std=c++17",
                path,
                "-o",
                tmp / stem,
            ],
            check=True,
        )
        with (root / file).open("xb") as out:
            args = [] if stem == "count" else [str(width)]
            subprocess.run([tmp / stem, *args], stdout=out, check=True)


def rebuild(root, width, angles):
    root.mkdir()
    with TemporaryDirectory() as folder:
        tmp = Path(folder)
        compile_and_run(tmp, root, width)
        authenticate(root / "graph.txt", width)
        code = once((LOW / "condense.py").read_text(), "CUT = 36", f"CUT = {width}")
        path = tmp / "condense.py"
        path.write_text(code)
        subprocess.run(
            [sys.executable, "-BOS", path, root / "graph.txt", root / "low.gz"],
            check=True,
        )
        if width == 36:
            if (
                gzip.decompress((root / "low.gz").read_bytes())
                != gzip.decompress((LOW / "low.gz").read_bytes())
                or (root / "census.txt").read_bytes()
                != (LOW / "census.txt").read_bytes()
            ):
                raise ValueError("36 archive")
        else:
            authenticate(root / "low.gz", width, True)
        if angles:
            src = once(
                (EDGES / "channels.py").read_text(),
                "if limit == 32:",
                f"if limit == {width}:",
            )
            src = once(
                src, 'HERE.parent / "projections"', f"Path({str(D / 'projections')!r})"
            )
            (tmp / "census.txt").write_bytes((root / "census.txt").read_bytes())
            path = tmp / "channels.py"
            path.write_text(src)
            subprocess.run(
                [sys.executable, "-BOS", path, root / "graph.txt", str(width)],
                check=True,
            )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    p.add_argument("--width", type=int, choices=sorted(RAW), default=41)
    p.add_argument("--angles", action="store_true")
    args = p.parse_args()
    rebuild(args.out.resolve(), args.width, args.angles)
