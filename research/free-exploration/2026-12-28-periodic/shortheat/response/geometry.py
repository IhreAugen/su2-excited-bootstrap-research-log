"""Recreate the neutral C68 files. The uncompressed geometry comes from
one traversal, followed by independent checks of the labels and angular data."""

import sys
import subprocess
import gzip
import shlex
import os
import shutil
from pathlib import Path
from tempfile import TemporaryDirectory

Z = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Z / "vertex"))
from tape import once


def raw_sources(width=68):
    text = (Z.parent / "cube2/graph.cpp").read_text()
    text = once(text, "cut==44", f"cut=={width}")
    text = once(text, "energy(states[i])<=44", f"energy(states[i])<={width}")
    text = once(text, "namespace {", 'namespace {\nstd::ofstream tape("pc.txt");')
    piece = (
        (Z / "vertex/pieces.inc")
        .read_text()
        .replace("std::cout", "tape")
        .replace("void corners(", "void polar(")
    )
    text = once(text, "    void corners(", piece + "\n    void corners(")
    text = once(
        text,
        "if(detail)corners(id,j,t,n,f,s);",
        "if(detail)corners(id,j,t,n,f,s);\n                polar(id,j,t,n,f,s);",
    )
    text = once(
        text,
        "if(argc==2)bound.write(std::cout);",
        'std::ofstream full("graph.txt");bound.write(full);full.flush();tape.flush();require(bool(full)&&bool(tape),"outputs");',
    )
    count = once(
        (Z.parent / "cube2/count.cpp").read_text(), "limit=44;", f"limit={width};"
    )
    return text, count


def build(root):
    root.mkdir()
    cxx = shlex.split(os.getenv("CXX", "c++"))
    for name, source in zip(("graph", "count"), raw_sources(), strict=True):
        (root / f"{name}.cpp").write_text(source)
        subprocess.run(
            [*cxx, "-std=c++17", "-O3", "-Wall", "-Wextra", f"{name}.cpp", "-o", name],
            cwd=root,
            check=True,
        )
    with (root / "corners.txt").open("xb") as out:
        subprocess.run(["./graph", "68", "--corners"], cwd=root, stdout=out, check=True)
    with (root / "census.txt").open("xb") as out:
        subprocess.run(["./count"], cwd=root, stdout=out, check=True)
    for name, target in (("graph.txt", "graph.txt.gz"), ("corners.txt", "corners.gz")):
        with (
            (root / name).open("rb") as g,
            gzip.open(root / target, "xb", compresslevel=3) as f,
        ):
            shutil.copyfileobj(g, f)


def compare(root):
    with TemporaryDirectory() as d:
        p = Path(d) / "angles.py"
        a = (Z.parent / "cube2/validate.py").read_text()
        a = once(a, "if limit == 44:", "if limit == 68:")
        a = once(a, 'HERE.parent / "recouple"', f"Path({str(Z.parent / 'recouple')!r})")
        a = once(
            a, "HERE = Path(__file__).resolve().parent", f"HERE = Path({str(root)!r})"
        )
        p.write_text(a)
        subprocess.run(
            [sys.executable, "-BOS", p, root / "graph.txt.gz", "68"], check=True
        )


if __name__ == "__main__":
    job, path = sys.argv[1:]
    if job == "build":
        build(Path(path).resolve())
    elif job == "compare":
        compare(Path(path).resolve())
    else:
        raise ValueError(job)
