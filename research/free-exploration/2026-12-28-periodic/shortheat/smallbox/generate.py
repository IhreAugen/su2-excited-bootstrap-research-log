"""Regenerate the C heat-trace graph with no electric-sector filter."""

from pathlib import Path
import subprocess, sys, os, shlex

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "response"))
from geometry import raw_sources, once


def sources(width):
    text, count = raw_sources(width)
    # The first eight bits are the eight vertex constraints. The next
    # three (centre flux) must be kept as labels, not imposed to be zero.
    text = once(text, "if(!parity &&", "if(!(parity&255) &&")
    text = once(
        text,
        'require(!g.charge(w),"nonneutral");',
        'require(g.charge(w)<8,"charge range");',
    )
    text = once(
        text,
        'require(g.charge(w)==g.charge(z),"charge");',
        'require(g.charge(w)==g.charge(x) && __builtin_popcount(g.charge(x))==__builtin_popcount(g.charge(z)),"charge");',
    )
    return text, once(count, "if(sector)continue;", "")


def generate(root, width=60, neutral=False):
    root.mkdir()
    cxx = shlex.split(os.environ.get("CXX", "c++"))
    programs = raw_sources(width) if neutral else sources(width)
    for tag, source in zip(("graph", "count"), programs, strict=True):
        (root / (tag + ".cpp")).write_text(source)
        subprocess.run(
            [*cxx, "-std=c++17", "-O3", "-Wall", "-Wextra", tag + ".cpp", "-o", tag],
            cwd=root,
            check=True,
        )
    with (root / "census.txt").open("xb") as f:
        subprocess.run(["./count"], cwd=root, stdout=f, check=True)
    with (root / "corners.txt").open("xb") as f:
        subprocess.run(
            ["./graph", str(width), "--corners"], cwd=root, stdout=f, check=True
        )


if __name__ == "__main__":
    generate(Path(sys.argv[1]), *map(int, sys.argv[2:]))
