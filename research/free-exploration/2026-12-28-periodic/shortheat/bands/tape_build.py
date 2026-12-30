"""Produce the polar corner tape for one complete sector.
Reuse the orbit labels from split.py. The full graph and the polar
tape each have a separate reconstruction with highest-weight methods."""

from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
Z = HERE.parent
sys.path.insert(0, str(Z / "vertex"))
from tape import once


def build(tmp):
    text = (Z.parent / "recouple/edges.cpp").read_text()
    text = text[: text.index("int main(")] + (HERE / "tape_main.inc").read_text()
    text = once(
        text,
        "    void row(int id){",
        (Z / "vertex/pieces.inc").read_text() + "\n    void row(int id){",
    )
    text = once(
        text,
        "bonds[{id,j}]+=ceil_root(num,den);",
        "corners(id,j,ceil_root(num,den),n,f,s);",
    )
    source = tmp / "angles.cpp"
    program = tmp / "angles"
    source.write_text(text)
    subprocess.run(
        ["c++", "-std=c++17", "-O3", "-Wall", "-Wextra", source, "-o", program],
        check=True,
    )
    return program


if __name__ == "__main__":
    build(Path(sys.argv[1]))
