"""Extract exactly the corner identifiers of each physical transition.

Use the published orbit generation code verbatim for the geometry. Add the
extra output in a temporary copy. Check by histogram.py on the raw graph.
"""

import hashlib
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess
import sys

HERE = Path(__file__).resolve().parent
D = HERE.parents[1]
DIGEST = {
    "C": "3c52313511e3cc7b67bd19daa75f3f0ffb098a7cc8e0558a264e3fda30996a86",
    "A": "aa04b7d3fa60c8f77d1704d6f1d11f306ea304af098a997ca27b9f2bca8c793c",
}


def verify(which, path):
    with path.open("rb") as f:
        if hashlib.file_digest(f, "sha256").hexdigest() != DIGEST[which]:
            raise ArithmeticError(("polar records", which))


def once(src, old, new):
    if not old or src.count(old) != 1:
        raise ValueError(("upstream source", old))
    return src.replace(old, new)


def generate(which, path):
    items = (HERE / "pieces.inc").read_text()
    if which == "C":
        src = (D / "cube2/graph.cpp").read_text()
        src = once(
            once(src, "cut==44", "cut==60"),
            "energy(states[i])<=44",
            "energy(states[i])<=60",
        )
        src = (
            src[: src.index("    void corners(")]
            + items
            + src[src.index("    int add(") :]
        )
        args = ["60", "--corners"]
    elif which == "A":
        src = once((D / "recouple/edges.cpp").read_text(), "cut<=36", "cut<=41")
        src = once(src, "    void row(int id){", items + "\n    void row(int id){")
        src = once(
            src,
            "bonds[{id,j}]+=ceil_root(num,den);",
            "Int t=ceil_root(num,den); bonds[{id,j}]+=t;\n"
            "                if(g.charge(w)<2)corners(id,j,t,n,f,s);",
        )
        src = once(src, "bound.write(std::cout);", "")
        args = ["41"]
    else:
        raise ValueError(which)
    with TemporaryDirectory() as tmp:
        source = Path(tmp) / "corners.cpp"
        program = source.with_suffix("")
        source.write_text(src)
        subprocess.run(
            ["c++", "-O3", "-std=c++17", "-Wall", "-Wextra", "-o", program, source],
            check=True,
        )
        with path.open("xb") as f:
            subprocess.run([program, *args], check=True, stdout=f)
    verify(which, path)


if __name__ == "__main__":
    generate(sys.argv[1], Path(sys.argv[2]))
