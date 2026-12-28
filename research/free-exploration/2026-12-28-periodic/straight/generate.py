"""Insert local straightening into temporary copies, leaving the previous implementations intact."""

from pathlib import Path
import os
import shlex
import subprocess
import argparse

HERE = Path(__file__).resolve().parent
PAIR = HERE.parent / "pairing"
SPIN = HERE.parent / "spinors"


def edit(src, a, b):
    if src.count(a) != 1:
        raise ValueError(("source drift", a))
    return src.replace(a, b)


def build(root, kind, sanitize=False):
    if kind == "check":
        src = (HERE / "check.cpp").read_text()
    else:
        forward = kind == "forward"
        if kind not in ("forward", "endpoint", "coordinate"):
            raise ValueError(kind)
        src = (SPIN / "propagate.cpp" if forward else PAIR / "meet.cpp").read_text()
        src = edit(src, "#include <string>", '#include <string>\n#include "straight.hpp"')
        src = edit(
            src,
            "std::vector<Row> rows",
            "Normalize pl(" + ("f" if forward else "faces") + ");\n    std::vector<Row> rows",
        )
        marker = (
            "if(!k)r.p=inverse(v);"
            if forward
            else "for(auto& [s,x]:v){\n                const int e=electric(s);"
        )
        src = edit(src, marker, "pl.solve(v);\n            " + marker)
    root = Path(root).resolve()
    root.mkdir(exist_ok=True, parents=True)
    tool = root / (kind + ("_san" if sanitize else ""))
    path = tool.with_suffix(".cpp")
    path.write_text(src)
    options = shlex.split(os.environ.get("CPPFLAGS", ""))
    links = shlex.split(os.environ.get("LDFLAGS", ""))
    if Path("/opt/homebrew/include/gmpxx.h").exists():
        options += ["-isystem", "/opt/homebrew/include"]
        links += ["-L/opt/homebrew/lib"]
    if kind == "coordinate":
        options += ["-DMONOMIALS"]
    flags = (
        ["-g", "-O1", "-fsanitize=address,undefined", "-fno-sanitize-recover=all"]
        if sanitize
        else ["-O3"]
    )
    subprocess.run(
        [
            *shlex.split(os.environ.get("CXX", "c++")),
            "-std=c++17",
            "-Wall",
            "-Wextra",
            *flags,
            *options,
            "-I",
            HERE,
            "-I",
            PAIR,
            "-I",
            SPIN,
            path,
            *links,
            "-lgmpxx",
            "-lgmp",
            "-o",
            tool,
        ],
        check=True,
    )
    return tool


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("names", nargs="+", choices=("check", "endpoint", "coordinate", "forward"))
    p.add_argument("--sanitize", action="store_true")
    args = p.parse_args()
    for name in args.names:
        build(args.folder, name, args.sanitize)
