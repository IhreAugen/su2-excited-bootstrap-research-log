"""Build and run two exact pressure kernels on signed square multisets.

No changes to the archived kernels. Use a private build directory for the
ordinary-coordinate uneven split and leave its generated source inspectable.
"""

import argparse
import os
from pathlib import Path
import shlex
import subprocess
import time

BULK = Path(__file__).resolve().parents[2] / "2026-12-26-boundary" / "bulk"


def odd_split(target):
    source = (BULK / "moments.cpp").read_text()
    replacements = [
        ("!m.odd && !(m.total%2)", "!m.odd"),
        ("nodes[b].total>=half", "nodes[b].total>=m.total-half"),
        ("n<=14 && !(n%2)", "n<=14"),
    ]
    for before, after in replacements:
        if source.count(before) != 1:
            raise ValueError(before)
        source = source.replace(before, after)
    with target.open("x") as f:
        f.write(source)


def build(work, method, sanitize=False):
    work.mkdir(exist_ok=True, parents=True)
    headers = shlex.split(os.environ.get("CPPFLAGS", ""))
    link = shlex.split(os.environ.get("LDFLAGS", ""))
    if Path("/opt/homebrew/include/gmpxx.h").exists():
        headers += ["-isystem", "/opt/homebrew/include"]
        link += ["-L/opt/homebrew/lib"]
    cxx = shlex.split(os.environ.get("CXX", "c++"))
    flags = (
        ["-O3"]
        if not sanitize
        else ["-O1", "-g", "-fsanitize=address,undefined", "-fno-sanitize-recover=all"]
    )
    if method == "moments":
        cpp = work / "moments_uneven.cpp"
        odd_split(cpp)
    else:
        cpp = BULK / "route.cpp"
    exe = work / method
    subprocess.run(
        [
            *cxx,
            "-std=c++17",
            "-Wall",
            "-Wextra",
            *headers,
            *flags,
            cpp,
            *link,
            "-lgmpxx",
            "-lgmp",
            "-o",
            exe,
        ],
        check=True,
    )


def execute(work, method, feed, dest):
    start = time.monotonic()
    with feed.open("rb") as src, dest.open("xb") as out:
        subprocess.run([(work / method).resolve()], stdin=src, stdout=out, check=True)
    print(method, "seconds", round(time.monotonic() - start, 2), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("work", type=Path)
    p.add_argument("method", choices=["moments", "route"])
    p.add_argument("--sanitize", action="store_true")
    p.add_argument("--build-only", action="store_true")
    p.add_argument("--reuse-binary", action="store_true")
    p.add_argument("--input", type=Path)
    p.add_argument("--output", type=Path)
    args = p.parse_args()
    if not args.reuse_binary:
        build(args.work, args.method, args.sanitize)
    if not args.build_only:
        execute(
            args.work,
            args.method,
            args.input or (args.work / "pressure.in"),
            args.output or (args.work / (args.method + ".out")),
        )
