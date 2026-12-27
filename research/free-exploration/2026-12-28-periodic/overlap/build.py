"""Build both independent overlap calculations without editing their upstream kernels."""

import os
import argparse
import sys
from pathlib import Path
import shlex
import subprocess
from time import monotonic

from inputs import BASE, PERIODS, generate, guard

sys.path.insert(0, str(PERIODS))
from compute import odd_split  # noqa: E402

METHODS = ("resolvent", "marginals")


def compile_one(work, name, checked):
    headers = shlex.split(os.environ.get("CPPFLAGS", ""))
    link = shlex.split(os.environ.get("LDFLAGS", ""))
    if Path("/opt/homebrew/include/gmpxx.h").exists():
        headers += ["-isystem", "/opt/homebrew/include"]
        link += ["-L/opt/homebrew/lib"]
    args = shlex.split(os.environ.get("CXX", "c++"))
    opts = (
        ["-O1", "-g", "-fsanitize=address,undefined", "-fno-sanitize-recover=all"]
        if checked
        else ["-O3"]
    )
    target = work / (name + ("_san" if checked else ""))
    subprocess.run(
        [
            *args,
            "-std=c++17",
            "-Wall",
            "-Wextra",
            *headers,
            "-I",
            str(work),
            *opts,
            BASE / (name + ".cpp"),
            *link,
            "-lgmpxx",
            "-lgmp",
            "-o",
            target,
        ],
        check=True,
    )
    return target


def run(work, name, checked):
    exe = compile_one(work, name, checked)
    start = monotonic()
    path = work / "feed.in"
    if checked:
        lines = path.read_bytes().splitlines(keepends=True)
        ids = set()
        for n in sorted({line.split()[2] for line in lines}):
            hit = [k for k, line in enumerate(lines) if line.split()[2] == n]
            ids.update((hit[0], hit[len(hit) // 2], hit[-1]))
        # Exercise all odd-order terms.
        ids.update(k for k, line in enumerate(lines) if int(line.split()[2]) % 2)
        wanted = sorted(ids)
        result = subprocess.check_output([exe], input=b"".join(lines[k] for k in wanted))
        original = (work / (name + ".out")).read_bytes().splitlines(keepends=True)
        guard(result == b"".join(original[k] for k in wanted), ("sanitizer", name))
        print("sanitized", name, len(wanted), flush=True)
    else:
        with path.open("rb") as src, (work / (name + ".out")).open("xb") as out:
            subprocess.run([exe], stdin=src, stdout=out, check=True)
    print("timing", name, round(monotonic() - start, 2), flush=True)


def rebuild(work, cut=13, checked=False):
    generate(work, cut)
    odd_split(work / "moments_uneven.cpp")
    for method in METHODS:
        run(work, method, False)
    guard(
        (work / "resolvent.out").read_bytes() == (work / "marginals.out").read_bytes(),
        "word comparison",
    )
    print("all word outputs identical", flush=True)
    if checked:
        for method in METHODS:
            run(work, method, True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory", type=Path)
    p.add_argument("--cut", type=int, choices=(13, 14), default=13)
    p.add_argument("--sanitize", action="store_true")
    a = p.parse_args()
    rebuild(a.directory.resolve(), a.cut, a.sanitize)
