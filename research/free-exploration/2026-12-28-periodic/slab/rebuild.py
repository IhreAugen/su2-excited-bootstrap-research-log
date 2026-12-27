"""Rebuild the geometry, explicit signed bijections and both sets of connected integrals."""

import argparse
import os
import shlex
import subprocess
from pathlib import Path
import sys
from time import monotonic

from reduce import BASE, reduce, require

sys.path.insert(0, str(BASE.parent / "overlap"))
from build import run, METHODS, odd_split  # noqa: E402


def geometry(work, n, sanitize):
    cxx = shlex.split(os.environ.get("CXX", "c++"))
    for name in ("shapes", "enumerate", "witness"):
        opt = (
            ["-O1", "-g", "-fsanitize=address,undefined", "-fno-sanitize-recover=all"]
            if sanitize
            else ["-O3"]
        )
        subprocess.run(
            [*cxx, "-std=c++17", "-Wall", "-Wextra", *opt, BASE / (name + ".cpp"), "-o", work / name],
            check=True,
        )
    with (work / "reps").open("xb") as f:
        subprocess.run([work / "shapes", str(n)], stdout=f, check=True)
    subprocess.run([work / "enumerate", work / "reps", str(n)], check=True)
    reduce(work, n)
    subprocess.run(
        [work / "witness", work / "reps", work / "feed.in", work / "weights.csv"], check=True
    )


def rebuild(work, n=11, sanitize=False):
    start = monotonic()
    geometry(work, n, sanitize)
    odd_split(work / "moments_uneven.cpp")
    for method in METHODS:
        run(work, method, False)
    require(
        (work / "resolvent.out").read_bytes() == (work / "marginals.out").read_bytes(),
        "independent kernels",
    )
    if sanitize:
        for method in METHODS:
            run(work, method, True)
    print("PASS reconstruction through", n, "seconds", round(monotonic() - start, 3), flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("work", type=Path)
    ap.add_argument("--cut", type=int, default=11, choices=range(2, 15))
    ap.add_argument("--sanitize", action="store_true")
    opt = ap.parse_args()
    opt.work.mkdir(exist_ok=True, parents=True)
    rebuild(opt.work.resolve(), opt.cut, opt.sanitize)
