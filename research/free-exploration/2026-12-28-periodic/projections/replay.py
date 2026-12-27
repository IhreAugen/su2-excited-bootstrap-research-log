"""Reproduce the short-box projection certificate in a clean directory."""

import argparse
import gzip
import os
from pathlib import Path
import shlex
import subprocess
import sys
from tempfile import TemporaryDirectory

from basis import check
from integrity import BASE, SOURCE
from time import monotonic


def run(name, *args, out=None):
    s = monotonic()
    y = subprocess.check_output([sys.executable, "-BOS", BASE / (name + ".py"), *args])
    check(y == (BASE / ((out or name) + ".txt")).read_bytes(), ("transcript", name, y))
    print("PASS", name, round(monotonic() - s, 2), "s", flush=True)


def compiler(dest, sanitize):
    cxx = shlex.split(os.environ.get("CXX", "c++"))
    headers = shlex.split(os.environ.get("CPPFLAGS", ""))
    libs = shlex.split(os.environ.get("LDFLAGS", ""))
    if Path("/opt/homebrew/include/gmpxx.h").exists():
        headers.extend(["-isystem", "/opt/homebrew/include"])
        libs.append("-L/opt/homebrew/lib")
    opt = (
        ["-O3"]
        if not sanitize
        else ["-g", "-O1", "-fsanitize=address,undefined", "-fno-sanitize-recover=all"]
    )
    subprocess.run(
        [
            *cxx,
            "-std=c++17",
            "-Wall",
            "-Wextra",
            *opt,
            *headers,
            BASE / "catalog.cpp",
            *libs,
            "-lgmpxx",
            "-lgmp",
            "-o",
            dest,
        ],
        check=True,
    )


def sample(source, output):
    # At least one column per sector, energy, norm and trace-product structure.
    with source.open() as f:
        nf, n = map(int, next(f).split())
        faces = [next(f) for _ in range(nf)]
        types = set()
        keep = {}
        lines = []
        for i in range(n):
            head = next(f)
            s, e, m, weight, k = map(int, head.split())
            part = [next(f) for _ in range(k)]
            tag = s, e, weight, tuple(line.split()[1] for line in part)
            if tag not in types:
                keep[i] = len(keep)
                lines.extend([head, *part])
                types.add(tag)
    with output.open("x") as f:
        print(nf, len(keep), file=f)
        f.writelines(faces + lines)
    print("sanitizer columns", len(keep), flush=True)
    return keep


def rebuild(work, source, sanitize):
    binary = work / ("san" if sanitize else "catalog")
    compiler(binary, sanitize)
    if sanitize:
        file = work / "sample.in"
        keep = sample(source, file)
        reference = work / "sample.ref"
        with gzip.open(SOURCE, "rt") as f, reference.open("x") as g:
            for line in f:
                i, j, rest = line.split(maxsplit=2)
                if int(i) in keep and int(j) in keep:
                    print(keep[int(i)], keep[int(j)], rest, end="", file=g)
        expected = reference.read_bytes()
    else:
        file = source
        expected = gzip.decompress(SOURCE.read_bytes())
    for key in ("wires", "traces"):
        out = work / (key + (".sample" if sanitize else ".out"))
        s = monotonic()
        subprocess.run([binary, file, key, out], check=True)
        check(out.read_bytes() == expected, ("projection table", key))
        print(
            "PASS",
            key,
            "sample" if sanitize else "all",
            expected.count(b"\n"),
            round(monotonic() - s, 2),
            "s",
            flush=True,
        )


def main(full, sanitize, star):
    with TemporaryDirectory() as d:
        work = Path(d)
        data = work / "wide.in"
        run("basis", work / "low.in")
        run("extend", data, out="extended")
        run("free", data)
        if sanitize:
            rebuild(work, data, True)
        if full:
            rebuild(work, data, False)
        run("integrity")
        matrix = work / "reduced.json"
        rows = work / "rows.json"
        weights = work / "weights.json"
        run("combine", matrix)
        run("inverse", matrix)
        run("classes", matrix, rows)
        run("certificate", rows, weights, out="check")
        check(weights.read_bytes() == (BASE / "weights.json").read_bytes(), "dominance weights")
        run("unfold", matrix)
        run("negative", rows, matrix)
        run("thermal")
        if full or star:
            folder = BASE.parent / "overlap"
            y = subprocess.check_output([sys.executable, "-BOS", folder / "star.py"])
            check(y == (folder / "star.txt").read_bytes(), "star")
            print("PASS star")
    print("PASS short-box comparison. Regenerated raw channels:", full)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--full", action="store_true", help="also rebuild all channels twice and the star estimate"
    )
    ap.add_argument(
        "--sanitize", action="store_true", help="run ASan and UBSan on a stratified C++ sample"
    )
    ap.add_argument("--star", action="store_true", help="also rebuild the six-rotor comparison")
    opt = ap.parse_args()
    main(opt.full, opt.sanitize, opt.star)
