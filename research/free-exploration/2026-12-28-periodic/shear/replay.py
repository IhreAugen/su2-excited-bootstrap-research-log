"""Reproduce the shear comparison, dimensions, certificates and attempted parameters."""

import argparse
from fractions import Fraction as Q
from pathlib import Path
from tempfile import TemporaryDirectory
import csv
import json
import os
import shlex
import subprocess
import sys

HERE = Path(__file__).resolve().parent


def need(ok, where):
    if not ok:
        raise ArithmeticError(where)


def run(file, *args):
    return subprocess.check_output([sys.executable, "-BO", HERE / (file + ".py"), *args])


def check(file):
    text = run(file)
    need(text == (HERE / (file + ".txt")).read_bytes(), file)
    print("PASS", file, flush=True)
    return [t.split() for t in text.decode().splitlines()]


def census(work, sanitize):
    wanted = (HERE / "free.txt").read_bytes()
    for file, orders in (("free", [["60", "0"], ["60", "1"]]), ("layers", [[]])):
        exe = work / file
        flags = (
            ["-O1", "-g", "-fsanitize=address,undefined", "-fno-sanitize-recover=all"]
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
                HERE / (file + ".cpp"),
                "-o",
                exe,
            ],
            check=True,
        )
        for args in orders:
            proc = subprocess.run([exe, *args], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            if proc.returncode:
                sys.stderr.buffer.write(proc.stderr)
                proc.check_returncode()
            need(proc.stdout == wanted, (file, args))
            print("PASS", file, *args, "dimensions", len(wanted.splitlines()), flush=True)


def main(options):
    check("occupation")
    check("ceiling")
    paths = check("rational")[1:]
    check("transfer_test")
    check("local")
    full = check("model")[1:]
    passed = sum(Q(t[-1]) > 0 for t in full)
    print("certified", passed, "rejected", len(full) - passed, flush=True)
    if options.alternate:
        check("reverse_check")
        other = check("complex_pair")[1:]
        for x, y in zip(paths, other, strict=True):
            need(x[:2] == y[:2] and int(x[6]) == int(y[2]) + 3, "periods")
        alt = check("alternate")[2:]
        for x, y in zip(full, alt, strict=True):
            need(x[:2] + x[5:7] + [x[-1]] == y[:4] + [y[-1]], "timing")
        print("PASS independent margins and coverage", flush=True)
    with TemporaryDirectory() as d:
        root = Path(d)
        if options.census or options.sanitize:
            census(root, options.sanitize)
        if options.vectors:
            name = root / "new.csv"
            run("ceiling", name)
            from ceiling import run as verify_vectors

            verify_vectors(name)
            print("PASS fresh obstruction witnesses", flush=True)
        if options.design:
            name = root / "new.json"
            run("make", name)
            need(
                json.loads(name.read_text()) == json.loads((HERE / "paths.json").read_text()),
                "new paths",
            )
            with (HERE / "table.csv").open() as f:
                values = [row["R"] for row in csv.DictReader(f)]
            need(run("model", *values) == (HERE / "table.csv").read_bytes(), "renewed parameters")
            print("PASS design", flush=True)
    if options.upstream:
        for path in ("lever", "separate"):
            extra = ["--alternate"] if options.alternate else []
            subprocess.run(
                [sys.executable, "-BO", HERE.parent / path / "replay.py", *extra], check=True
            )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("census", "sanitize", "design", "alternate", "upstream", "vectors"):
        p.add_argument("--" + k, action="store_true")
    main(p.parse_args())
