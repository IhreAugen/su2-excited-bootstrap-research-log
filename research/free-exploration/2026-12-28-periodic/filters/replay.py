"""Validate the short-box supports, the six-column transfer and both sets of escape tests."""

from pathlib import Path
from tempfile import TemporaryDirectory
from fractions import Fraction as Q
import csv
import argparse
import sys
import subprocess

HERE = Path(__file__).resolve().parent


def need(t, *msg):
    if not t:
        raise ArithmeticError(msg)


def run(name, *args):
    return subprocess.check_output([sys.executable, "-BO", HERE / (name + ".py"), *args])


def checked(name):
    real = run(name)
    need(real == (HERE / (name + ".txt")).read_bytes(), name)
    print("PASS", name, flush=True)
    return [s.split() for s in real.decode("ascii").splitlines()]


def inputs(alt):
    for name, args in [
        ("recouple", []),
        ("sixth", ["--alternate"] if alt else []),
        ("separate", ["--alternate"] if alt else []),
        ("limit", []),
    ]:
        run("../" + name + "/replay", *args)
        print("PASS upstream", name, flush=True)


def regenerate(root):
    run("design", root / "weights")
    with (HERE / "six.csv").open() as f:
        points = [row["R"] for row in csv.DictReader(f)]
    need(run("uniform6", *points) == (HERE / "six.csv").read_bytes(), "trial search")
    print("PASS weight design and parameter selection", flush=True)


def audit(path):
    need(run("uncut", path) == (HERE / "uncut.txt").read_bytes(), "full graph")
    print("PASS original high rows", flush=True)


def start(opt):
    checked("support")
    checked("guards")
    checked("vacuum")
    heat = checked("trace37")[2:]
    main = checked("uniform6")[1:]
    rates = checked("local")[3:]
    ok = [row for row in main if Q(row[-1]) > 0]
    for a, b in zip(ok, rates, strict=True):
        need(a[:2] == b[:2] and int(b[-2]) <= 5698 and int(b[-1]) * 600 >= 10**9, "rates")
    if opt.alternate:
        other = checked("secondary")
        for a, b in zip(heat, other[2 : 2 + len(heat)], strict=True):
            need(a[:2] + a[4:6] + a[-1:] == b, "heat", a, b)
        for a, b in zip(main, other[3 + len(heat) :], strict=True):
            need(a[:2] + a[-2:] == b[:2] + [b[-3], b[-1]], "transfer costs")
        print("PASS exact ceilings and independent thermal series", flush=True)
    if opt.upstream:
        inputs(opt.alternate)
    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        if opt.design:
            regenerate(root)
        if opt.full or opt.sanitize or opt.supplied:
            from rebuild import run as assemble, compare, channels

            if opt.supplied:
                path = opt.supplied.resolve()
                compare(path, root)
            else:
                path = assemble(root, opt.sanitize)
            audit(path)
            if opt.full:
                channels(root, path)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    for name in ("alternate", "upstream", "design", "full", "sanitize"):
        ap.add_argument("--" + name, action="store_true")
    ap.add_argument("--supplied", type=Path, help="reuse raw graph from edges.cpp 36")
    opt = ap.parse_args()
    need(not (opt.supplied and opt.sanitize), "regenerate to sanitize")
    start(opt)
