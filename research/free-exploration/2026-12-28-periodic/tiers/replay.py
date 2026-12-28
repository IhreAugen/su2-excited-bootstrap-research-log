"""Rebuild every aggregate from the word archive and verify uniform gap certificates."""

from fractions import Fraction as Q
from pathlib import Path
from tempfile import TemporaryDirectory
import argparse
import csv
import sys
import lzma
import subprocess
from hashlib import sha256

HERE = Path(__file__).resolve().parent


def need(x, *args):
    if not x:
        raise ArithmeticError(args)


def run(script, *args):
    return subprocess.check_output([sys.executable, "-BO", HERE / (script + ".py"), *args])


def match(name, script=None, *args):
    raw = run(script or name, *args)
    need(raw == (HERE / (name + ".txt")).read_bytes(), name)
    print("PASS", name, flush=True)
    return [r.split() for r in raw.decode().splitlines()]


def generate(root):
    p = root / "moments"
    trace = run("graded", p) + run("graded")
    need(
        trace == (HERE / "graded.txt").read_bytes()
        and p.read_bytes() == (HERE / "moments.txt").read_bytes(),
        "graded",
    )
    print("PASS graded, from per-word spectra", flush=True)


def test(root, flags):
    generate(root)
    match("weights", "extra")
    match("split")
    match("control")
    items = match("combined")[1:]
    rates = match("windows", "windows_check")[3:]
    ok = [a for a in items if Q(a[-1]) > 0]
    for x, y in zip(ok, rates, strict=True):
        need(x[:2] == y[:2] and int(y[-2]) <= 5698 and int(y[-1]) * 600 >= 10**9, "limit")
    print("accepted", len(ok), "failed", len(items) - len(ok), flush=True)
    if flags.alternate:
        proof = match("blocks")[2:]
        for x, y in zip(items, proof, strict=True):
            need(x[:2] + x[-2:] == y[:2] + [y[-3], y[-1]], "cost", x, y)
        print("PASS independent heat ceilings and propagation", flush=True)
    if flags.supplied:
        match("direct", "extra", flags.supplied.resolve())
    if flags.design:
        run("extra", "--design", root / "weights")
        with (HERE / "table.csv").open() as f:
            values = [r["R"] for r in csv.DictReader(f)]
        need(run("combined", *values) == (HERE / "table.csv").read_bytes(), "design")
        print("PASS weight design, interval proposal", flush=True)
    if flags.upstream:
        run(
            "../filters/replay", *(["--upstream", "--alternate"] if flags.alternate else ["--upstream"])
        )
        print("PASS filters and upstream", flush=True)
    if flags.full or flags.sample or flags.sanitize:
        sys.path.insert(0, str(HERE.parent / "straight"))
        from generate import build
        from graded import source

        commands = source().splitlines(keepends=True)
        answers = lzma.decompress((HERE / "seven.xz").read_bytes()).splitlines(keepends=True)
        n = len(commands)
        need(n == len(answers), "length")
        for san in [False, True] if flags.sanitize else [False]:
            ids = (
                range(n)
                if flags.full and not san
                else [0, 1, 7, 204, 1260, 3031, 3032, 5151, 17245, n - 1]
            )
            for name in ("endpoint", "coordinate"):
                exe = build(root, name, san)
                got = subprocess.check_output([exe, "7"], input=b"".join(commands[i] for i in ids))
                need(got == b"".join(answers[i] for i in ids), "raw", name, san)
                print("PASS", name, len(ids), san, sha256(got).hexdigest(), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("alternate", "design", "upstream", "sample", "full", "sanitize"):
        p.add_argument("--" + key, action="store_true")
    p.add_argument("--supplied", type=Path, help="raw graph from recouple/edges.cpp 36")
    with TemporaryDirectory() as tmp:
        test(Path(tmp), p.parse_args())
