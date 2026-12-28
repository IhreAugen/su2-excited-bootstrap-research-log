"""Replay archived words, the geometric grouping, or the two full degree-seventeen recurrences."""

from pathlib import Path
from tempfile import TemporaryDirectory
import argparse
import subprocess
import sys

import check17 as audit
from check17 import source, need
import cubic
import rectangular
import solver


def layouts(d, regen=False):
    a, b = d / "generated", d / "cube3"
    if regen:
        rectangular.generate(a)
        cubic.generate(b, a)
    for root, prefix in ((a, "short"), (b, "cube")):
        sub = root / "17"
        if not regen:
            sub.mkdir(parents=True)
        names = ["reps", "feed.in", "weights.csv"]
        if prefix == "cube":
            names += ["extra.in", "match.csv"]
        for name in names:
            path = sub / name
            data = source(prefix + "-" + name)
            if regen:
                need(data == path.read_bytes(), name)
            else:
                path.write_bytes(data)
    for name in ("full17.heat", "plain17.out", "extra17.heat", "extra17.press"):
        (d / name).write_bytes(source(name))


def groups(d, sanitize):
    encoder = cubic.compile_one(d, "encode", sanitize)
    for label, folder, build in (
        (2, "generated", rectangular.compile_one),
        (3, "cube3", cubic.compile_one),
    ):
        sub = d / f"words{label}"
        sub.mkdir()
        archive = d / folder / "17"
        (sub / "reps").write_bytes((archive / "reps").read_bytes())
        cubic.encode(encoder, sub, 17, label)
        for name in ("feed.in", "weights.csv"):
            need((sub / name).read_bytes() == (archive / name).read_bytes(), "encode")
        cubic.audit(build(sub, "witness", sanitize), sub)
    cubic.union(d / "words2", d / "words3", 17)
    for name in ("extra.in", "match.csv"):
        need((d / "words3" / name).read_bytes() == (d / "cube3" / "17" / name).read_bytes(), "match")
    print("both signed word lists and their identification matched")


def sample(tool, src, heat, pressure, full):
    words = source(src).splitlines(keepends=True)
    ids = range(len(words)) if full else (0, len(words) // 2, len(words) - 1)
    data = b"".join(words[i] for i in ids)
    for mode, expected in [("9", heat), ("pressure", pressure)]:
        compare = source(expected).splitlines(keepends=True)
        got = subprocess.check_output([tool, mode], input=data)
        need(got == b"".join(compare[i] for i in ids), "rerun", src, mode)
        print(tool.name, mode, src, len(ids), "matched", flush=True)


def reject(f, tag):
    try:
        f()
    except ValueError:
        print("rejected", tag)
    else:
        raise RuntimeError(tag)


def run(args, d):
    audit.verify()
    reject(lambda: list(audit.coefficients(b"0 8:12:1 8:12:2\n", b"0 9\n")), "repeated layer")
    reject(lambda: list(audit.coefficients(b"0 8:12:1\n", b"0 4\n")), "wrong energy")
    reject(lambda: list(audit.read_words(b"0 0 17 " + b"1 2 3 4 " * 17 + b"\n")), "odd edge")
    layouts(d, args.geometry)
    if args.groups or args.geometry:
        groups(d, args.sanitize)
    if args.flint:
        subprocess.run(
            [sys.executable, "-BO", audit.HERE / "assemble8.py", d, d / "verify", "17"], check=True
        )
        for p in (d / "verify").iterdir():
            need(p.read_bytes() == (audit.DATA / p.name).read_bytes(), p.name)
        print("FLINT and Python matched")
    if args.sample or args.full:
        for usecoords in [False, True] if args.sample else [args.coordinates]:
            tool = solver.build(
                d, coordinates=usecoords, validate=usecoords or args.sanitize, sanitize=args.sanitize
            )
            sample(tool, "short-feed.in", "full17.heat", "plain17.out", args.full)
            sample(tool, "cube-extra.in", "extra17.heat", "extra17.press", args.full)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for a in ("groups", "geometry", "flint", "sanitize", "coordinates"):
        p.add_argument("--" + a, action="store_true")
    mode = p.add_mutually_exclusive_group()
    for a in ("sample", "full"):
        mode.add_argument("--" + a, action="store_true")
    args = p.parse_args()
    with TemporaryDirectory() as tmp:
        run(args, Path(tmp))
