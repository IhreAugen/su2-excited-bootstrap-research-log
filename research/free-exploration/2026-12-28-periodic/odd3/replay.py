"""Reconstruct the odd vacuum coefficients for L=3."""

from tempfile import TemporaryDirectory
from pathlib import Path
import argparse
import subprocess
import gzip
import sys
from build import BASE, build
from pressure import need
from surface import generate


def compare(work):
    for s in ("feed.in", "weights.csv", "reps"):
        ref = (
            (BASE / s).read_bytes()
            if s.endswith(".csv")
            else gzip.decompress((BASE / (s + ".gz")).read_bytes())
        )
        need((work / s).read_bytes() == ref, s)


def geometry(work, sanitize):
    census = build(work, "census", sanitize)
    witness = build(work, "witness", sanitize)
    subprocess.run([census, work / "reps"], check=True)
    subprocess.run([witness, work / "reps", work / "feed.in", work / "weights.csv"], check=True)


def sample(work, sanitize, full):
    ordinary = build(work, "ordinary", sanitize)
    command = [sys.executable, "-BOS", BASE.parent / "spinors" / "build.py", work, "propagate"]
    if sanitize:
        command.append("--sanitize")
    subprocess.run(command, check=True)
    direct = work / ("propagate_san" if sanitize else "propagate")
    feed = (work / "feed.in").read_bytes()
    target = gzip.decompress((BASE / "main.out.gz").read_bytes())
    if not full:
        a = feed.splitlines(keepends=True)
        b = target.splitlines(keepends=True)
        pick = []
        for n in sorted({v.split()[2] for v in a}):
            idx = [i for i, v in enumerate(a) if v.split()[2] == n]
            pick.extend(sorted(set([idx[0], idx[-1]])))
        feed = b"".join(a[i] for i in pick)
        target = b"".join(b[i] for i in pick)
    for tool in (direct, ordinary):
        result = subprocess.check_output([tool], input=feed)
        need(result == target, tool.name)
        print("PASS", tool.name, len(result.splitlines()), "rows", flush=True)


def main(opt):
    result = subprocess.check_output([sys.executable, "-BOS", BASE / "pressure.py"])
    need(result == (BASE / "pressure.csv").read_bytes(), "aggregate")
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        generate(work)
        compare(work)
        if opt.geometry or opt.full or opt.sanitize:
            geometry(work, opt.sanitize)
        if opt.full:
            sample(work, False, True)
        if opt.sanitize:
            sample(work, True, False)
    print("PASS odd 3-cube pressure. Recomputed all integrals:", opt.full)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--geometry", action="store_true")
    cli.add_argument("--full", action="store_true")
    cli.add_argument("--sanitize", action="store_true")
    main(cli.parse_args())
