"""Replay from archived word coefficients, or rebuild both independent calculations."""

from pathlib import Path
from tempfile import TemporaryDirectory
import gzip
import argparse
import subprocess
import sys
from build import rebuild
from inputs import BASE, generate, guard


def run(name, *args, flint=False):
    out = subprocess.check_output(
        [sys.executable, "-BO" if flint else "-BOS", BASE / (name + ".py"), *args], cwd=BASE
    )
    guard(out == (BASE / (name + ".txt")).read_bytes(), ("transcript", name, out.decode()))
    print("PASS", name, flush=True)


def main(opt):
    with TemporaryDirectory() as d:
        work = Path(d)
        data = gzip.decompress((BASE / "coefficients.txt.gz").read_bytes())
        if opt.full:
            rebuild(work, 13, opt.sanitize)
            guard((work / "resolvent.out").read_bytes() == data, "word archive")
        else:
            generate(work, 13)
            for name in ("resolvent", "marginals"):
                (work / (name + ".out")).write_bytes(data)
        run("assemble", work, "--cut", "13")
        guard((work / "gram.csv").read_bytes() == (BASE / "gram.csv").read_bytes(), "Gram file")
        run("geometry")
        run("bridge", work)
        run("controls", work)
        ratios = BASE.parent / "ratios"
        for suffix in ["check", "interval"] if opt.full or opt.alternate else ["check"]:
            text = subprocess.check_output(
                [sys.executable, "-BOS" if suffix == "check" else "-BO", ratios / (suffix + ".py")]
            )
            guard(text == (ratios / (suffix + ".txt")).read_bytes(), ("ratio hypotheses", suffix))
            print("PASS ratios", suffix, flush=True)
        if opt.full or opt.alternate:
            run("alternate", work, BASE / "entries.json", flint=True)
        if opt.full or opt.star:
            run("star")
        print("PASS finite trial and four-direction certificate. Full rebuild:", opt.full)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true", help="requires GMP C++17 and python-flint 0.9.0")
    parser.add_argument(
        "--alternate", action="store_true", help="also check exact interval subdivision and Arb"
    )
    parser.add_argument(
        "--star", action="store_true", help="also reassemble two star tests and run Bareiss elimination"
    )
    parser.add_argument(
        "--sanitize", action="store_true", help="add a sanitizer sample during full rebuild"
    )
    opts = parser.parse_args()
    guard(opts.full or not opts.sanitize, "--sanitize requires --full")
    main(opts)
