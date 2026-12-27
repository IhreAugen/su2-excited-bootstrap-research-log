"""Reproduce the short-box volume-uniform gap bounds from the archived exact inputs."""

from pathlib import Path
from tempfile import TemporaryDirectory
import argparse
import gzip
import sys
import subprocess
from rebuild import BASE, require, rebuild


def step(script, log, flint=False):
    actual = subprocess.check_output([sys.executable, ("-BO" if flint else "-BOS"), BASE / script])
    require(actual == (BASE / log).read_bytes(), ("transcript", script, actual))
    print("PASS", script, flush=True)


def compare(work):
    for raw, frozen in [
        ("weights.csv", "weights.csv"),
        ("feed.in", "feed.txt.gz"),
        ("reps", "orbits.txt.gz"),
        ("resolvent.out", "eleven.txt.gz"),
        ("marginals.out", "eleven.txt.gz"),
    ]:
        saved = (BASE / frozen).read_bytes()
        require(
            (work / raw).read_bytes() == (gzip.decompress(saved) if frozen.endswith(".gz") else saved),
            raw,
        )
    print("PASS shapes, labels, embeddings and both kernels", flush=True)


def main(opt):
    require(not opt.sanitize or opt.full, "add --full")
    if opt.full:
        with TemporaryDirectory() as d:
            rebuild(Path(d), 11, opt.sanitize)
            compare(Path(d))
    step("sumgrams.py", "gram.txt")
    step("check_rows.py", "check.txt")
    step("negative.py", "negative.txt")
    if opt.full or opt.alternate:
        step("intervals.py", "intervals.txt", True)
    if opt.upstream:
        for name in ("overlap", "projections"):
            cmd = [sys.executable, "-BO", BASE.parent / name / "replay.py"]
            if opt.full:
                cmd += ["--full"]
            if opt.sanitize:
                cmd += ["--sanitize"]
            subprocess.run(cmd, check=True)
    print("PASS 2 x 3 x 3 to all cubic L>=3. Rebuilt words:", opt.full, "upstream:", opt.upstream)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--full",
        action="store_true",
        help="regenerate connected words; requires GMP C++17 and python-flint",
    )
    p.add_argument("--sanitize", action="store_true", help="add ASan and UBSan checks to --full")
    p.add_argument(
        "--alternate", action="store_true", help="also run the separate FLINT and Arb verification"
    )
    p.add_argument(
        "--upstream", action="store_true", help="also run overlap and projections at the same level"
    )
    main(p.parse_args())
