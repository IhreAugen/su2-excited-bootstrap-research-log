"""Replay exact frequency certificates. Run --full to generate the polynomial table from the heat kernel."""

from pathlib import Path
from tempfile import TemporaryDirectory
import sys
import subprocess
import argparse
import lzma
import hashlib

BASE = Path(__file__).resolve().parent


def recompute(name, *args):
    actual = subprocess.check_output([sys.executable, "-BO", name + ".py", *args], cwd=BASE)
    if actual != (BASE / (name + ".txt")).read_bytes():
        raise ValueError(("failed to reproduce", name, actual.decode()))
    print("rebuilt", name, flush=True)


def identity(raw):
    claim = (BASE / "rational.txt").read_text().splitlines()[-1].split()[-1]
    if hashlib.sha256(raw).hexdigest() != claim:
        raise ValueError("polynomial table digest")


def main(full):
    archived = lzma.decompress((BASE / "quadratics.json.xz").read_bytes())
    identity(archived)
    if full:
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "functions.json"
            recompute("rational", path)
            if path.read_bytes() != archived:
                raise ValueError("regenerated scalar functions differ")
        print("uncompressed coefficients match byte-for-byte", flush=True)
    for name in ("certificate", "envelope", "gaps", "phase", "crosscheck", "rejections"):
        recompute(name)
    print("All-size second-coefficient test complete.", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--full", action="store_true", help="regenerate all six scalar functions, then check them"
    )
    main(ap.parse_args().full)
