"""Two-box pressure comparison and endpoint excitation bounds. No downloads."""

from pathlib import Path
from tempfile import TemporaryDirectory
import argparse
import gzip
import subprocess
import sys
from energy import HERE, OVERLAP, guard
from inputs import generate
from build import rebuild


def call(src, *args, external=False, transcript=None):
    output = subprocess.check_output(
        [sys.executable, "-BO" if external else "-BOS", src, *args], cwd=src.parent
    )
    if transcript:
        guard(output == transcript.read_bytes(), ("transcript", transcript))
    print("PASS", src.name, flush=True)


def test(opt):
    with TemporaryDirectory() as directory:
        work = Path(directory)
        raw = gzip.decompress((OVERLAP / "coefficients.txt.gz").read_bytes())
        if opt.full:
            rebuild(work, 13, opt.sanitize)
            guard((work / "marginals.out").read_bytes() == raw, "word values")
        else:
            generate(work, 13)
            for code in ("marginals", "resolvent"):
                (work / (code + ".out")).write_bytes(raw)
        call(OVERLAP / "assemble.py", work, "--cut", "13", transcript=OVERLAP / "assemble.txt")
        guard((work / "gram.csv").read_bytes() == (OVERLAP / "gram.csv").read_bytes(), "Gram data")
        call(HERE / "parities.py", transcript=HERE / "parities.txt")
        call(HERE / "certificate.py", work, transcript=HERE / "check.txt")
        call(HERE / "negative.py", work, transcript=HERE / "negative.txt")
        if opt.full or opt.star:
            call(HERE / "localstar.py", transcript=HERE / "localstar.txt")
        if opt.full or opt.alternate:
            call(HERE / "validate.py", work, external=True, transcript=HERE / "validate.txt")
            call(HERE / "certificate.py", "--design", work)
            guard((work / "paths.json").read_bytes() == (HERE / "paths.json").read_bytes(), "design")
            print("PASS regenerated proposals")
    print(
        "PASS. Full word reconstruction",
        opt.full,
        "star",
        opt.full or opt.star,
        "interval",
        opt.full or opt.alternate,
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--star", action="store_true")
    ap.add_argument("--alternate", action="store_true")
    ap.add_argument("--full", action="store_true")
    ap.add_argument("--sanitize", action="store_true")
    options = ap.parse_args()
    guard(options.full or not options.sanitize, "sanitizer requires --full")
    test(options)
