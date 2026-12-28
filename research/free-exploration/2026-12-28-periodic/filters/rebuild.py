"""Rebuild the 36-quarter graph and check the spin and orbit counts independently."""

from condense import HERE, SOURCE, CUT, need
from pathlib import Path
from tempfile import TemporaryDirectory
import sys
import gzip
import os
import argparse
import shlex
import subprocess


def edit(text, a, b):
    need(text.count(a) == 1, "source drift", a)
    return text.replace(a, b)


def channels(root, path):
    # Keep the older unit test untouched, and enable its census check at 36.
    src = (SOURCE / "channels.py").read_text()
    src = edit(src, "if limit == 32:", f"if limit == {CUT}:")
    src = edit(src, 'HERE.parent / "projections"', f"Path({str(HERE.parent / 'projections')!r})")
    (root / "channels.py").write_text(src)
    (root / "census.txt").write_bytes((HERE / "census.txt").read_bytes())
    subprocess.run([sys.executable, "-BOS", root / "channels.py", path, str(CUT)], check=True)


def build(root, mode, san):
    src = (SOURCE / (mode + ".cpp")).read_text()
    if mode == "count":
        src = edit(src, "limit=32;", f"limit={CUT};")
    (root / (mode + ".cpp")).write_text(src)
    flags = (
        ["-O1", "-g", "-fsanitize=address,undefined", "-fno-sanitize-recover=all"] if san else ["-O3"]
    )
    tool = root / mode
    subprocess.run(
        [
            *shlex.split(os.environ.get("CXX", "c++")),
            "-std=c++17",
            "-Wall",
            "-Wextra",
            *flags,
            tool.with_suffix(".cpp"),
            "-o",
            tool,
        ],
        check=True,
    )
    return tool


def compare(path, root):
    dst = root / "compressed.gz"
    output = subprocess.check_output([sys.executable, "-BOS", HERE / "condense.py", path, dst])
    need(output == (HERE / "condensed.txt").read_bytes(), "counts and hash")
    need(
        gzip.decompress(dst.read_bytes()) == gzip.decompress((HERE / "low.gz").read_bytes()),
        "coefficients",
    )
    print("PASS exact elimination by energy", flush=True)


def run(root, san):
    counter = build(root, "count", san)
    need(subprocess.check_output([counter]) == (HERE / "census.txt").read_bytes(), "binary census")
    print("PASS independent census", flush=True)
    listing = root / "all"
    with listing.open("xb") as f:
        subprocess.run([build(root, "edges", san), str(CUT)], stdout=f, check=True)
    compare(listing, root)
    return listing


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--channels", action="store_true")
    parser.add_argument(
        "--supplied", type=Path, help="read an existing raw graph and skip the two generators"
    )
    parser.add_argument("--sanitize", action="store_true")
    args = parser.parse_args()
    need(not (args.supplied and args.sanitize), "sanitize requires regeneration")
    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        if args.supplied:
            path = args.supplied.resolve()
            compare(path, root)
        else:
            path = run(root, args.sanitize)
        if args.channels:
            channels(root, path)
