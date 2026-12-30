"""Regenerate all four flux groups of C, both checks and the min-max indices.
Use --keep DIR to retain regenerated raw geometry, or --reuse DIR to start
with the six hash-bound files created in a previous --keep run.
"""

import argparse, hashlib, subprocess, sys
from pathlib import Path
from tempfile import TemporaryDirectory

from flux_buckets import require
from plan import HERE, SPECS


def run(name, *args, expect=None):
    cmd = [sys.executable, "-BO", HERE / name, *args]
    if expect is not None:
        actual = subprocess.check_output(cmd)
        if actual != (HERE / expect).read_bytes():
            print(actual.decode(), flush=True)
            raise ValueError(expect)
        print("PASS", expect, len(actual), "bytes", flush=True)
    else:
        subprocess.run(cmd, check=True)


def replay(raw, work):
    for line in (HERE / "raw.sha256").read_text().splitlines():
        digest, key = line.split()
        with (raw / key).open("rb") as f:
            require(hashlib.file_digest(f, "sha256").hexdigest() == digest, key)
    require((raw / "census.txt").read_bytes() == (HERE / "census.txt").read_bytes())
    print("PASS geometry hashes and census", flush=True)
    run("inputs.py", raw, "60", expect="geometry.txt")
    run("../vertex/cross_local.py", raw / "pc.txt", expect="local.txt")
    run("flux_buckets.py", raw, work, expect="split.txt")
    run("weights.py", "check", work, *SPECS[:3], expect="primary1.txt")
    run("weights.py", "check", work, *SPECS[3:], expect="primary2.txt")
    run("other.py", raw, work, *SPECS, expect="alternate.txt")
    run("plan.py", expect="ranks.txt")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--keep", type=Path)
    mode.add_argument("--reuse", type=Path)
    mode.add_argument("--mini", action="store_true")
    args = parser.parse_args()
    run("faults.py", expect="faults.txt")
    if args.mini:
        return
    with TemporaryDirectory() as tmp:
        raw = args.reuse or args.keep or Path(tmp) / "raw"
        if not args.reuse:
            run("generate.py", raw)
        replay(raw, Path(tmp) / "split")
    print("PASS shifted comparison and physical excitation indices")


if __name__ == "__main__":
    main()
