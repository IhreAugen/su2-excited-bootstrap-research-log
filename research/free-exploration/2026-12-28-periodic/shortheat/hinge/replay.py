"""Regenerate C60, compare both polar certificates and the S29 thermal updates."""

from pathlib import Path
import argparse, hashlib, subprocess, sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
BOX = HERE.parent / "smallbox"


def run(tool, *args, log=None):
    cmd = [sys.executable, "-BO", tool, *args]
    if log is None:
        subprocess.run(cmd, check=True)
    else:
        b = subprocess.check_output(cmd)
        if b != log.read_bytes():
            print(b.decode(), flush=True)
            raise ValueError(log)
        print("PASS", log.name, len(b), "bytes", flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    m = p.add_mutually_exclusive_group()
    m.add_argument("--reuse", type=Path)
    m.add_argument("--keep", type=Path)
    m.add_argument("--thermal", action="store_true")
    args = p.parse_args()
    run(HERE / "thermal.py", log=HERE / "thermal.txt")
    if args.thermal:
        return
    with TemporaryDirectory() as tmp:
        raw = args.reuse or args.keep or Path(tmp) / "raw"
        if args.reuse is None:
            run(BOX / "generate.py", raw)
        for line in (BOX / "raw.sha256").read_text().splitlines():
            sha, name = line.split()
            with (raw / name).open("rb") as f:
                if hashlib.file_digest(f, "sha256").hexdigest() != sha:
                    raise ValueError(name)
        print("PASS S24 input hashes", flush=True)
        base = Path(tmp) / "base"
        work = Path(tmp) / "work"
        run(BOX / "flux_buckets.py", raw, base, log=BOX / "split.txt")
        run(HERE / "bound.py", "prepare", raw, base, work, log=HERE / "prepare.txt")
        run(HERE / "bound.py", "check", raw, base, work, log=HERE / "primary.txt")
        run(HERE / "reconstruct.py", raw, base, work, log=HERE / "alternate.txt")


if __name__ == "__main__":
    main()
