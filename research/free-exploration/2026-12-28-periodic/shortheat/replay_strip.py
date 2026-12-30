"""Rebuild all strip witnesses. With no arguments also rebuild the input graphs."""

import argparse
from pathlib import Path
from tempfile import TemporaryDirectory
from replay_lift import run


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--cache", type=Path, help="use existing A41 from replay_lift.py --keep DIR"
    )
    args = p.parse_args()
    with TemporaryDirectory() as root:
        root = Path(root)
        if args.cache:
            raw = args.cache.resolve() / "A41"
        else:
            run("replay_lift.py", "--keep", root / "base")
            raw = root / "base" / "A41"
        run("strip.py", expect="strip.txt")
        run("cross_strip.py", expect="cross_strip.txt")
        out = root / "pairs.gz"
        run("strip_rows.py", raw, out, "--generate", expect="strip_rows.txt")
        run("strip_direct.py", raw / "graph.txt", out, expect="strip_direct.txt")
        run("strip_heat.py", expect="strip_heat.txt")


if __name__ == "__main__":
    main()
