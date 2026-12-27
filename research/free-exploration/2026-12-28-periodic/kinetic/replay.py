"""Check both energy estimates and all applications. Optionally rebuild the inputs."""

from pathlib import Path
import subprocess
import sys
import argparse
import csv
from fractions import Fraction as Q

HERE = Path(__file__).resolve().parent


def rerun(script, expected=None):
    data = subprocess.check_output([sys.executable, "-BO", HERE / (script + ".py")])
    if expected and data != (HERE / expected).read_bytes():
        raise ValueError(script)
    print("PASS", script, flush=True)
    return [row.split() for row in data.decode().splitlines()]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("alternate", "design", "upstream"):
        parser.add_argument("--" + name, action="store_true")
    opt = parser.parse_args()
    primary = rerun("estimate", "estimate.txt")[1:]
    rerun("negative", "negative.txt")
    if opt.alternate:
        other = rerun("direct", "direct.txt")[1:]
        for a, b in zip(primary, other, strict=True):
            if a[:2] + a[-2:] != b[:2] + [b[-3], b[-1]]:
                raise ValueError(("margins", a, b))
        print("PASS all rounded costs, endpoints and gaps")
    if opt.design:
        proposed = [list(map(Q, v[:6])) for v in rerun("margins") if Q(v[4]) > 0]
        with (HERE / "table.csv").open() as f:
            supplied = [list(map(Q, row)) for row in list(csv.reader(f))[1:]]
        if proposed != supplied:
            raise ValueError("parameter table")
    if opt.upstream:
        for d in ("recouple", "pairing", "fullgram", "separate"):
            subprocess.run(
                [
                    sys.executable,
                    "-BO",
                    HERE.parent / d / "replay.py",
                    *(["--alternate"] if opt.alternate and d != "recouple" else []),
                ],
                check=True,
            )
