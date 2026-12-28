"""Verify the new handoff, optionally using both arithmetic backends and upstream models."""

from pathlib import Path
from fractions import Fraction as Q
import subprocess
import sys
import argparse
import csv

HERE = Path(__file__).resolve().parent


def check(ok, key):
    if not ok:
        raise ValueError(key)


def run(script, *args):
    return subprocess.check_output([sys.executable, "-BO", HERE / script, *args])


def verify(script, filename):
    data = run(script + ".py")
    check(data == (HERE / filename).read_bytes(), script)
    print("PASS", script, flush=True)
    return [line.split() for line in data.decode().splitlines()[1:]]


def compare():
    data = {}
    for file in ("table.csv", "unpassed.csv"):
        with (HERE / file).open() as f:
            for row in list(csv.reader(f))[1:]:
                check(Q(row[0]) not in data, "duplicate")
                data[Q(row[0])] = row
    rows = run("candidate.py", *(data[x][0] for x in sorted(data)))
    for k, v in zip(sorted(data), rows.decode().splitlines(), strict=True):
        row = data[k]
        vals = list(map(Q, v.split()))
        check(vals[: len(row)] == list(map(Q, row)) and (vals[4] > 0) == (len(row) == 6), ("design", k))
    print("PASS regenerated parameters", len(data), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("alternate", "upstream", "design"):
        p.add_argument("--" + name, action="store_true")
    args = p.parse_args()
    verify("short", "values.txt")
    left = verify("verify", "rational.txt")
    verify("reject", "negative.txt")
    local = verify("local_state", "local.txt")[2:]
    for i, j in zip(left, local, strict=True):
        check(i[:2] == j[:2] and int(j[-1]) > 10**9 // 300 and int(j[-2]) <= 3984, "limit")
    if args.alternate:
        right = verify("columns", "arb.txt")
        for a, b in zip(left, right, strict=True):
            check(a[:2] + a[-2:] == b[:2] + [b[-3], b[-1]], ("cost", a, b))
        print("PASS independently rounded costs", len(left), flush=True)
    if args.upstream:
        for d in ("longer", "fullgram", "recouple", "pairing", "separate", "limit"):
            cmd = ["--order", "6"] if d == "pairing" else []
            if args.alternate and d in ("fullgram", "pairing", "separate"):
                cmd += ["--alternate"]
            run("../" + d + "/replay.py", *cmd)
            print("PASS", d, flush=True)
    if args.design:
        compare()
