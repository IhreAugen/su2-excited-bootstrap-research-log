"""Check delayed propagation and independently bracket both costs."""

import sys
from pathlib import Path
from fractions import Fraction as Q
import csv
import subprocess
import argparse
from criterion import paths, DELAY, need, tests, witness, phi, cost

HERE = Path(__file__).resolve().parent


def run(script, *args):
    return subprocess.check_output([sys.executable, "-BO", HERE / (script + ".py"), *args])


def checked(name):
    raw = run(name)
    need(raw == (HERE / (name + ".txt")).read_bytes(), name)
    print("PASS", name, flush=True)
    return [line.split() for line in raw.decode().splitlines()]


def controls():
    times = [min(Q(t) for _, t, j, *_ in p["space"] if j < 0) for p in paths()]
    need(min(times) >= DELAY and min(times) < 2, "early stretch")
    print("paths", len(times), "earliest", min(times), "delay 2 fails")
    with (HERE / "table.csv").open() as f:
        ((R, T, u, w, e, s, g),) = [
            list(map(Q, row)) for row in list(csv.reader(f))[1:] if Q(row[0]) == Q("0.60395")
        ]
    x, _, _ = witness(s)
    a, b, *_ = tests(R, e, u, T, s)
    need(a > 0 and b > 0 and cost(R, e, T) > s and cost(R, e, u) > phi(x)[1], "original test")
    print("same-time ceilings x1e12", *(-(-cost(R, e, t) * 10**12 // 1) for t in (u, T)), "budget", s)
    try:
        tests(R, e, T, u, s)
    except ArithmeticError as z:
        need(z.args[0][0] == "order", "wrong reason")
    else:
        raise ArithmeticError("reversed times")
    print("PASS rejected reversed times")


def main(a):
    controls()
    checked("geometry_guard")
    checked("obstruction")
    primary = checked("criterion")[1:]
    rates = checked("convergence")[3:]
    good = [row for row in primary if Q(row[-1])]
    for line, r in zip(good, rates, strict=True):
        need(line[:2] == r[:2] and int(r[-2]) <= 5698 and int(r[-1]) * 600 >= 10**9, "local")
    print("accepted", len(good), "cost control", len(primary) - len(good), flush=True)
    if a.alternate:
        checked("minors")
        rows = checked("product")[2:]
        for x, y in zip(primary, rows, strict=True):
            need(x[:2] + [x[3]] + x[5:7] + [x[-1]] == y[:5] + [y[-1]], "rounding", x, y)
        print("PASS equal margins", flush=True)
    if a.design:
        need(
            run("criterion", *[v[0] for v in primary]) == (HERE / "table.csv").read_bytes(),
            "parameters",
        )
        print("PASS proposal", flush=True)
    if a.vectors:
        from tempfile import TemporaryDirectory

        with TemporaryDirectory() as root:
            candidate = Path(root) / "fresh.csv"
            run("obstruction", candidate)
            with candidate.open() as f:
                print("PASS rechecked fresh intervals", sum(1 for _ in f), flush=True)
    if a.upstream:
        run("../tiers/replay", *(["--alternate", "--upstream"] if a.alternate else []))
        print("PASS dependencies", flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("alternate", "design", "upstream", "vectors"):
        p.add_argument("--" + name, action="store_true")
    main(p.parse_args())
