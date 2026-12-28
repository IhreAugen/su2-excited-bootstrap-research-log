"""Verify the short torus, all cubic periods and retained negative controls."""

from operator_rows import HERE, Q, need
from pathlib import Path
from tempfile import TemporaryDirectory
import argparse
import csv
import sys
import subprocess


def run(script, *args):
    return subprocess.check_output([sys.executable, "-BO", HERE / (script + ".py"), *args])


def check(file, *args):
    out = run(file, *args)
    need(out == (HERE / (file + ".txt")).read_bytes(), "check", file)
    print("PASS", file, flush=True)
    return [z.split() for z in out.decode("ascii").splitlines()]


def required():
    table = check("spectrum")
    i = next(k for k, t in enumerate(table) if t[:2] == ["R", "T"])
    need(table[i - 2 : i] == [["1", "3/200"], ["201/200", "1/1000"]], "unit coupling")
    cases = check("uniform_gap")[1:]
    active = [t for t in cases if Q(t[-1])]
    rates = check("window_test")[3:]
    for t, u in zip(active, rates, strict=True):
        need(t[:2] == u[:2] and int(u[-2]) <= 5698 and int(u[-1]) * 600 >= 10**9, "convergence")
    print("accepted", len(active), "late failures", len(cases) - len(active), flush=True)
    return table, i, cases


def compare(spec, index, cases):
    other = check("alternate_check")
    need(spec[1] == other[2] and spec[3:index] == other[3:index], "minimum")
    for t, u in zip(spec[index + 1 :], other[index + 1 : len(spec)], strict=True):
        need(t[:2] + [t[-1]] == u, "heat", t, u)
    for t, u in zip(cases, other[len(spec) + 1 :], strict=True):
        need(t[:2] + [t[3]] + t[5:7] + [t[-1]] == u[:5] + [u[-1]], "margins", t, u)
    print("PASS two reconstructions, four compression minima in heat, interval margins", flush=True)


def main(options):
    compact = check("operator_rows")[1:]
    check("rejected")
    result = required()
    if options.alternate:
        compare(*result)
    if options.design:
        with (HERE / "table.csv").open() as f:
            bounds = [row["R"] for row in csv.DictReader(f)]
        need(run("uniform_gap", *bounds) == (HERE / "table.csv").read_bytes(), "regenerate intervals")
        print("PASS regenerate intervals", flush=True)
    with TemporaryDirectory() as work:
        folder = Path(work)
        if options.regenerate:
            path = folder / "new.gz"
            run("make", path)
            run("operator_rows", path)
            print("PASS fresh witness pairs", flush=True)
        if options.full or options.supplied:
            from rebuild import run as generate, compare as condense, channels

            if options.full:
                g = generate(folder, False)
                channels(folder, g)
            else:
                g = options.supplied.resolve()
                condense(g, folder)
            reference = check("raw_check", g)[1:]
            need(
                all(
                    x[:4] == y[:4] and min(int(x[5]), int(y[5])) > 0
                    for x, y in zip(compact, reference, strict=True)
                ),
                "counts",
            )
            print("PASS uncondensed and condensed inequalities", flush=True)
    if options.upstream:
        extra = ["--alternate"] if options.alternate else []
        run("../cube2/replay", "--upstream", *extra)
        run("../profiles/replay", *extra)
        print("PASS shortest torus, star and previous interval", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for tag in ("alternate", "design", "regenerate", "upstream"):
        parser.add_argument("--" + tag, action="store_true")
    g = parser.add_mutually_exclusive_group()
    g.add_argument("--supplied", type=Path)
    g.add_argument("--full", action="store_true")
    main(parser.parse_args())
