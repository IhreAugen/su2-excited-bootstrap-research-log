"""Check the two-weight inequalities and the delayed two-time criterion."""

import argparse
import csv
import sys
import subprocess
from tempfile import TemporaryDirectory
from pathlib import Path
from rows import THIS, need, verify, read, records, Q


def run(file, *args):
    return subprocess.check_output([sys.executable, "-BO", THIS / (file + ".py"), *args])


def checked(name, *args):
    raw = run(name, *args)
    need(raw == (THIS / (name + ".txt")).read_bytes(), name)
    print("PASS", name, flush=True)
    return [line.split() for line in raw.decode().splitlines()]


def guards():
    case, pairs = next(records())
    data = read()
    for tag, trial, weights in [
        ("pair", case, [(1, 2)] + pairs[1:]),
        ("row", case, [(x, x) for x, y in pairs]),
        ("infinite tail", (case[0], case[1], Q(2)), pairs),
    ]:
        try:
            verify(data, trial, weights)
        except ArithmeticError as exc:
            need(exc.args[0][0] == tag, exc)
            print("PASS rejects", tag)
        else:
            raise ArithmeticError(("missed", tag))


def main(options):
    guards()
    checked("rows")
    extra = checked("obstacle")
    need(int(extra[-1][-1]) < 0, "separation")
    sample = checked("trace_bound")[2:]
    trial = checked("application")[1:]
    rates = checked("windows")[3:]
    ok = [item for item in trial if Q(item[-1])]
    for item, entry in zip(ok, rates, strict=True):
        need(
            item[:2] == entry[:2] and int(entry[-2]) <= 5698 and int(entry[-1]) * 600 >= 10**9, "window"
        )
    print("accepted", len(ok), "cost controls", len(trial) - len(ok), flush=True)
    if options.alternate:
        audit = checked("independent")
        for item, other in zip(sample, audit[3 : 3 + len(sample)], strict=True):
            need(item[:3] + [item[-1]] == other, "trace", item, other)
        for item, other in zip(trial, audit[4 + len(sample) :], strict=True):
            need(
                item[:2] + [item[3]] + item[5:7] + [item[-1]] == other[:5] + [other[-1]],
                "interval",
                item,
                other,
            )
        print("PASS mass, heat ceilings and both margins", flush=True)
    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        if options.design:
            with (THIS / "table.csv").open() as f:
                points = [r["R"] for r in csv.DictReader(f)]
            need(run("application", *points) == (THIS / "table.csv").read_bytes(), "design")
            print("PASS interval design", flush=True)
        if options.regenerate:
            weights = root / "new.gz"
            run("iterate", weights)
            run("rows", weights)
            print("PASS fresh weight pairs", flush=True)
        if options.full or options.supplied:
            from rebuild import run as build, compare, channels

            if options.supplied:
                path = options.supplied.resolve()
                compare(path, root)
            else:
                path = build(root, False)
            checked("original", path)
            if options.alternate:
                cuts = checked("minors", path)
                need(cuts[2][-1] == extra[-1][-1] and cuts[1][-1] != "0", "comparison")
                for item in cuts[3:]:
                    need(
                        any(
                            row[:3] == item[:3] and row[3] == "0" and row[-1] == item[-1]
                            for row in extra[1:]
                        ),
                        "obstruction",
                    )
                print("PASS level multiplier obstructions", flush=True)
            if options.full:
                channels(root, path)
        if options.upstream:
            mode = ["--alternate", "--upstream"] if options.alternate else ["--upstream"]
            run("../anchors/replay", *mode)
            print("PASS historical intervals and propagation inputs", flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for flag in ("alternate", "upstream", "design", "full", "regenerate"):
        p.add_argument("--" + flag, action="store_true")
    p.add_argument("--supplied", type=Path)
    main(p.parse_args())
