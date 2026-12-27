"""Reproduce rejected comparisons without changing the accepted rows."""

import json
from pathlib import Path
import argparse
from certificate import entries, verify_row
from energy import HERE, guard, Q
from assemble import read
from check import verify as test_path
from design import build
from contextlib import redirect_stdout
from io import StringIO


def rejected(action, expected):
    try:
        action()
    except (ArithmeticError, ValueError) as error:
        first = error.args[0]
        label = first[0] if isinstance(first, tuple) else first
        guard(label == expected, (label, expected))
        return
    raise ValueError(("accepted", expected))


def tests(data):
    rows = entries()
    routes = json.loads((HERE / "paths.json").read_text())
    for i, cap in [(-4, ".000016"), (-3, ".000024"), (-2, ".0000293")]:
        c = dict(rows[i], eps=cap)
        rejected(lambda: verify_row(data, c, routes[i]), "comparison")
        print("R", c["R"], "rejected comparison at eps", cap)
    for i, s, g, key in [(8, ".000128", "4.64", "output"), (-1, ".0038", ".204", "tail rate")]:
        with redirect_stdout(StringIO()):
            candidate = build(3, 4, s, g, 10)
        rejected(lambda: test_path(candidate), key)
        print("R", rows[i]["R"], "rejected path", 10, s, g, key)
    for param, test, expected in [
        ("R", "0.369", "dual"),
        ("loss", "4.55", "dual"),
        ("a7", "1", "comparison"),
        ("mu", "0.454", "excitation"),
        ("T", "30", "heat"),
        ("T", "40", "heat"),
        ("Tgap", "0.24", "route"),
    ]:
        row = rows[-1].copy()
        row[param] = test
        rejected(lambda: verify_row(data, row, routes[-1]), expected)
        print("last row", param, test, expected)
    base = rows[-1]
    good = []
    for time in range(28, 41):
        try:
            verify_row(data, dict(base, T=str(time)), routes[-1])
        except ValueError as e:
            guard(e.args[0][0] == "heat", "wrong failure mode")
            continue
        good.append(time)
    guard(int(Q(base["T"])) in good, "time sweep")
    print("unchanged cap integer times in [28,40]", *good)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("directory", type=Path)
    opt = ap.parse_args()
    tests(read(opt.directory, 13))
