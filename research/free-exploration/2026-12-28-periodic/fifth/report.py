"""Whole-interval fifth-order short-box energy and gap certificate."""

import argparse
import csv
from inputs5 import HERE, small
from check_rows import run
from sumgrams import display, guard


def rows():
    with (HERE / "entries.csv").open() as f:
        data = list(csv.DictReader(f))
    guard(len(data) > 0 and all(int(row["k"]) == 5 for row in data), "trial degree")
    return data


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--gram", action="store_true")
    opt = cli.parse_args()
    values = small()
    if opt.gram:
        display(values)
    else:
        run(values, rows())
