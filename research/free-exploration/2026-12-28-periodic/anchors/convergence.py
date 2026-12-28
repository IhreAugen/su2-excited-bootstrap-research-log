"""The rejected rows retain their tested paths. Only propagate rows with positive gaps."""

import csv
from fractions import Fraction
from pathlib import Path
from tempfile import TemporaryDirectory
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "limit"))
from windows import ratios, rates, demand  # noqa: E402


def run(src):
    ratios()
    with TemporaryDirectory() as tmp:
        active = Path(tmp) / "accepted.csv"
        with src.open() as f, active.open("x") as g:
            raw = csv.DictReader(f)
            keep = csv.DictWriter(g, fieldnames=raw.fieldnames)
            keep.writeheader()
            for row in raw:
                demand(Fraction(row["budget"]) > 0 and Fraction(row["gap"]) >= 0, "status")
                if Fraction(row["gap"]):
                    keep.writerow(row)
        rates(active)


if __name__ == "__main__":
    run(HERE / "table.csv")
