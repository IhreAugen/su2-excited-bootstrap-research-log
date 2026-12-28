"""Apply the established four-direction window estimate to the successful comparisons only."""

import csv
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from fractions import Fraction as Q

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "limit"))
from windows import rates, ratios, demand  # noqa: E402


def revisit(table):
    ratios()
    with TemporaryDirectory() as root:
        out = Path(root) / "accepted"
        with table.open() as src, out.open("x") as dst:
            rows = csv.reader(src)
            w = csv.writer(dst)
            header = next(rows)
            w.writerow(header)
            for row in rows:
                s, g = map(Q, row[-2:])
                demand((s > 0 and g > 0) or (s == g == 0), "status")
                if g:
                    w.writerow(row)
        rates(out)


if __name__ == "__main__":
    revisit(HERE / "six.csv")
