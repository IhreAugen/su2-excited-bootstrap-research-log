"""Run the alternate uncondensed row inequalities on all transitions of graph36."""

import sys
import csv
import gzip
from pathlib import Path
from fractions import Fraction as F

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "profiles"))
from original import raw_graph, demand, verify_raw  # noqa: E402


def audit(path, archive=HERE / "pairs.gz"):
    graph = raw_graph(path)
    print("R kind level retained active_high floor_slack_x1e12")
    with (HERE / "targets.csv").open() as a, gzip.open(archive, "rt") as b:
        for row, line in zip(csv.DictReader(a), b, strict=True):
            R, k, t, *pairs = line.split()
            demand((F(R), k, F(t)) == (F(row["R"]), row["kind"], F(row["value"])), "parameters")
            out = verify_raw(
                graph,
                k,
                F(R),
                F(t),
                pairs,
                reference=F(1035, 1000),
                pressure=54 * F(".0901013"),
                lower=F("4.469"),
            )
            print(R, k, t, *out, flush=True)


if __name__ == "__main__":
    audit(*sys.argv[1:])
