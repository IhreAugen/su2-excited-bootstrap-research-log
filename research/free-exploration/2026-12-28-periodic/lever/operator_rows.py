"""Use a certified pressure at 207/200 on the 54-face short box, at different target couplings."""

from fractions import Fraction as Q
from pathlib import Path
import sys
import gzip
import csv

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "profiles"))
from rows import need, verify, read  # noqa: E402

REFERENCE = Q(207, 200)
UPPER = Q(901013, 10**7)
BASE = Q(223, 50)
LOWER = Q(4469, 1000)
KINDS = ("gap", "gt6", "gt12", "gt27", "ramp")


def targets():
    with (HERE / "targets.csv").open() as f:
        for row in csv.DictReader(f):
            R, k, m = Q(row["R"]), row["kind"], Q(row["value"])
            need(0 < R < REFERENCE and k in KINDS and m > 0, "value")
            yield R, k, m


def system(case, labels, levels):
    R, key, m = case
    ratio = R / REFERENCE

    def p(q):
        h = Q(q, 4)
        if key == "ramp":
            return h + BASE * R * R - m * min(h, Q(37, 4)) - (1 - ratio) * max(0, h - Q(37, 4))
        return h + LOWER * R * R - m

    def w(q):
        return ratio * (Q(q, 4) + 54 * UPPER)

    def keep(s, q):
        if key == "ramp":
            return s == 0
        return q > {"gap": 0, "gt6": 6, "gt12": 12, "gt27": 27}[key]

    need(0 < R < REFERENCE and p(38) - w(38) >= p(37) - w(37) > 0, "infinite tail", case)
    ids = [i for i, (_, s, q) in enumerate(labels) if keep(s, q)]
    energies = {labels[i][2] for i in ids}
    need(ids and min(p(q) for q in energies) > 0, "low", case)
    return (
        ids,
        {q: p(q) for q in energies},
        {q: w(q) for q in energies},
        {q: p(q) - w(q) for q in levels},
    )


def stream(path):
    with gzip.open(path, "rt") as f:
        for case, line in zip(targets(), f, strict=True):
            r, kind, value, *pairs = line.split()
            need((Q(r), kind, Q(value)) == case, "order")
            yield case, pairs


def run(path):
    data = read()
    print("R kind level rows contact floor_slack_x1e12 max_x")
    for case, words in stream(path):
        pairs = [tuple(map(int, z.split(":"))) for z in words]
        print(*case, *verify(data, case, pairs, forms=system), flush=True)


if __name__ == "__main__":
    run(sys.argv[1] if len(sys.argv) > 1 else HERE / "pairs.gz")
