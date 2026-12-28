"""Check the entry scale for local trace norm convergence on every accepted path."""

from rational import Q, HERE, demand, check, book
import csv
import sys

sys.path.insert(0, str(HERE.parent / "limit"))
from windows import ratios  # noqa: E402


def run():
    ratios()
    print("s g t h minimum_period exponent_per_link_floor_x1e9")
    by = {}
    for row in book():
        check(row)
        s, g, t = map(Q, [row["budget"], row["gap"], row["tail"]])
        h = row["sides"][-2]
        rate = g * t / (4 * h)
        demand(s not in by and g * t >= 19 and rate >= Q(1, 300) and h <= 4299, "convergence")
        by[s] = g
        print(s, g, t, h, 2 * h, rate * 10**9 // 1)
    with (HERE / "table.csv").open() as f:
        for v in csv.DictReader(f):
            demand(Q(v["gap"]) * Q(v["T"]) <= by[Q(v["budget"])], "matching exponent")


if __name__ == "__main__":
    run()
