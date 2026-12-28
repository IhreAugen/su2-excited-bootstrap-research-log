"""Exact polynomial, heat and all-period checks with fixed input parameters."""

from candidate import HERE, Q, polys
from estimate import need, tail, prove, paths, verify
import csv


def certify(src):
    print("R T floor cap dual norm trial bias (floors x1e12) delta_ceil_x1e12 gap")
    used = set()
    book = paths()
    prev = Q(0)
    for line in list(csv.reader(src))[1:]:
        R, T, y, b, s, g = map(Q, line)
        need(min(T, y, b, s, g) > 0 and prev < R <= Q(".64"), "table")
        prev = R
        floors = prove(polys(R, y), R, b)
        cost = T * b + Q(3, 2) * sum(tail(R, T))
        (entry,) = [e for e in book if Q(e["budget"]) == s]
        need(cost < s and g * T <= Q(entry["gap"]), ("budget", R))
        if s not in used:
            verify(entry)
            used.add(s)
        print(R, T, *(u * 10**12 // 1 for u in floors), -(-cost * 10**12 // 1), g, flush=True)
    need(used, "empty table")


if __name__ == "__main__":
    with (HERE / "table.csv").open() as src:
        certify(src)
