"""Failure witnesses for the new heat rows, the old profile and coarse counting."""

from combined import HERE, Q, need, tail, polys
from graded import parse, rank
from split import bulk_tail
from margins import budgets
import csv


def reject(name, call):
    try:
        call()
    except ArithmeticError as exc:
        print("rejected", name, exc.args[0])
        return
    raise ArithmeticError(name)


def main():
    reject("first moment", lambda: parse(["0 1:12:1/37"]))
    reject("duplicate", lambda: parse(["0 1:12:1/36 1:12:1/36"]))
    reject("negative pivot", lambda: rank({(0, 0): Q(-1)}, [0]))
    reject("off kernel", lambda: rank({(0, 0): 0, (0, 1): 1}, [0, 1]))
    with (HERE / "table.csv").open() as f:
        (entry,) = [row for row in csv.DictReader(f) if Q(row["R"]) == Q(3, 5)]
    R, T, w, e, s, g = map(Q, entry.values())
    old = polys(R, w, 3)[2]
    new = polys(R, w)[2]
    bad = [i for i, z in enumerate(old.bernstein(R)) if z < 0]
    need(old(0) < 0 < min(new.bernstein(R)) and old(R) == new(R), "profile")
    print("Schur at zero, floors 1e12", old(0) * 10**12 // 1, new(0) * 10**12 // 1)
    print("negative Bernstein indices", *bad)
    costs = [T * e + Q(3, 2) * sum(fn(R, T)) for fn in (bulk_tail, tail)]
    need(costs[0] > max(a for a, b in budgets()) and costs[1] < s and g > 0, "coarse")
    print("budget comparison ceilings 1e12", *(-(-a * 10**12 // 1) for a in costs))


if __name__ == "__main__":
    main()
