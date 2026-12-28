"""Ablate the three improvements at the same times, and test damaged certificates."""

from physical import HERE, Q, SCALE, exponential, early, verify
from transport import paths, vertices, verify as route, refine
from pressure import need
from charges import feed
import csv


def reject(label, f):
    try:
        f()
    except (ValueError, ArithmeticError) as error:
        reason = error.args[0]
        print("rejected", label, reason[0] if isinstance(reason, tuple) else reason)
        return
    raise RuntimeError(label)


def run():
    with (HERE / "table.csv").open() as f:
        data = [list(map(Q, row)) for row in list(csv.reader(f))[1:]]
    ok = [row for row in data if row[-1]]
    row = ok[-1]
    R, T, t, w0, e0, w1, e1, w2, e2, s, g = row
    p = paths()[s]
    target = 1 + Q(exponential(Q(p["start"]) * t / T)[0], SCALE)
    print("R t T", R, t, T, "target_minus_bound_floor_x1e12")
    for magnetic, electric in ((False, False), (False, True), (True, False), (True, True)):
        gap = target - early(R, t, (e0, e1, e2), magnetic, electric)
        print("magnetic", int(magnetic), "electric", int(electric), gap * 10**12 // 1)
        need((gap > 0) == (magnetic and electric), "ablation")
    reject("old space estimate", lambda: route(p, refine=refine))
    reject("larger gap", lambda: verify(*row[:-1], 2 * g))
    reject("understated double pressure", lambda: verify(*row[:8], e2 / 2, s, g))
    reject("wrapping a failed row", lambda: verify(*data[len(ok)][:-1], g))
    reject("cut beyond polygon", lambda: list(vertices(Q(1, 5), Q(1, 50), Q(1, 10), Q(1, 40))))
    sizes = [m for _, _, m in feed()]
    mixed = []
    for line in (HERE / "charges.txt").read_text().splitlines():
        i, a, b = map(int, line.split())
        if sum(v > 0 for v in (sizes[i] - a - b, a, b)) > 1:
            mixed.append((i, sizes[i] - a - b, a, b))
    need(len(mixed) > 0, "counterexample")
    print("mixed count", len(mixed), "index zero one both")
    for z in mixed:
        print(*z)


if __name__ == "__main__":
    run()
