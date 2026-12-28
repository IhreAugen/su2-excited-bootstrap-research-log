"""Uniform pressure and thermal tests using the comparison at 207/200."""

import csv
import sys
from spectrum import HERE, support, tail, REFERENCE, Q, need
from combined import polys, prove

sys.path.insert(0, str(HERE.parent / "anchors"))
from criterion import tests, propose  # noqa: E402

SHORT = ("0", ".0349", ".0756", ".0642", ".1659", ".2196", ".7019")
LONG = ("0", ".00173", ".00248", ".00474", ".00039", ".02935", ".089", ".37311")


def polynomial(R, loss):
    return polys(R, loss, amplitude=10, electric=support, short=SHORT, long=LONG)


def fee(R, e, T):
    return T * e + Q(3, 2) * sum(tail(R, T))


def suggest(R):
    start = int(31 / (1 - R / REFERENCE)) + 1
    return propose(R, polynomial=polynomial, fee=fee, minimum=start)


def run():
    prev = Q()
    print("R T u first_use floor_x1e12 (polynomial early late) budget gap")
    with (HERE / "table.csv").open() as f:
        for row in list(csv.reader(f))[1:]:
            R, T, u, w, e, s, g = map(Q, row)
            need(prev < R and min(T, u, w, e, s) > 0, "positive")
            margins = prove(polynomial(R, w), R, e)
            a, b, first, gap = tests(R, e, u, T, s, fee)
            need(a > 0 and ((0 < g <= gap and b > 0) or (g == 0 and b < 0)), "test", R)
            print(R, T, u, first, *(m * 10**12 // 1 for m in (min(margins), a, b)), s, g, flush=True)
            prev = R


if __name__ == "__main__":
    if len(sys.argv) > 1:
        print("R,T,early,loss,eps,budget,gap")
        for t in sys.argv[1:]:
            print(*suggest(Q(t)), sep=",", flush=True)
    else:
        run()
