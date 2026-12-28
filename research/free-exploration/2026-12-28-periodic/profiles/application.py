"""Rational polynomial and thermal certificates for all cubic volumes."""

import csv
import sys
from trace_bound import support, tail, Q, THIS, need
from combined import polys, prove

sys.path.insert(0, str(THIS.parent / "anchors"))
from criterion import tests, propose  # noqa: E402


def fee(R, eps, T):
    return eps * T + Q(3, 2) * sum(tail(R, T))


def polynomial(R, loss):
    return polys(R, loss, electric=support)


def run():
    print("R T early first_use floors_x1e12 (polynomial early late) budget gap")
    prev = Q()
    with (THIS / "table.csv").open() as f:
        for line in list(csv.reader(f))[1:]:
            R, T, u, w, e, s, g = map(Q, line)
            need(prev < R and min(w, e, s) > 0, "order")
            prev = R
            margins = prove(polynomial(R, w), R, e)
            a, b, m, gap = tests(R, e, u, T, s, fee)
            need(a > 0 and ((0 < g <= gap and b > 0) or (g == 0 and b < 0)), "decision", R)
            print(R, T, u, m, *(v * 10**12 // 1 for v in [min(margins), a, b]), s, g, flush=True)


if __name__ == "__main__":
    if len(sys.argv) > 1:
        print("R,T,early,loss,eps,budget,gap")
        for v in sys.argv[1:]:
            print(*propose(Q(v), polynomial=polynomial, fee=fee), sep=",", flush=True)
    else:
        run()
