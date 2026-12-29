"""Rejected seed for C and the unsuccessful short-box proposal at 1.01."""

from math import lcm
from pathlib import Path
import sys
import gzip
from box_a import read, support, Q, verify, need, HERE
from form import input_data, residual

TARGET = (Q("1.01"), "gap", Q(".037"))


def make(file):
    from iterate import edges, propose

    data = read()
    weights, it, rho = propose(data, edges(data), TARGET, forms=support)
    print(*TARGET, it, rho)
    with Path(file).open("xb") as out:
        row = " ".join(f"{x}:{y}" for x, y in weights)
        out.write(gzip.compress((row + "\n").encode(), mtime=0))


def check(file=HERE / "failed.gz"):
    c, b, S, v = input_data("106")
    seed = Q(".09454")
    moved = {k: s + 24 * (seed - b) for k, s in S.items()}
    need(min(moved.values()) > 0, "moved")
    _, _, room, price = residual((c, seed, moved, v))
    need(price > room, "pressure control")
    print("C seed final_trial slack_floor_x1e12", seed, (room - price) * 10**12 // 1)
    data = read()
    case = TARGET
    with gzip.open(file, "rt") as f:
        pairs = [tuple(map(int, t.split(":"))) for t in f.read().split()]
    try:
        verify(data, case, pairs, forms=support)
    except ArithmeticError as error:
        tag, key, i, excess = error.args[0]
        need(tag == "row" and key == case and excess < 0, "failed control")
        ids, p, w, d = support(case, data[1], data[3])
        a = case[0] / data[0]
        den = lcm(
            *(
                v.denominator
                for v in [a, *p.values(), *w.values(), *(a * a / cost for cost in d.values())]
            )
        )
        x = pairs[ids.index(i)][0]
        print(
            "A R compression row sector q slack_floor_x1e12",
            case[0],
            case[2],
            i,
            *data[1][i][1:],
            excess * 10**12 // (den * x * x),
        )
    else:
        raise ArithmeticError("proposal no longer fails")


if __name__ == "__main__":
    if sys.argv[1:2] == ["search"]:
        make(sys.argv[2])
        check(sys.argv[2])
    else:
        check(*sys.argv[1:])
