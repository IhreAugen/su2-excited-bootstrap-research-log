"""Four successive directional comparisons for a (3+1)-dimensional heat trace.

This verifies scalar implications. No interacting value of Q is an input.
The seed field below is always 1-Q. State variables are U = exp(S)-1.
"""

from fractions import Fraction as F
from math import ceil
from pathlib import Path
import argparse
import csv
import sys

SCALE = 10**18
D = 4
STOP = F(1, 16)


def guard(ok, reason):
    if not ok:
        raise ArithmeticError(reason)


def up(x):
    return F(ceil(x * SCALE), SCALE)


def square(u):
    """If a has impurity <= u, then the doubled direction has impurity <= square(u)."""
    guard(0 <= u and u * u < 2, ("outside squaring estimate", u))
    return u * u / (2 - u * u)


def compose(edges):
    """A product of d single-direction ratios with successive exponents 8,4,2,1."""
    prod = F(1)
    for v in edges:
        prod = prod**2 * (1 + v)
    return prod - 1


def initial(epsilon):
    guard(0 <= epsilon < 1, "total defect")
    u = [up(epsilon / (1 - epsilon))]
    for _ in range(1, D):
        if u[-1] >= 1:
            break
        u.append(up((1 + u[-1]) ** 2 * (1 + square(u[-1])) - 1))
    return u


def compare(epsilon, *, restart=False, limit=40):
    """Restart=True discards all mixed-scale information after each round."""
    u = initial(epsilon)
    for k in range(limit):
        if max(u[-D:]) <= STOP:
            return k, "success", u
        if max(u[-D:]) >= 1:
            return k, "estimate too large", u
        if restart:
            v = up(compose([square(x) for x in u[-D:]]))
            if v >= 1:
                return k + 1, "estimate too large", u + [v]
            u.extend(initial(v / (1 + v)))
        else:
            for _ in range(D):
                u.append(up(compose([square(x) for x in u[-D:]])))
                if u[-1] >= 1:
                    return k + 1, "estimate too large", u
    return limit, "not certified", u


def check_stride(edges, limit=40):
    """Optional edge-resolved certificate with a fixed cycling order."""
    guard(len(edges) == D and min(edges) >= 0, "initial edges")
    a = list(edges)
    history = []
    for j in range(limit):
        window = []
        for i in range(D):
            w = up(compose(a[-D:]))
            window.append(w)
            if w >= 1:
                return j, "estimate too large", history + window
            a.append(up(square(w)))
        history.extend(window)
        if max(window) <= STOP:
            return j, "success", history
    return limit, "not certified", history


def boundary(den, restart):
    # This brackets success of the chosen scalar algorithm (including its stop limit).
    left, right = 0, den // 20

    def ok(k):
        return compare(F(k, den), restart=restart)[1] == "success"

    guard(ok(left) and not ok(right), "initial bracket")
    while right - left > 1:
        mid = (left + right) // 2
        if ok(mid):
            left = mid
        else:
            right = mid
    guard(ok(left) and not ok(right), "final bracket")
    return left, right


def run(out):
    print("state is exp(S)-1, scale", SCALE, "block length", D, "threshold", STOP, file=out)
    for epsilon in map(F, ["1/450", "1/69", "1/50", "1/48", "21/1000", "2112/100000", "21124/1000000"]):
        for restart in (True, False):
            k, status, u = compare(epsilon, restart=restart)
            method = "restart" if restart else "sliding"
            print("1-Q", epsilon, method, status, "round", k, "last bound", u[-1], file=out)
            if status == "success":
                guard(max(u) <= F(1, 2) and max(u[-D:]) <= STOP, "coverage")
                print("gap at least log(2)/(%d T)" % (2**k), file=out)
    for restart in [True, False]:
        print(
            "accepted/rejected grid points out of 10^8",
            "restart" if restart else "sliding",
            *boundary(10**8, restart),
            file=out,
        )
    print("conditional example with four equal edge impurities 1/128", file=out)
    small = F(1, 128)
    k, status, path = check_stride([small] * 4)
    print("total defect", 1 - 1 / (1 + small) ** 15, status, "round", k, "peak", max(path), file=out)


def witness(filename):
    with filename.open("x", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["one_minus_Q", "index", "upper_times_1e18"])
        for epsilon in map(F, ["1/50", "1/48", "21/1000", "2112/100000"]):
            _, status, u = compare(epsilon)
            guard(status == "success", epsilon)
            writer.writerows((str(epsilon), i, int(x * SCALE)) for i, x in enumerate(u))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--save", type=Path, help="write a new CSV of upper bounds")
    opt = ap.parse_args()
    run(sys.stdout)
    if opt.save:
        witness(opt.save)
