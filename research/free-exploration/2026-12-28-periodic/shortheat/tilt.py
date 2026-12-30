"""Upper envelopes for the entire excited heat trace at r=1.
Legs and Schur loss are identical to those of ring_exact.py.
"""

from fractions import Fraction as Q
from math import ceil
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import shlex
import subprocess
from ring_exact import HERE, demand, dual, errors, exp_up, take, opposite
from surface import ipower_ceil

PARAMETERS = [
    (5, 182000, 162920, 32000),
    (6, 185000, 160100, 17000),
    (10, 200000, 152000, 2464),
    (18, 240000, 146400, 639),
    (50, 255000, 145865, 103),
]
GRID = 10**12


def upper_root(x, n):
    return Q(ipower_ceil(x.numerator * GRID**n, x.denominator, n), GRID)


def one_point(binary, counts, u, tu, zu, cap):
    t, z = Q(tu, 100000), Q(zu, 100000)
    demand(0 < z <= t < u, "times")
    lam = (u - z) / (u - t)
    if lam == Q("1.06"):
        cost = 54 * Q("0.09459")
    else:
        demand(lam == Q("1.023"), "coefficient")
        cost = Q("4.469") * lam**2 - Q(1, 400)
    raw = subprocess.check_output([binary, str(tu), str(zu)], text=True)
    ref = (HERE / "tilted" / f"{u}.txt").read_text()
    print("time and auxiliary times", u, tu, zu, "lambda", lam)
    cubes = opposite(take(raw, ref))
    err = errors(t)
    C, S = [upper_root(upper_root(x, 3) + err, 4) for x in cubes]
    F = sum(n * C ** (54 - m) * S**m for m, n in counts.items())
    ans = F * exp_up(cost * (u - t) - Q("4.47") * u)
    demand(ans < cap, "full trace")
    print("fourth roots ceil x1e12", int(GRID * C), int(GRID * S))
    print("bound ceil x1e6", ceil(ans * 10**6), "<", cap * 10**6)
    return ans


def main():
    counts = dual()
    with TemporaryDirectory() as tmp:
        binary = str(Path(tmp) / "transfer")
        subprocess.run(
            [
                *shlex.split(os.getenv("CXX", "c++")),
                "-std=c++17",
                "-O3",
                "-Wall",
                "-Wextra",
                "-Werror",
                str(HERE / "ring_fixed.cpp"),
                "-o",
                binary,
            ],
            check=True,
        )
        results = {u: one_point(binary, counts, u, *row) for u, *row in PARAMETERS}
    m = Q("4.47") - Q("4.469") + Q(1, 16)
    demand(m == Q("0.0635"), "gap")
    for target, u in [(Q("0.020"), 182), (Q("0.003"), 212)]:
        y = 639 * exp_up(-m * (u - 18))
        demand(y < target and 639 > target * exp_up(m * (u - 19)), "diagnostic")
        print("target", target, "time", u, "bound ceil x1e12", ceil(y * 10**12))
    demand(639 * exp_up(-m * 32) < 84 < results[50], "late comparison")
    print("PASS whole excited trace; the gap continuation wins at 50")


if __name__ == "__main__":
    main()
