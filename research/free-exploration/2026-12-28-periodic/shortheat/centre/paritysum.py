"""Flux-parity caps from positive centre insertions and sector-wise chord bounds."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from math import ceil
import sys

HERE = Path(__file__).resolve().parent
Z = HERE.parent
sys.path[:0] = [str(Z / "coupled"), str(Z)]
from budget import job, need
from table import deleted
from sector_heat import SHIFT, decay, shifts
from cross_sector_heat import arb, ctx, rank, shifts as recover


def read(path, replica=False):
    # Read the separately rounded upper bounds with vacuum included.
    lines = path.read_text().splitlines()
    k = 4 * int(replica)
    need(lines[k].startswith("replica" if replica else "samples"), "source")
    u = F(int(lines[k].split("(")[1].split(",")[0]), 10)
    normal, centre = [F(int(x), 10**6) for x in lines[k + 2].split()[-3:-1]]
    sub = F(int(lines[k + 3].split()[2]), 10**6)
    need(0 < sub < centre < normal, "bounds")
    return u, normal, centre, sub


def parity(j, plus):
    def m(i):
        return F(job(i)[0][3], 100000)

    # Even total parity. The odd short-axis sectors are omitted if requested.
    tails = {0: 1, 1: 12, 2: 14, 3: 15, 4: 14, 5: 15, 6: 16, 7: 17}
    heads = [Counter(), Counter()]
    mult = {3: 36, 7: 18, 5: 18, 6: 18}
    ranks = [1] + [sum(mult[z] for z in deleted(i)) for i in (18, 19)] + [90]
    need(ranks == [1, 54, 72, 90], "codimension")
    for k, i in enumerate((20, 18, 19)):
        heads[0][m(i)] += ranks[k + 1] - ranks[k]
    heads[1][m(13)] += 12
    if not plus:
        a, b = (0, 3, 3), (1, 1, 4)
        for x, y in product(b if j else a, b if j == 2 else a):
            heads[1][m(2 + x + y)] += 1
        heads[1][m(11)] += 36
    rates = [
        min(
            m(key)
            for s, key in tails.items()
            if (not plus or s % 2 == 0) and s.bit_count() % 2 == i
        )
        for i in range(2)
    ]
    need(rates[0] > rates[1] and all(max(h) < c for h, c in zip(heads, rates)), "rates")
    return heads, rates


def number(y):
    return arb(y.numerator) / y.denominator


def comparison(j, plus, T, entry, split=True):
    u, A, X, K = entry
    T = F(T)
    need(T >= u, "starting time")
    heads, speeds = parity(j, plus)
    if not split:
        speeds[0] = speeds[1]
    # Only terms below a group's rate need their own correction.
    R = (A + X) / 2 if plus else A
    B = [R / 2 - K, R / 2]
    D = T - u

    def enclose(up):
        head = F()
        rest = F()
        for h, c, r in zip(heads, speeds, B, strict=True):
            h = {m: n for m, n in h.items() if m < c}
            head += sum(n * decay(m * T, up) for m, n in h.items())
            rem = r - sum(n * decay(m * u, not up) for m, n in h.items())
            need(rem > 0, "bookkeeping")
            rest += rem * decay(D * c, up)
        v = decay(T * SHIFT[j], up)
        return (head + rest) * v, head * v, rest * v

    lo = enclose(False)[0]
    hi, H, C = enclose(True)

    # Independent arrangement. Sum the Fourier expansion at zero-flux
    # insertion and add only the positive defects, evaluated with Arb.
    def exp(t):
        return (-number(t)).exp()

    p, c = map(lambda a: exp(D * a), speeds)
    z = number(R) * (p + c) / 2 - number(K) * p
    for h, s, e in zip(heads, speeds, [p, c], strict=True):
        for m, n in h.items():
            if m < s:
                z += n * exp(u * m) * (exp(D * m) - e)
    z *= exp(SHIFT[j] * T)
    need(number(lo) <= z <= number(hi), "comparison", T)
    return hi, H, C, lo


def run():
    ctx.prec = 384
    rank()
    shifts()
    for j, b in enumerate(recover()):
        need(int((b * 10**6).unique_fmpz()) == SHIFT[j] * 10**6, "true vacuum")
    for rep in (False, True):
        for entry in [
            read(Z / "patch16" / "ledger.txt", rep),
            read(HERE / "ledger.txt", rep),
        ]:
            u, A, X, K = entry
            need(u in (F("3.8"), F("4.2")), "times")
            print(
                "sample" if not rep else "replica",
                "time",
                u,
                "A X K x1e6",
                *(x * 10**6 for x in (A, X, K)),
            )
            for j in range(3) if not rep and u == F("3.8") else [2]:
                for plus in (False, True):
                    goal = F(".003" if plus else ".020")

                    def value(t, b=True):
                        return comparison(j, plus, t, entry, b)

                    first = next(t for t in range(6, 32) if value(t)[0] < goal)
                    need(value(first - 1)[3] > goal, "previous")
                    print(
                        "j plus first",
                        j,
                        int(plus),
                        first,
                        "T upper head rest unsplit x1e6",
                    )
                    for t in [5, F(11, 2), 6, first - 1, first]:
                        h, x, z, _ = value(t)
                        y = value(t, False)[0]
                        need(h < y, "improvement", j, plus, t)
                        print(t, *(ceil(v * 10**6) for v in (h, x, z, y)))
    print("PASS parity and shifted budgets")


if __name__ == "__main__":
    run()
