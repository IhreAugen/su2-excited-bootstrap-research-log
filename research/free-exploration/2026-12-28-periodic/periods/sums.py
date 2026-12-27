"""Assemble Taylor coefficients after the independent signed-word calculations."""

from collections import Counter, defaultdict
import csv
from fractions import Fraction as F
from pathlib import Path

CAPS = {2: 10, 3: 14, 4: 14, 5: 14, 6: 14, 7: 14}


def check(ok, what):
    if not ok:
        raise ArithmeticError(what)


def coefficients(folder):
    with (folder / "pressure.in").open() as f:
        orders = []
        for raw in f:
            i, line, n, *w = map(int, raw.split())
            check(i == len(orders) and not line and len(w) == 4 * n, ("feed", i))
            check(
                all(a and a <= 60 and not m % 2 for a, m in Counter(map(abs, w)).items()),
                ("link degrees", i),
            )
            for p in range(0, 4 * n, 4):
                check(len(set(map(abs, w[p : p + 4]))) == 4, ("square", i))
            orders.append(n)
    vals = []
    with (folder / "route.out").open() as f:
        for line in f:
            i, a = line.split()
            check(int(i) == len(vals), ("coefficient", i))
            vals.append(F(a))
    check(len(orders) == len(vals), "missing outputs")
    seen = set()
    totals = defaultdict(F)
    absolute = defaultdict(F)
    terms = Counter()
    with (folder / "weights.csv").open() as f:
        for row in csv.DictReader(f):
            L, n, i = map(lambda name: int(row[name]), ("L", "n", "id"))
            w = F(row["weight"])
            check(0 <= i < len(vals) and n == orders[i] and w and 2 * L <= n <= CAPS[L], row)
            check((L, i) not in seen, "duplicate net weight")
            seen.add((L, i))
            totals[L, n] += w * vals[i]
            absolute[L, n] += abs(w * vals[i])
            terms[L, n] += 1
    check(len({i for _, i in seen}) == len(vals), "unweighted input")
    diff = {}
    with (folder / "pressure.csv").open("x", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(
            [
                "L",
                "n",
                "net_word_count_L",
                "abs_after_word_grouping_L",
                "excess_L",
                "excess_2L",
                "difference",
                "partial_sum_at_one",
            ]
        )
        for L, m in CAPS.items():
            y = F()
            for n in range(1, m + 1):
                # For 2L >= 8, no corrections at the computed orders.
                check(n < 4 * L or n <= CAPS[2 * L], "missing large torus")
                d = totals[L, n] - totals[2 * L, n]
                diff[L, n] = d
                y += d
                writer.writerow(
                    [L, n, terms[L, n], absolute[L, n], totals[L, n], totals[2 * L, n], d, y]
                )
    return diff


def audit(folder, diff, belts):
    # Independent leading terms are read only after the accumulation.
    lead = {
        int(r[0]): 2 * F(r[2]) / int(r[0])
        for line in belts.read_text().splitlines()[1:]
        if (r := line.split())
    }
    sheets = {
        int(r[0]): F(r[2])
        for line in (folder / "sheet.txt").read_text().splitlines()[1:]
        if (r := line.split())
    }
    for L, n in CAPS.items():
        check(all(not diff[L, k] for k in range(1, 2 * L)), ("before belt", L))
        if L >= 3:
            check(diff[L, 2 * L] == lead[L], ("belt", L))
        for k in range(1, n + 1, 2):
            if not L % 2 or k < L * L:
                check(not diff[L, k], ("odd", L, k))
        if L % 2 and L * L <= n:
            check(diff[L, L * L] == sheets[L], ("first odd", L))
    check(diff[2, 4] == F(1, 3780) - F(2, 8424) + sheets[2], "two-contact cycle")
    print("leading belt coefficients match at L=3..7")
    print("first odd sheet matches at L=3, two-contact ring plus sheet matches at L=2")
    print("Finite Taylor polynomials only. No estimate of the r=1 error.")
    print("L  order  r=1 polynomial  scaled by 16*3*L^3*6  second_even/(L*first)")
    for L, n in CAPS.items():
        y = sum(diff[L, j] for j in range(1, n + 1))
        ratio = "--"
        if 3 <= L and 2 * L + 2 <= n:
            ratio = "%.10f" % float(diff[L, 2 * L + 2] / (L * diff[L, 2 * L]))
        print(L, n, "%.12e" % float(y), "%.12e" % float(288 * L**3 * y), ratio)


if __name__ == "__main__":
    import sys

    folder = Path(sys.argv[1])
    data = coefficients(folder)
    audit(folder, data, Path(__file__).resolve().parents[1] / "belt.txt")
