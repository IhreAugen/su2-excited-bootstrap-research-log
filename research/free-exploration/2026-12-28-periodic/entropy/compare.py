"""Recheck the old barriers and new ones before comparing the implied trace budgets."""

from pathlib import Path
from fractions import Fraction as F
from math import ceil
import sys
import csv
import json
from verify import rows, require, check_barrier
from thermal_audit import loss, mean_bounds

BASE = Path(__file__).resolve().parent
sys.path.insert(1, str(BASE.parent / "ratios"))
from check import SCALE, exponential  # noqa: E402


def threshold(L, B, s, delta):
    volume = F(B, L) ** 4
    budget = F(s) / volume - delta / (1 - delta)
    if budget <= 0:
        return "exhausted", budget
    goal = F(exponential(volume * budget)[1], SCALE)
    return ceil(10**8 * goal), budget


def main():
    original = mean_bounds(BASE.parent / "thermal.csv")
    entropy = rows(BASE / "barriers.csv")
    cases = json.loads((BASE.parent / "ratios" / "paths.json").read_text())
    print(
        "K=7. ell b cap Tgap T   old_loss new_loss x 1e12   old_ratio new_ratio x 1e8    new_trial_floor x 1e10"
    )
    for c in cases:
        L, B = c["start"], c["finish"]
        T = 6 if L == 6 else 8
        old = loss(T, L, original[T, min(L, 4)], 7)
        y = entropy[min(L, 4), T][0]
        delta = loss(T, L, y, 7)
        require(0 < delta < old < 1, ("comparison", L, T))
        prior, _ = threshold(L, B, c["cap"], old)
        new, budget = threshold(L, B, c["cap"], delta)
        print(
            L,
            B,
            c["cap"],
            c["gap"],
            T,
            ceil(old * 10**12),
            ceil(delta * 10**12),
            prior,
            new,
            budget * 10**10 // 1,
        )
    changed = 0
    with (BASE / "barriers.csv").open() as f:
        for ell, t, *row in list(csv.reader(f))[1:]:
            for i in (3, 5, 8, 10):
                bad = row.copy()
                bad[i] = str(F(bad[i]) * F(999, 1000))
                try:
                    check_barrier(int(ell), int(t), bad)
                except ArithmeticError:
                    changed += 1
                    continue
                raise AssertionError("weakened row accepted")
    print(changed, "downward perturbations rejected")


if __name__ == "__main__":
    main()
