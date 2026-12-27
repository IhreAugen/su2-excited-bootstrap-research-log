"""Physical and compressed sufficient thresholds. The compressed heat traces are unknown."""

from fractions import Fraction as F
from math import ceil
import json
from pathlib import Path
import sys

from check import verify, exponential, SCALE

BASE = Path(__file__).resolve().parent
sys.path.insert(1, str(BASE.parent))
from thermal_audit import mean_bounds, loss  # noqa: E402


def main():
    rows = json.loads((BASE / "paths.json").read_text())
    existing = mean_bounds(BASE.parent / "thermal.csv")
    print("a b S_max Tgap   T K   physical_ratio   compressed_ratio   delta   trial_budget")
    print("ratio ceilings in 1e-8, loss ceiling in 1e-12, trial budget floor in 1e-10 per small box")
    for c in rows:
        verify(c)
        a, b = c["start"], c["finish"]
        s = F(c["cap"])
        volume = F(b, a) ** 4
        # For each finite comparison only the smaller box needs a spin error estimate.
        physical = F(exponential(s)[1], SCALE)
        for T, K in {3: [(8, 7), (8, 8)], 4: [(8, 7), (6, 8)], 6: [(6, 7), (6, 8)]}[a]:
            delta = loss(T, a, existing[T, min(4, a)], K)
            # -log(1-delta) <= delta/(1-delta).
            budget = s / volume - delta / (1 - delta)
            required = F(exponential(volume * budget)[1], SCALE) if budget > 0 else None
            print(
                a,
                b,
                c["cap"],
                c["gap"],
                T,
                K,
                ceil(physical * 10**8),
                ceil(required * 10**8) if required else "exhausted",
                ceil(delta * 10**12),
                budget * 10**10 // 1,
            )


if __name__ == "__main__":
    main()
