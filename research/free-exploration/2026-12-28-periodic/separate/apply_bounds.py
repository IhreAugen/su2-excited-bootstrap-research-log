"""Previous trial states and energy margins. Only the propagation proof has changed."""

from pathlib import Path
import sys
import csv
import json
from fractions import Fraction as Q

HERE = Path(__file__).resolve().parent
OLD = HERE.parent / "half"


def select():
    table = json.loads((HERE / "paths.json").read_text())
    paths = {Q(v["budget"]): Q(v["gap"]) for v in table}
    with (OLD / "table.csv").open() as f:
        rows = list(csv.reader(f))[1:]
    for R, T, loss, eps, s, _ in rows:
        yield R, T, loss, eps, s, paths[Q(s)] / Q(T)
    # Deliberately use the parameter sets which exceeded the old propagation budget.
    yield ".506", "15", ".97339", ".00053583", ".0084", "1/60"
    yield ".507", "15.1", ".97967", ".00055032", ".00871", "9/1510"


def primary():
    from prove import paths, verify

    sys.path.insert(0, str(OLD))
    from uniform import compare, prove, tail, guard

    table = paths()
    print("R T cost_ceil_x1e12 budget gap")
    for row in select():
        R, T, loss, eps, s, g = map(Q, row)
        guard(0 < R <= Q(".64") and min(T, loss, eps, s, g) > 0, "inputs")
        prove(compare(R, loss), R, eps)
        c = T * eps + Q(3, 2) * sum(tail(R, T))
        (item,) = [r for r in table if Q(r["budget"]) == s]
        guard(c < s and T * g <= Q(item["gap"]), "gap")
        verify(item)
        print(R, T, -(-c * 10**12 // 1), s, g, flush=True)


def second():
    from products import audit

    sys.path.insert(0, str(OLD))
    from audit_half import exact, coefficients, thermal, energy, arb, verify, slab, streams, large

    A = slab(*streams(), 13)
    B = large()
    table = json.loads((HERE / "paths.json").read_text())
    print("R T cost_ceil_x1e12 budget gap")
    for row in select():
        R, T, loss, eps, s, g = map(lambda x: exact(str(x)), row)
        verify(min(R, T, loss, eps, s, g) > 0, "positive")
        v = coefficients(R)
        energy(A, B, R, loss, eps, v[-1])
        c = arb(T * eps) + 3 * thermal(R, T, v) / 2
        (p,) = [p for p in table if exact(p["budget"]) == s]
        verify(c < s and T * g <= exact(p["gap"]), "target")
        audit(p)
        print(R, T, (10**12 * c).ceil().unique_fmpz(), s, g, flush=True)


if __name__ == "__main__":
    if sys.argv[1:] == ["--alternate"]:
        second()
    else:
        primary()
