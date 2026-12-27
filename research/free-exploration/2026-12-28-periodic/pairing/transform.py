"""Second reconstruction. Use ordinary integer powers of the heat polynomial, divided by factorials."""

from pathlib import Path
from math import factorial
import csv
import gzip
import sys
from flint import fmpq as F, fmpq_poly as P

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "fifth"))
from inputs5 import streams  # noqa: E402
from intervals import slab, verify  # noqa: E402


def recover(k=5):
    name = {5: "tenth.txt.gz", 6: "twelfth.txt.gz"}[k]
    w, r = streams()
    _, gram, h, _ = slab(w, r, 13)
    w, r = streams()
    weights = csv.DictReader(w)
    conn = {}
    with gzip.open(HERE / name, "rt") as raw:
        for idx, line in enumerate(raw):
            row = next(weights)
            key, p, *inner = next(r).split()
            num, *columns = line.split()
            n = int(row["n"])
            verify(idx == int(key) == int(num) == int(row["id"]) and n <= 2 * k, "sequence")
            values = {}
            for col in columns:
                i, e, t = col.split(":")
                a = int(i)
                v = values.setdefault(a, P([]))
                verify(v[int(e)] == 0 and 0 < a <= n - a <= k, "index")
                v[int(e)] = F(t)
            for j in range(max(1, n - k), n // 2 + 1):
                v = values.get(j, P([]))
                verify(v(1) == F(inner[j - 1]) and v.derivative()(1) == 4 * F(p), "moments")
                for ij in {(j, n - j), (n - j, j)}:
                    conn[ij] = conn.get(ij, P([])) + int(row["multiplicity"]) * v
    verify(int(next(weights)["n"]) > 2 * k, "completeness")
    z = {(0, 0): P([1])}
    power = z.copy()
    for t in range(1, k + 1):
        result = {}
        for (u, v), s in power.items():
            for (i, j), b in conn.items():
                a = i + u, j + v
                if max(a) <= k:
                    result[a] = result.get(a, P([])) + s * b
        for a, v in result.items():
            z[a] = z.get(a, P([])) + v / factorial(t)
        power = result
    inverse = {}
    for i in range(k + 1):
        for j in range(k + 1):
            v = z.get((i, j), P([]))
            verify(v(1) == gram[i, j] and v.derivative()(1) == 4 * h[i, j], "full series")
            # Integral from zero to one of the vacuum-subtracted polynomial divided by its argument.
            inverse[i, j] = 4 * v.right_shift(1).integral()(1)
    return inverse


if __name__ == "__main__":
    from shift import tensor

    k = int(sys.argv[1]) if len(sys.argv) > 1 else 5
    v = recover(k)
    primary = tensor(k)
    verify(
        set(v) == set(primary) and all(F(str(c)) == v[a] for a, c in primary.items()),
        "rational comparison",
    )
    print("matched", len(v), "inverse electric moments")
