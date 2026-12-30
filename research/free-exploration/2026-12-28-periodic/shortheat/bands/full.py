"""Verify the global spin graph with independent highest-weight coefficients and census.
Keep only one outgoing row at a time. No orbit class is pruned."""

from collections import Counter
from pathlib import Path
import hashlib
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "recouple"))
from channels import blocks, local, orbit, quantum, verify, weights


def compare(root, limit):
    counts = Counter()
    dims = Counter()
    low = []
    ids = {}
    with (root / "graph.txt").open("rb") as stream:
        nlow, n, b, scale = map(int, next(stream).split())
        verify(0 < nlow < n and scale == 10**9, "graph")
        for j in range(n):
            i, m, s, h, k, *w = map(int, next(stream).split())
            verify(
                i == j
                and (i < nlow) == (0 < h <= limit)
                and len(w) == k
                and sorted(w) == w
                and k > 0,
                "label",
            )
            w = bytes(w)
            key, size = orbit(w)
            verify(key not in ids and m == size, "orbits")
            ids[key] = i
            charge, energy, mul = quantum(w)
            verify((s, h) == (charge, energy) and mul > 0, "sector and multiplicity")
            if i < nlow:
                low.append(w)
                counts[s, h, k] += size
                dims[s, h, k] += mul * size
        with (root / "census.txt").open() as f:
            given = {
                tuple(key): (m, d)
                for *key, m, d in (map(int, line.split()) for line in f)
            }
        verify(
            given == {k: (v, dims[k]) for k, v in counts.items()},
            "independent binary census",
        )
        print(
            "orbits",
            nlow,
            n,
            "physical labels",
            sum(counts.values()),
            "dimension",
            sum(dims.values()),
            flush=True,
        )
        touched = bytearray(n)
        remaining = b
        for i, w in enumerate(low):
            lifted = blocks(w, ids, scale)
            for target in sorted(lifted):
                a, j, v = map(int, next(stream).split())
                verify(
                    (a, j, v) == (i, target, lifted[target]) and v > 0,
                    ("bond", i, target, j, v),
                )
                touched[j] = 1
                remaining -= 1
        verify(not stream.read() and remaining == 0, "bond count")
        verify(touched.find(0, nlow) < 0, "extraneous high labels")
        print(
            "bonds",
            b,
            "local cases",
            local.cache_info().currsize,
            "highest weights",
            weights.cache_info().currsize,
            "charge-free census",
            sum(v for (s, h, k), v in dims.items() if s == 0),
        )
    with (root / "graph.txt").open("rb") as f:
        print("raw", hashlib.file_digest(f, "sha256").hexdigest())


if __name__ == "__main__":
    compare(Path(sys.argv[1]), 44)
