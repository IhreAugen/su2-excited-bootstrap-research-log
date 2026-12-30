"""Verified thresholds for E(C)+2. The level after removing through q
applies after precisely the number of states counted by the census.
"""

from pathlib import Path
from collections import Counter
from fractions import Fraction as F
from flux_buckets import require

HERE = Path(__file__).resolve().parent
SPECS = "1:0:0.90494 1:6:1.35558 1:12:1.46944 2:0:1.36973 2:12:1.55569 3:0:1.56375 0:0:1.04723 0:12:1.47031 0:16:1.47427".split()


def heads():
    counts = Counter()
    for line in (HERE / "census.txt").read_text().splitlines():
        flux, q, k, n, d = map(int, line.split())
        require(0 <= flux < 8 and 0 <= q <= 60 and 0 < n <= d)
        counts[flux.bit_count(), q] += d
    require(counts[0, 0] == 1)
    result = [[] for _ in range(4)]
    for token in SPECS:
        s, q, m = token.split(":")
        s, q, m = int(s), int(q), F(m)
        rank = sum(d for (a, e), d in counts.items() if a == s and e <= q)
        result[s].append((rank - int(s == 0), m))
    for r in result:
        require(r[0][0] == 0 and r[0][1] > 0)
        require(all(a < c and b < d for (a, b), (c, d) in zip(r, r[1:])))
    return result


if __name__ == "__main__":
    for s, group in enumerate(heads()):
        for n, m in group:
            print(
                "weight",
                s,
                "excitation index from",
                n + 1,
                "level x100000",
                int(100000 * m),
            )
