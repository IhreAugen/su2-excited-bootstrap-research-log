"""Trial and terminal-column data. For the cubic box take the same
left Euler derivative as in moments8.terminal with zero seams.
"""

from fractions import Fraction as Q
from pathlib import Path
from collections import defaultdict

import sys

HERE = Path(__file__).resolve().parent
D = HERE.parents[1]
sys.path[:0] = [str(D / "eighth")]
import moments8 as source


def compute(tag, s):
    n = 8
    (p, N, H, W), M = source.combined(tag, s)
    if tag == "A":
        last = source.terminal(n, s)
        size = 54
    else:
        size = 81
        C, _ = source.connected(tag, n, s)
        grouped = defaultdict(list)
        for (a, b, q), x in M.items():
            grouped[a, b].append((q, x))
        last = defaultdict(lambda: [Q()] * (n + 1))
        for (a, b, q), x in C.items():
            for i, j in {(a, b), (b, a)}:
                if i <= n and j <= n + 1:
                    for u, y in grouped[n - i, n + 1 - j]:
                        last[q + u][-1] += Q(q + u, 4) * i * x * y / n
        for q in {q for i, j, q in M if i == 8}:
            for j in range(9):
                last[q][j] += Q(q, 4) * M.get((n, j + 1, q), Q()) + sum(
                    p[i] * M.get((n, j + 1 - i, q), Q()) for i in range(2, j + 2)
                )
        last = {q: v for q, v in last.items() if any(v)}
        if not all(sum(v[j] for v in last.values()) == W[8, j] for j in range(9)):
            raise ValueError()
    return N, H, W, M, last, size
