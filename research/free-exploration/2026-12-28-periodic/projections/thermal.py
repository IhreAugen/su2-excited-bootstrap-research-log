"""Counting and thermal estimates for the full gauge-invariant Hilbert space."""

from collections import Counter
from fractions import Fraction as Q
from functools import cache
from pathlib import Path
import sys

from basis import links, check
from free import graph, enumerate_labels
from graph import NEXT, shift
from certificate import START, targets

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "ratios"))
from check import exponential, SCALE  # noqa: E402

CUT = 10


@cache
def census():
    # Minimum free energy above the projected states and hidden multiplicity at occupation six.
    _, cut, _ = links()
    counts = Counter()
    hidden = 0
    for w, (e, m) in enumerate_labels(6, True).items():
        s = 0
        for j in w:
            s ^= cut[j]
        check(len(w) % 2 == ((s >> 1).bit_count() % 2), "winding parity")
        if e > 20:
            check(len(w) == 6 and e >= 4 * NEXT[s], "hidden energy")
            hidden += m
        counts[s, e] += m
    for s, v in enumerate(NEXT):
        odd = (s >> 1).bit_count() % 2
        check(3 * (7 if odd else 8) >= 4 * v, "large occupation")
    dim = sum(n for (s, h), n in counts.items() if 0 < h <= 20)
    return counts, dim, hidden


@cache
def cycles():
    # Trace of the directed nonbacktracking matrix at lengths 1,...,CUT-1.
    adj = graph()
    heads = {e: y for x, row in adj.items() for y, e in row}
    traces = [0] * CUT
    for start in heads:
        col = {start: 1}
        for k in range(1, CUT):
            v = Counter()
            for p, n in col.items():
                for _, q in adj[heads[p]]:
                    if q != -p:
                        v[q] += n
            traces[k] += v[start]
            col = v
    primitives = [0] * CUT
    counts = [0] * CUT
    for k in range(1, CUT):
        proper = [j for j in range(1, k) if k % j == 0]
        primitives[k], r = divmod(traces[k] - sum(2 * j * primitives[j] for j in proper), 2 * k)
        check(not r and primitives[k] >= 0, "primitive")
        counts[k] = primitives[k] + sum(primitives[j] for j in proper)
    ordered = [1]
    for k in range(1, 7):
        ordered.append(sum(counts[j] * ordered[k - j] for j in range(1, k + 1)))
    return traces, counts, ordered


def edges_tail(x):
    _, count, short = cycles()
    check(0 < x < Q(1, 5), "long cycles")
    a = sum(n * x**k for k, n in enumerate(count)) + 108 * 5 ** (CUT - 1) * x**CUT / (1 - 5 * x)
    check(0 < a < 1, "ordered products")
    return (1 / (1 - a) - sum(n * x**k for k, n in enumerate(short))) / x**7


def upper(x):
    return Q(exponential(x)[1], SCALE)


def uniform(R):
    # Every r in [0,R]. For r<START use the chord from 0 to START.
    b0 = shift(START)[0]
    m = targets(START)[0]
    low = m - max(Q(), m + b0 - Q(3, 2)) ** 2 / (4 * b0)
    return min(low, targets(R)[0])


def tail(R, T):
    _, dim, hidden = census()
    b, k, d = shift(R)
    check(T > 0 and k > 0 and 3 * (1 - k) + d > b, "support")
    x = upper(Q(3, 4) * k * T)
    nu = Q(21, 4) * k - d
    return dim * upper(uniform(R) * T), (hidden + edges_tail(x)) * upper(nu * T)


if __name__ == "__main__":
    counts, n, u = census()
    print(
        "low",
        n,
        "hidden",
        u,
        "higher shells from s<=6",
        sorted((s, h, v) for (s, h), v in counts.items() if h > 20),
    )
    print("rooted, unoriented, ordered", *cycles())
    print("R T uniform low_ceil_times_1e12 high_ceil_times_1e12")
    for r, T in [
        (".4", 14),
        (".41", 15),
        (".45", 21),
        (".48", 27),
        (".5", 34),
        (".52", 46),
        (".57", 400),
    ]:
        R = Q(r)
        print(R, T, uniform(R), *(-(-t * 10**12 // 1) for t in tail(R, T)))
