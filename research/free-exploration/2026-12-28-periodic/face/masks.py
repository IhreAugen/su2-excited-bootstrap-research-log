"""Compare even-subgraph counting by a spin sum and by a direct cycle basis."""

from math import comb
from collections import Counter
from local import guard


def bonds(L):
    return [
        (L * x + y, L * ((x + d) % L) + (y + 1 - d) % L)
        for x in range(L)
        for y in range(L)
        for d in range(2)
    ]


def spin_sum(L):
    edges = bonds(L)
    measure = Counter()
    N = L * L
    for h in range(1 << (N - 1)):
        n = sum(((h >> x) ^ (h >> y)) & 1 for x, y in edges)
        measure[n] += 1
    M = len(edges)
    counts = Counter()
    for n, k in measure.items():
        for i in range(n + 1):
            for j in range(M - n + 1):
                counts[i + j] += k * (-1) ** i * comb(n, i) * comb(M - n, j)
    for i, k in counts.items():
        guard(k >= 0 and not k % (1 << (N - 1)), (i, k))
        counts[i] = k >> (N - 1)
    return +counts


def cycles(L):
    """Use all but one unit square plus one line in each homology class generator."""

    def edge(x, y, d):
        return 1 << (2 * ((x % L) * L + y % L) + d)

    base = []
    for i in range(L * L - 1):
        x, y = divmod(i, L)
        base.append(edge(x, y, 0) | edge(x, y, 1) | edge(x + 1, y, 0) | edge(x, y + 1, 1))
    base += [sum(edge(x, 0, 1) for x in range(L)), sum(edge(0, y, 0) for y in range(L))]
    seen = set()
    stats = Counter()
    zero = Counter()
    N = L * L
    code = 0
    vertex_masks = [
        edge(x, y, 0) | edge(x, y, 1) | edge(x, y - 1, 0) | edge(x - 1, y, 1)
        for x in range(L)
        for y in range(L)
    ]
    for step in range(1 << (N + 1)):
        if step:
            code ^= base[(step & -step).bit_length() - 1]
        guard(code not in seen, "independence")
        seen.add(code)
        size = code.bit_count()
        stats[size] += 1
        if step < 1 << (N - 1):
            zero[size] += 1
        if size <= 6:
            guard(all((m & code).bit_count() in (0, 2) for m in vertex_masks), "short cycles")
    return stats, zero


if __name__ == "__main__":
    s, z = cycles(4)
    guard(spin_sum(4) == s, "two counts")
    print("number of odd edges, all masks, zero winding mod 2")
    for j in sorted(s):
        print(j, s[j], z[j])
    print("total", sum(s.values()), sum(z.values()))
