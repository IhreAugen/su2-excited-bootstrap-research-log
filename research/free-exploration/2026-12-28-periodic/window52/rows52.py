"""Verify all polar rows with integer weights and rounded, explicit high-energy weights."""

from collections import Counter
from functools import cache
from form import HERE, CUT, diag, input_data, cost, pairs, need, gzip
from support22 import credit  # noqa: E402


@cache
def geometry():
    with gzip.open(HERE / "graph.txt.gz", "rb") as f:
        low, n, edges, unit = map(int, next(f).split())
        need(1 < low < n and unit > 0, "graph")
        energy = []
        mass = []
        census = Counter()
        for i in range(n):
            j, m, s, q, k, *word = map(int, next(f).split())
            need(j == i and 384 % m == 0 and m > 0 and not s and not q % 2, "orbit")
            need(q == sum(t * (t + 2) for t in Counter(word).values()), "Casimir")
            need(k == len(word) and (not k) == (not i) and (i < low) == (q <= CUT), "cut")
            mass.append(m)
            energy.append(q)
            if i < low:
                census[q, k] += m
        K = [{} for _ in range(low)]
        for _ in range(edges):
            i, j, w = map(int, next(f).split())
            need(0 <= i < low and 0 <= j < n and w > 0 and j not in K[i], "edge")
            K[i][j] = w
        need(not f.read(), "end graph")
    raw = [tuple(map(int, x.split())) for x in (HERE / "census.txt").read_text().splitlines()]
    need(
        len(census) == len(raw) and all(s == 0 and census[q, k] == m <= d for s, q, k, m, d in raw),
        "census",
    )
    for i, row in enumerate(K):
        for j, w in row.items():
            z, e = divmod(mass[i] * w, mass[j])
            need(not e and (j >= low or K[j][i] == z), "balance")
    (face,) = K[0]
    need(
        mass[0] == 1 and mass[face] == 24 and energy[face] == 12 and K[0][face] == 12 * unit,
        "plaquette",
    )
    parts = [[] for _ in K]
    used = Counter()
    with gzip.open(HERE / "corners.gz", "rb") as f:
        for line in f:
            i, j, w, r, *rest = map(int, line.split())
            need(1 <= r <= 4 and len(rest) == 3 * r and w > 0, "corner")
            used[i, j] += w
            need(used[i, j] <= K[i][j], "polar weight")
            seen = set()
            for x, h, sgn in zip(rest[0::3], rest[1::3], rest[2::3], strict=True):
                need(0 <= x < 8 and x not in seen and h in (0, 1, 2), "position")
                seen.add(x)
                a, b = {-2: (0, 10000), 0: (10000, 0), 2: (0, 1835)}[sgn]
                parts[i].append((j, x, h, w * (12 // r) * a, w * (12 // r) * b))
    need(3 * 8165**2 >= 2 * 10**8, "polar rounding")
    return unit, mass, energy, K, parts, [i for i in range(1, low) if i != face]


def check(key, weights):
    lam, b, S, _ = key
    scale, m, q, K, parts, active = geometry()
    low = len(K)
    need(set(S) == set(q) - {0}, "support keys")
    need(diag(lam, b, S, CUT + 2)[0] > diag(lam, b, S, CUT + 2)[1], "tail")
    z = {e: diag(lam, b, S, e) for e in S}
    A = {e: p * scale // lam for e, (p, w, s) in z.items()}
    L = {e: -(-w * scale // lam) for e, (p, w, s) in z.items()}
    U = {e: (p - w) * scale // lam for e, (p, w, s) in z.items() if e > CUT}
    need(min(U.values()) > 0, "high pivots")
    x = [0] * len(q)
    y = x.copy()
    for i, (a, d) in zip(active, weights, strict=True):
        need(0 <= d <= a and a > 0, "weights")
        x[i], y[i] = a, d
        for j, t in K[i].items():
            if j >= low:
                x[j] += (a - d) * m[i] * t
    high = 0
    for j in range(low, len(x)):
        if x[j]:
            factor = m[j] * U[q[j]]
            val = x[j] // factor + 1
            need(val * factor > x[j], "high row")
            x[j] = y[j] = val
            high += 1
    margin = []
    rejected = 0
    for i in active:
        v = A[q[i]] * x[i] ** 2 - L[q[i]] * y[i] ** 2
        v -= sum(w * (x[i] * x[j] - y[i] * y[j]) for j, w in K[i].items())
        rejected += v <= 0
        v += credit(parts[i], x, y, i)
        need(v > 0, "low row", i)
        margin.append(v * lam * 10**12 // (scale * x[i] ** 2))
    return len(margin), high, rejected, min(margin)


if __name__ == "__main__":
    key = input_data("106")
    print("lambda upper active high rejected_without_polar min_slack_x1e12")
    print(*key[:2], *check(key, pairs("106")))
    print("levels projection before loss final (floor x1e12)")
    print(*cost(key))
