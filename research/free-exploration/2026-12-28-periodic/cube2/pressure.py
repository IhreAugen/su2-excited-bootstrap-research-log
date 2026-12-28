"""Rayleigh lower pressure and rank-two upper pressure, all in rational arithmetic."""

import csv
from fractions import Fraction as Q
from support22 import HERE, need, read
from moments import data, projected, ORDER, IDS


def cases():
    with (HERE / "bounds.csv").open() as f:
        previous = Q()
        for d, (key, _) in zip(csv.DictReader(f), read(), strict=True):
            u = [Q(d[f"u{i}"]) for i in range(1, ORDER)]
            v = [Q(1)] + [Q(d[f"v{i}"]) for i in range(1, ORDER + 1)]
            lam = Q(d["lambda"])
            need(previous < lam == key[0] and u[0] == 1, "ascending")
            previous = lam
            yield key, Q(d["lower"]), Q(d["upper"]), [Q()] + u + [Q()], v


def quadratic(x, A):
    return sum(A[i, j] * x[i] * x[j] for i in IDS for j in IDS)


def test(key, L, b, u, v):
    lam, a, g = key
    p, N, H, W, C = data()
    D = projected(p, C)
    need(b > max(L, a) > 0 and g >= 0, "shift", key)
    A = {(i, j): H[i, j] - lam * W[i, j] + 24 * b * N[i, j] for i in IDS for j in IDS}
    norm = quadratic(v, N)
    low = 24 * (b - L) * norm - quadratic(v, A)
    w = sum(p[i + 1] * u[i] for i in IDS)
    room = quadratic(u, A) - (lam * w) ** 2 / (24 * b)

    # Coefficients of Q A u in the energy eigenspace q.
    def residual(i, q):
        return (
            (q / 4) * (u[i] - lam * u[i - 1])
            + 24 * b * u[i]
            - lam * sum(p[j + 1 - i] * u[j] for j in range(i + 1, ORDER))
        )

    layers = {q for _, _, q in D}
    r = {(i, q): residual(i, Q(q)) for i in range(2, ORDER + 1) for q in layers}
    costs = {q: Q() for q in layers}
    for (i, j, q), z in D.items():
        costs[q] += r[i, q] * r[j, q] * z
    need(all(v >= 0 for v in costs.values()), "square", key)
    price = sum(c / (24 * (b - a) + g * max(0, Q(q, 4) - 11)) for q, c in costs.items())
    need(norm > 0 and low > 0 and w and room > price > 0, "pressure", key)
    return [x * 10**12 // 1 for x in [low, abs(w), room, price, room - price]]


if __name__ == "__main__":
    print("lambda lower upper floor_x1e12 (trial abs_overlap room price slack)")
    for key, L, b, u, v in cases():
        print(key[0], L, b, *test(key, L, b, u, v), flush=True)
