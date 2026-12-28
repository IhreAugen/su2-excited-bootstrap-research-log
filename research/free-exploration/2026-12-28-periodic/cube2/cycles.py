"""Independent check of the uniform trial. Haar polynomials and exact active intersections."""

from fractions import Fraction as Q
from itertools import combinations, product
from pathlib import Path
import sys
import json

BASE = Path(__file__).resolve().parent.parent / "face"
sys.path.insert(0, str(BASE))
from independent import check, integral, add, mul, scale, fourier, diff  # noqa: E402


def overlaps(length):
    def vertices(x, y, width, height):
        return {
            ((x + i) % length, (y + j) % length) for i in range(width + 1) for j in range(height + 1)
        }

    def edges(S):
        return {
            frozenset(((x, y), ((x + i) % length, (y + j) % length)))
            for x, y in S
            for i, j in [(1, 0), (0, 1), (-1, 0), (0, -1)]
        }

    cells = [vertices(i, j, 1, 1) for i, j in product(range(length), repeat=2)]
    pairs = [
        vertices(i, j, a, b) for i, j in product(range(length), repeat=2) for a, b in [(2, 1), (1, 2)]
    ]
    sets = [cells[0], *pairs[:2]]
    counts = []
    for c in sets:
        counts.append([sum(bool(c & t) for t in cells), sum(bool(c & t) for t in pairs), len(edges(c))])
    check(counts == [[9, 24, 12], [12, 31, 17], [12, 31, 17]], "cycle geometry")
    return counts


def coefficients():
    d = json.loads((BASE / "trial.json").read_text())
    a = [Q(z, d["grid"]) for z in d["integers"]]
    x = [Q(), Q(1)]
    chi = [[Q(1)], x]
    for _ in range(18):
        chi.append(add(mul(chi[-1], x), scale(-1, chi[-2])))
    f = add(*(scale(u, t) for u, t in zip(a, chi)))
    # Positive Casimir on one class function in the variable Tr U.
    H = add(mul([-4, 0, 1], diff(diff(f))), scale(3, mul(x, diff(f))))
    p = a[1] / 2
    err = fourier(add(H, mul([p, Q(-1, 2)], f)), chi)
    radius = sum((i + 1) * abs(z) for i, z in enumerate(err)) / (
        a[0] - sum((i + 1) * abs(a[i]) for i in range(1, len(a)))
    )
    k = mul(f, f)
    k = scale(1 / integral(k), k)
    b = fourier(k, chi)
    check(min(b) > 0, "reflection positivity")
    for j in (1, 2):
        check(min(fourier(mul(k, add(chi[j], [-b[j]])), chi)) >= 0, "restoration")
    return p - radius, b


def solve(rows):
    m = [list(map(Q, r)) for r in rows]
    for i in range(4):
        p = next((j for j in range(i, 4) if m[j][i]), None)
        if p is None:
            return
        m[i], m[p] = m[p], m[i]
        m[i] = [x / m[i][i] for x in m[i]]
        for j in range(4):
            if i != j:
                m[j] = [x - m[j][i] * y for x, y in zip(m[j], m[i], strict=True)]
    return [r[-1] for r in m]


def lp():
    prior, b = coefficients()
    s, r, _ = overlaps(8)
    for L in (6, 7, 9, 12):
        overlaps(L)
    rows = [[int(i == j) for i in range(5)] for j in range(4)]
    for j, c, k in [
        (0, s, (b[1] / 2) ** 4 * b[1] ** 2),
        (1, s, (b[2] / 3) ** 4 * b[2] ** 2),
        (2, r, (b[1] / 2) ** 6 * b[1] ** 4 / 4),
    ]:
        z = [k * c[0], k * c[0], k * c[1], k * c[2] / 2, k]
        z[j] += 1
        rows.append(z)

    def dot(a, b):
        return sum(x * y for x, y in zip(a, b, strict=True))

    costs = []
    for sub in combinations(rows, 4):
        y = solve(sub)
        if y and all(dot(y, r[:-1]) >= r[-1] for r in rows):
            costs.append(dot(y, [6, 16, 18, 3]))
    best = min(costs)
    return len(costs), best, prior + best / 4


if __name__ == "__main__":
    n, energy, total = lp()
    print("LP vertices", n)
    print("edge and trial floors x1e15", energy * 10**15 // 1, total * 10**15 // 1)
    check(total > Q(".082047272"), "floor")
