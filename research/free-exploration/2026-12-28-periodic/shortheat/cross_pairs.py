"""A second construction of the two-source test: highest-weight channels,
rational characteristic polynomials and the actual seam signs on links.
"""

from collections import Counter, defaultdict
from math import isqrt, prod
from itertools import product
import sys

from flint import fmpq_mat, fmpq as Q, fmpz_mat, fmpz_poly

from sector_rows import HERE, records

sys.path.insert(0, str(HERE.parent / "recouple"))
from channels import FACES, LEGS, orbit, local, quantum


def verify(ok, *message):
    if not ok:
        raise ArithmeticError(message)


def anchor_ids():
    graph = {}
    for row in (HERE / "anchors36.txt").read_text().splitlines():
        i, m, s, q, n, *word = map(int, row.split())
        w = bytes(word)
        a, b = orbit(w)
        verify(
            a not in graph and len(w) == n and m == b and quantum(w)[:2] == (s, q),
            "label",
            i,
        )
        graph[a] = i
    return graph


def channels(w, j):
    links, sites = FACES[j]
    n = Counter(w)
    for step in product(*[(-1, 1) if n[e] else (1,) for e in links]):
        m = n.copy()
        for e, d in zip(links, step):
            m[e] += d
        z = prod(Q(n[e] + 1, m[e] + 1) for e in links) / 4
        for u, x in enumerate(sites):
            a, b = links[u - 1], links[u]
            other = tuple(sorted(n[e] for e in LEGS[x] if e not in (a, b)))
            t = local(n[a], n[b], step[u - 1], step[u], other)
            z *= Q(t.numerator, t.denominator)
        if z:
            target = bytes(sorted(m.elements()))
            v = 1 + isqrt((int(z.p) * 10**18 - 1) // int(z.q))
            yield target, v, z


def interferences(idx):
    # Track the common state by its complete electric word (not its orbit).
    all_outputs = defaultdict(list)
    core = []
    for p, (w, _) in enumerate(FACES):
        core.append(idx[orbit(bytes(w))[0]])
        for j in range(54):
            if p == j:
                continue
            mass = Q(0)
            for out, v, z in channels(w, j):
                all_outputs[min(p, j), max(p, j), out].append((p, v))
                mass += z
            verify(mass == Q(1, 4), "product norm", p, j)
    result = []
    for (p, j, w), entry in all_outputs.items():
        (a, t), (b, v) = sorted(entry)
        k = idx[orbit(w)[0]]
        verify((a, b, t) == (p, j, v) and k not in (3, 7, 104, 349), "pair")
        result.append((p, j, k, t))
    verify(len(result) == 1773, "targets")
    print(
        "paired highest-weight sectors",
        len(result),
        "distinct occupied words",
        len({w for _, _, w in all_outputs}),
    )
    return core, result


def neutral(core, outputs):
    (s, cut, nu, h, r), pairs = next(records())
    verify([s, cut, nu] == [0, 0, -1], "first plan")
    ids = {}
    for line in (HERE / "anchors36.txt").read_text().splitlines():
        i, _, s, *_ = map(int, line.split())
        if s == 0:
            ids[i] = pairs[len(ids)]
    # A coefficient per incoming edge. Keep the harmonic means as exact rationals.
    E = fmpq_mat(54, 54)
    diag = [Q(0)] * 54
    for p, j, k, w in outputs:
        a, b = ids[k]

        def weight(i):
            x, y = ids[core[i]]
            return Q(w, 10**9) * (a * x - b * y)

        d, e = weight(p), weight(j)
        if d + e == 0:
            continue
        h = d * e / (d + e)
        E[p, j] -= h
        E[j, p] -= h
        E[p, p] += h
        E[j, j] += h
        diag[p] += d
        diag[j] += e
    y = fmpq_mat([[ids[i][1]] for i in core])
    R = y * y.transpose() * Q(106000, 4 * 510786)
    for a in [r, 71000]:
        rho = Q(a, 100000)
        X = E + rho * R
        for i, d in enumerate(diag):
            X[i, i] -= (1 - rho * rho) * d
        poly = (-X).charpoly()
        n = sum(x <= 0 for x in poly.coeffs())
        verify((not n) == (a == r), "polynomial", n)
        print("rho x1e5", a, "nonpositive coefficients in det(xI+M)", n)


def cycles(idx):
    lines = [bytes([3 * k, 3 * k + 27]) for k in range(9)]
    incidence = defaultdict(list)
    for i, w in enumerate(lines):
        verify(idx[orbit(w)[0]] == 0, "line")
        for j in range(54):
            for v, t, z in channels(w, j):
                if len(v) != 4:
                    continue
                verify(idx[orbit(v)[0]] == 4 and z == Q(1, 16), "detour")
                incidence[v].append((i, j))
    verify(
        len(incidence) == 36 and all(len(e) == 2 for e in incidence.values()),
        "incidence",
    )
    x = fmpz_poly([0, 1])
    for y, z in product([0, 1], repeat=2):

        def sign(f):
            edges, _ = FACES[f]
            d = sorted({e % 3 for e in edges})
            a = edges[0] // 3
            return (
                -1
                if a < 9
                and (
                    (y and d == [0, 1] and a // 3 == 0)
                    or (z and d == [0, 2] and a % 3 == 0)
                )
                else 1
            )

        J = fmpz_mat(36, 9)
        for k, terms in enumerate(incidence.values()):
            for i, j in terms:
                J[k, i] = sign(j)
        # The signed adjacency is read directly from MM*, each bond occurs twice.
        L = fmpz_mat(9, 9)
        P = J.transpose() * J
        for i in range(9):
            for j in range(9):
                a = int(P[i, j])
                verify(a % 2 == 0, "even")
                L[i, j] = 8 * int(i == j) - a // 2

        def axis(q):
            return [1, 1, 4] if q else [0, 3, 3]

        spec = sorted(a + b for a, b in product(axis(y), axis(z)))
        verify(L.charpoly() == prod(x - z for z in spec), "signed Laplacian")
        print("seams", y, z, "spectrum", *spec)


def main():
    ids = anchor_ids()
    neutral(*interferences(ids))
    cycles(ids)
    print("PASS common channels, two polarities and signed cycle spectra")


if __name__ == "__main__":
    main()
