"""Independent column reconstruction with electric powers and the wave equation.

The cube has no seam. The short box also has two signed variants.
The final element of W uses H[8,9], not the small-table quotient formula.
"""

from pathlib import Path
from math import factorial
from flint import fmpq as Q, fmpq_poly as Poly, fmpq_mat

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "eighth"


def require(value, *args):
    if not value:
        raise ArithmeticError(args)


def logs(box, seams, order):
    require(order in (7, 8), "order")
    require((box == "B" and seams == 0) or (box == "A" and seams in range(3)), "geometry")
    columns = {}
    energies = {}
    visited = set()
    for n in (15, 16, 17) if order == 8 else (15,):
        src = DATA / ("sixteen" if n != 17 else "seventeen")
        for line in (src / f"{box}{n}.energy").read_text().splitlines():
            k, u = line.split()
            k = int(k)
            require((2 <= k <= 15 if n == 15 else k == n) and k not in energies, "p", k)
            energies[k] = Q(u)

        def add(section, i, j, e, a):
            i, j, e = map(int, (i, j, e))
            label = section, i, j, e
            require(1 <= i <= j and (j <= 8 if n <= 16 else i == 8 and j == 9), "column")
            require((i + j <= n if n == 15 else i + j == n) and e >= 12 and not e % 2, "order")
            require(label not in visited and a, "field", label)
            visited.add(label)
            data = columns.setdefault((i, j), Poly([]))
            data[e] += a

        for line in (src / f"{box}{n}.txt").read_text().splitlines():
            i, j, e, coeff = line.split()
            add(0, i, j, e, Q(coeff))
        if seams:
            for line in (DATA / "sixteen" / f"changes{n}.txt").read_text().splitlines():
                sector, i, j, e, coeff = line.split()
                # One seam reverses one half of type 1 and all of type 2.
                # Two reverse every type 1 and none of type 2.
                w = {1: {1: -1, 2: -2}, 2: {1: -2, 2: 0}}[seams][int(sector)]
                if w:
                    add(int(sector), i, j, e, w * Q(coeff))

    # Choose the most asymmetric available column split in each order.
    p = [Q(0), Q(0)]
    for n in range(2, 2 * order + 2):
        k = min(order, n - 1)
        i, j = n - k, k
        if i > j:
            i, j = j, i
        a = columns.get((i, j), Poly([])).derivative()(1) / 4
        p.append(a)
        if not seams:
            require(a == energies.get(n, Q(0)), "energy", n)
    for i in range(1, order + 1):
        for j in range(i, order + 1):
            poly = columns.get((i, j), Poly([]))
            require(poly.derivative()(1) == 4 * p[i + j], "split", i, j)
            if poly:
                columns[j, i] = poly
    return p, columns


def recover(box, seams=0, order=8, ends=False):
    p, coeff = logs(box, seams, order)
    # exp of the bivariate connected series. For (8,9), missing (i,9), i<8,
    # could only enter via a nonzero right-degree-zero term in log; none exists.
    powers = {(0, 0): Poly([1])}
    G = powers.copy()
    for step in range(1, order + 1):
        out = {}
        for (a, b), u in powers.items():
            for (i, j), v in coeff.items():
                k = a + i, b + j
                if k[0] <= order and k[1] <= order + 1:
                    out[k] = out.get(k, Poly([])) + u * v
        for k, u in out.items():
            G[k] = G.get(k, Poly([])) + u / factorial(step)
        powers = out

    N, H, W, levels = {}, {}, {}, {}
    for i in range(order + 1):
        for j in range(order + 1):
            poly = G.get((i, j), Poly([]))
            N[i, j] = poly(1)
            H[i, j] = poly.derivative()(1) / 4
            for e, v in enumerate(poly.coeffs()):
                if v:
                    levels.setdefault(e, {})[i, j] = v
    for i, j in N:
        # Multiply column j by W and pair with i. The high column 9 only occurs
        # paired with 8. The lower triangular entries follow by symmetry.
        k, l = max(i, j), min(i, j)
        W[i, j] = G.get((k, l + 1), Poly([])).derivative()(1) / 4 + sum(
            p[t] * N[k, l + 1 - t] for t in range(2, l + 2)
        )
        if max(i, j) < order:
            require(
                W[i, j] == H[l, k + 1] + sum(p[t] * N[l, k + 1 - t] for t in range(2, k + 2)),
                "hermiticity",
                i,
                j,
            )
    result = ((p, N, H, W), levels)
    if not ends:
        return result
    # Recover just the last magnetic entry as a polynomial in the
    # electric-layer marker, by the right-hand column equation.
    top = G.get((order, order + 1), Poly([]))
    final = (top.derivative() * Poly([0, 1])) / 4
    for t in range(2, order + 2):
        final += p[t] * G.get((order, order + 1 - t), Poly([]))
    require(final(1) == W[order, order], "terminal")
    return (*result, final)


def positive(data, size=9):
    """For a real symmetric matrix, det(tI+G) has no positive root iff G is PSD."""
    G = fmpq_mat([[data.get((i, j), 0) for j in range(size)] for i in range(size)])
    require(G == G.transpose(), "symmetric")
    co = (-G).charpoly().coeffs()
    require(len(co) == size + 1 and all(a >= 0 for a in co), "negative spectrum")
    rank = size - next(i for i, c in enumerate(co) if c)
    require(rank == G.rank(), "rank")
    return rank


def test(n):
    from moments8 import combined, terminal

    for box, seams in [("A", j) for j in range(3)] + [("B", 0)]:
        (p, N, H, W), by_energy, last = recover(box, seams, n, ends=True)
        if box == "A":
            rows = terminal(n, seams)
            require(
                {q: str(row[-1]) for q, row in rows.items() if row[-1]}
                == {q: str(v) for q, v in enumerate(last.coeffs()) if v},
                "last layer",
            )
        (pp, *blocks), layers = combined(box, seams, n)
        require(len(p) == len(pp) and all(str(a) == str(b) for a, b in zip(p, pp)), "p")
        for a, b in zip((N, H, W), blocks, strict=True):
            require(a.keys() == b.keys() and all(str(a[k]) == str(b[k]) for k in a), "matrix")
        other = {(i, j, e): str(x) for e, row in by_energy.items() for (i, j), x in row.items()}
        require(other == {k: str(v) for k, v in layers.items() if v}, "electric")
        require(positive(N, n + 1) == n + 1 and positive(H, n + 1) == n, "N h")
        profile = [positive(row, n + 1) for row in by_energy.values()]
        require(min(profile) > 0, "zero layer")
        print(
            box,
            seams,
            "levels",
            len(by_energy),
            "rank sum",
            sum(profile),
            "fields",
            len(other),
            "nonzero N H W",
            *[sum(bool(t) for t in v.values()) for v in (N, H, W)],
            f"W{n}{n} floor x1e18",
            (W[n, n] * 10**18).floor(),
            flush=True,
        )
    print("PASS all layers, p, N, h and W")


if __name__ == "__main__":
    import argparse

    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("degree", type=int, choices=(7, 8))
    test(cli.parse_args().degree)
