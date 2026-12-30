"""Single-square, continuous-time transfer, with an operator bound for all
omitted spins. FLINT/Arb charge traces and the degree-exact Haar transform.
"""

from collections import defaultdict, Counter
from itertools import product
from pathlib import Path
from math import isqrt, prod
import argparse
from flint import arb, arb_mat, ctx

ctx.prec = 192
T = arb(3) / 2
CUT = 112
DAMP = arb(3)
GRID = 10**17
HERE = Path(__file__).resolve().parent


def check(ok, *label):
    if not ok:
        raise ArithmeticError(label)


def ceiling(x):
    return int(x.upper().ceil().unique_fmpz())


def cas(n):
    return n * (n + 2)


def fusion(i, j):
    return range(abs(i - j), i + j + 1, 2)


def orbit(t):
    return sorted({v[i:] + v[:i] for v in (t, t[::-1]) for i in range(4)})


def charges():
    # l_i is carried by the junction of edges n_i and n_(i+1).
    blocks = defaultdict(list)
    for n in product(range(isqrt(CUT + 1)), repeat=4):
        if sum(map(cas, n)) > CUT:
            continue
        sets = [fusion(x, y) for x, y in zip(n, n[1:] + n[:1])]
        for charge in product(*sets):
            if (
                charge[0] == min(charge)
                and charge[1] <= charge[-1]
                and orbit(charge)[0] == charge
            ):
                blocks[charge].append(n)
    return blocks


def vertex(a, b, c, s, t):
    return (2 * (a + 1 + s) * (b + 1 + t) - s * t * (cas(c) - cas(a) - cas(b))), 4 * (
        a + 1
    ) * (b + 1)


def local_block(charge, ns):
    lookup = {n: k for k, n in enumerate(ns)}
    A = arb_mat(len(ns), len(ns))
    for i, n in enumerate(ns):
        for steps in product((-1, 1), repeat=3):
            signs = (1,) + steps
            m = tuple(x + s for x, s in zip(n, signs))
            j = lookup.get(m)
            if j is None:
                continue
            num = prod(x + 1 for x in n)
            den = 4 * prod(x + 1 for x in m)
            for a, c in enumerate(charge):
                b = (a + 1) % 4
                u, v = vertex(n[a], n[b], c, signs[a], signs[b])
                check(0 <= u, "vertex", charge, n, m)
                num *= u
                den *= v
            x = (arb(num) / den).sqrt()
            A[i, j] = x
            A[j, i] = x
    return A


def thermal(charge, ns, time=T, magnetic=T, include_two=False):
    A = local_block(charge, ns)
    energy = [arb(sum(map(cas, n))) / 4 for n in ns]
    boundary = [sum(cas(i + 1) for i in n) > CUT for n in ns]

    def z(v, d):
        M = (magnetic * v) * A
        for i, h in enumerate(energy):
            M[i, i] = time * ((d if boundary[i] else 0) - h)
        a = M.exp()
        return sum(a[i, i] for i in range(len(ns)))

    free = sum((-time * h).exp() for h in energy)
    core = z(2, 0)
    double = z(2, DAMP / 4)
    pos = (3 * free + 4 * double + z(4, DAMP)) / 8
    neg = pos - core
    check(pos > 0 and neg.upper() >= 0, "thermal", charge)
    values = ceiling(pos * GRID), ceiling(neg * GRID)
    if include_two:
        return (*values, ceiling(double * GRID))
    return values


def generate(time=T, magnetic=T):
    check(0 < magnetic and magnetic <= time, "time parameters")
    out = []
    for charge, ns in sorted(charges().items()):
        a, b = thermal(charge, ns, time, magnetic)
        out.append((*charge, len(ns), a, b))
    return "".join(" ".join(map(str, v)) + "\n" for v in out)


def tensor(Z, m, len_axis):
    theta = [arb.pi() * (j + 1) / (m + 1) for j in range(m)]
    chi = arb_mat(
        [[(u * (k + 1)).sin() / u.sin() for k in range(len_axis)] for u in theta]
    )
    w = [u.sin() ** 2 * 2 / (m + 1) for u in theta]
    z = Z
    n = len_axis**4
    for step in range(4):
        N = n // len_axis
        M = arb_mat(len_axis, N, z)
        z = (chi * M).transpose().entries()
        n = N * m
    ww = [prod(a) for a in product(w, repeat=2)]
    # Haar orthogonality kills incompatible triples even though individual
    # character samples are signed.
    return (
        sum(
            t * t * t * p * q
            for t, (p, q) in zip(z, product(ww, repeat=2), strict=True)
        )
        / GRID**3
    )


def data(text):
    rows = [tuple(map(int, s.split())) for s in text.splitlines()]
    len_axis = max(max(row[:4]) for row in rows) + 1
    r = range(len_axis)
    D = {}
    total = 0
    previous = None
    for *charge, n, a, b in rows:
        charge = tuple(charge)
        check(
            charge == min(orbit(charge)) and (previous is None or previous < charge),
            "canonical",
            charge,
        )
        previous = charge
        for q in orbit(charge):
            D[q] = (a, b)
            total += n
    print(
        "sectors",
        len(rows),
        len(D),
        "radial dimension",
        total,
        "charge max",
        len_axis - 1,
    )
    result = []
    for j in range(2):
        a = [D.get(charge, (0, 0))[j] for charge in product(r, repeat=4)]
        cube = tensor(a, (3 * len_axis - 1) // 2, len_axis)
        square = arb(sum(v * v for v in a)) / GRID**2
        check(square**3 < cube**2 and cube > 0, "mixed remainder comparison", j)
        print("square", j, square.str(15))
        result.append(cube)
    return result


def tail(T=T):
    # q>CUT, no cancellation on the individual links. Oversized labels use a union bound.
    n = isqrt(CUT + 1)
    d = Counter({0: 1})
    for _ in range(4):
        new = Counter()
        for q, m in d.items():
            for j in range(n):
                new[q + cas(j)] += m * (j + 1) ** 2
        d = new
    y = sum(m * (-T * q / 4).exp() for q, m in d.items() if q > CUT)
    z = sum((j + 1) ** 2 * (-T * cas(j) / 4).exp() for j in range(n))
    ratio = arb((n + 2) ** 2) / (n + 1) ** 2 * (-T * (2 * n + 3) / 4).exp()
    check(ratio < 1, "tail ratio")
    u = (n + 1) ** 2 * (-T * cas(n) / 4).exp() / (1 - ratio)
    err = y + 4 * u * (z + u) ** 3
    return err * (3 + 4 * (T * (2 + 16 / DAMP)).exp() + (T * (4 + 16 / DAMP)).exp()) / 8


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--generate", action="store_true")
    args = parser.parse_args()
    if args.generate:
        print(generate(), end="")
        return
    a, b = data((HERE / "charge112.txt").read_text())
    y = tail()
    print("cubes", a.str(15), b.str(15), "remainder", y.str(15))
    C = a.root(3) + y
    S = b.root(3) + y
    from surface import spectrum

    counts = spectrum()
    total = sum(
        v * C ** (arb(54 - m) / 4) * S ** (arb(m) / 4) for m, v in counts.items()
    )
    print(
        "C, S",
        C.str(15),
        S.str(15),
        "log upper",
        (total.log() - T * arb("4.47")).str(15),
    )
    bound = arb("13.686")
    check(total.log() - T * arb("4.47") < bound, "strict log")
    for s, e, j in [
        (5, "7.2", 18000),
        ("5.25", "6.72", 9070),
        ("5.5", "6.3", 4990),
        ("5.75", "5.93", 2950),
        ("5.85", "5.80", 2430),
        (6, "5.6", 1850),
    ]:
        p = arb(s) / T
        rank = p * bound + (p - 1) * ((p - 1) / arb(j * 10**6)).log() - p * p.log()
        tail_log = bound - (arb(s) - T) * arb(e)
        check(max(rank, tail_log) < -5 * arb(10).log(), "thermal", s)
        print(
            "T", s, "energy and rank bounds", tail_log.exp().str(12), rank.exp().str(12)
        )
    print("PASS continuous-time transfer and both cuts")


if __name__ == "__main__":
    main()
