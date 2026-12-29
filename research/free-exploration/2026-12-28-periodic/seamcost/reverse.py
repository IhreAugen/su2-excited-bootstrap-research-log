"""Independent endpoint and time checks. Use reversed minors and 512-bit Arb cells."""

from pathlib import Path
import csv
import sys
from flint import arb, ctx, fmpq_mat

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from twist.independent import Q, exact, build, large_box, verify  # noqa: E402

ctx.prec = 512
LIMITS = {
    7: ("0.768", "0.831", "0.834", "0.846", "0.825", "0.918", "0.026888"),
    8: ("0.839", "0.9115", "0.9145", "0.9285", "0.8995", "0.999", "0.0107275"),
}


def thermal():
    x, s, g, h = Q(103, 25), Q(2, 125), Q(9, 4), Q(3, 1000)
    verify(s / 9 == Q(2, 1125), "time")
    for n in [6, 9]:
        verify(arb(4 - 4 / Q(n)).exp() > 1 + 4 * (n - 1), "winding")
    direct = arb(27).log() + x - g * s / Q(971, 200000)
    verify(direct > 0 and g * s / Q(971, 200000) > 4, "ideal")
    cap = Q(27, 800)
    verify((-arb(100 * cap)).exp().log1p() < cap, "rate")
    verify(cap / 9 == Q(3, 800), "late")
    verify(arb(39) / 16 > (arb(43) / 4).log() and arb(27).log() > arb(13) / 4, "split")
    verify((arb(27).log() + 100 * cap) * Q(57, 5000) > g * cap, "unconstrained")
    # At small times apply B winding directly. At large times check the
    # exponential inequality on cells; no supporting line or search.
    for value, weight in [(Q(1, 250), 45), (Q(83, 20000), 36)]:
        a = x * value / s
        low = []
        cells = 2400
        for i in range(3 * cells):
            left, right = Q(4 * i, 3 * cells), Q(4 * (i + 1), 3 * cells)
            if i < 2 * cells:
                w = (3 * (-arb(g * right)).exp()).max(27 * (-arb(max(4, g * right))).exp())
            else:
                w = arb(h * left).expm1() + weight * arb((h - g) * right).exp()
            v = w.log() + a * left
            verify(v > 0, "cell")
            low.append(int((v * 10**12).floor().unique_fmpz()))
        print("thermal", weight, "cells", len(low), "log margin floor x1e12", min(low), flush=True)


def test(degree):
    starts = LIMITS[degree]
    if degree == 8:
        sys.path.insert(0, str(HERE.parent / "eighth"))
        from rebuild_wave import recover

        cap = Q(63, 2000)
        verify(arb(-110 * cap).exp().log1p() < cap, "refined rate")
        verify((arb(27).log() + 110 * cap) * Q(21, 2000) > Q(9, 4) * cap, "time")
        verify(cap / 9 == Q(7, 2000), "late")
        short = [recover("A", j)[0] for j in range(3)]
        cube = recover("B")[0]
    else:
        verify(degree == 7, "degree")
        short = [v[0] for v in build()]
        cube = large_box()
    dim = degree + 1

    def mat(M):
        return fmpq_mat([[M[i, j] for j in range(dim)] for i in range(dim)])

    def forms(box):
        return [mat(M) for M in box[1:]]

    samples = list(map(forms, short))
    N, h, W = forms(cube)
    costs = [
        Q(2, 1125),
        Q(1, 250),
        Q(83, 20000),
        Q(971, 200000),
        Q(7, 2000) if degree == 8 else Q(3, 800),
        Q(21, 2000) if degree == 8 else Q(57, 5000),
        exact(starts[-1]),
    ]

    def minors(M):
        verify(M == M.transpose(), "symmetric")
        for j in range(dim):
            u = range(dim - 1, j - 1, -1)
            verify(fmpq_mat([[M[a, b] for a in u] for b in u]).det() > 0, "Ritz")
        return dim

    minors(N)
    with (HERE / f"vectors{degree}.csv").open() as f:
        rows = csv.reader(f)
        for i, key in enumerate(["time9", "common", "separate", "ideal", "rate9", "free", "point"]):
            current = exact(starts[i]) if key != "point" else Q(1)
            count = 0
            while True:
                name, a, b, *w = next(rows)
                left, right = exact(a), exact(b)
                verify(name == key and left == current and len(w) == dim and int(w[0]) > 0, "start")
                verify(left < right <= 1 if key != "point" else left == right == 1, "range")
                v = fmpq_mat([[int(t)] for t in w])

                def avg(M):
                    return (v.transpose() * M * v)[0, 0]

                for r in sorted({left, right}):
                    ell = []
                    for n, e, m in samples:
                        norm = avg(n)
                        verify(norm > 0, "norm")
                        ell.append(3 * avg(r * m - e) / (2 * norm))
                    count += minors(h - r * W + (ell[0] - costs[i]) * N)
                    if i in (1, 2):
                        t = (ell[0] + 2 * ell[1] + ell[2]) / 4 - Q(3, 1000)
                        count += minors(h - r * W + t * N)
                current = right
                if right == 1:
                    break
            print(degree, key, "positive reversed minors", count, flush=True)
        verify(next(rows, None) is None, "extra witness")


if __name__ == "__main__":
    thermal()
    for text in sys.argv[1:]:
        test(int(text))
