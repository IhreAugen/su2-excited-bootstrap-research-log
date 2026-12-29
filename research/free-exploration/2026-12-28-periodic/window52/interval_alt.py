"""Independent short-box trial and arc test, using FLINT and the integral data."""

from pathlib import Path
import sys
import gzip

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent / "lever"))
from alternate_check import Q, P, short_data, recover, form, x, sign, verify, exact, floor  # noqa: E402


def test():
    A = short_data()
    _, N, H, W = A
    layers = recover(A)
    N = N.copy()
    N[7, 7] = sum(z.get((7, 7), Q(0)) for z in layers.values())
    v = [
        x**i - Q(c, 10**6) * x ** (8 + i % 2)
        for i, c in enumerate([0, 735, 2128, 3385, 1447, 18258, 80785, 255858])
    ]
    norm = form(N, v)
    c = Q(4469, 1000)
    base = x * form(W, v) - form(H, v) - c * x * x * norm
    a = Q(19, 20)
    initial = m = floor(a, "gap")
    print("R cells previous_margin_x1e12 compression gap gap_floor_x1e9")
    with gzip.open(ROOT / "short.gz", "rt") as data:
        for row, d in zip(data, [-90, 0, 60, 65], strict=True):
            b, t = map(exact, row.split()[:2])
            loss = Q(d, 10**5)
            poly = base + loss * x * x * norm
            verify(not poly[0] and not poly[1] and a < b, "input")
            cells = sign(poly.right_shift(2)(P([b, -1])), b, "trial")
            # Direct interpolation of the original energy, then add the certified reference.
            line = ((m - c * a * a) * (b - x) + (t - c * b * b) * (x - a)) / (b - a)
            total = line + (c - loss) * x * x
            point = -total[1] / (2 * total[2])
            verify(total[2] > 0, "convex")
            vals = [total(a), total(b), initial]
            if a < point < b:
                vals.append(total(point))
            initial = min(vals)
            verify(initial > 0, "gap")
            print(
                b, cells, (base(b) * 10**12 / b**2).floor(), t, initial, (initial * 10**9).floor()
            )
            a, m = b, t


if __name__ == "__main__":
    test()
