"""An abstract two-level block compatible with ALL scalar pressure lines
and all kinetic strips of width at most ten. No realization on a gauge
lattice is asserted. Floating search writes a fresh witness. Verification
only uses rational arithmetic and the archived cube Gram forms.
"""

from fractions import Fraction as Q
from pathlib import Path
import sys
import json

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from wall import data, bound, IDS
from sector_heat import decay, need

# Q0 -> lower-right entry, square of the off-diagonal, ceiling on E+4.47
TEST = {
    45: (Q("-8.45152"), Q("168.350"), Q("1.6291")),
    46: (Q("-8.61816"), Q("170.288"), Q("1.7204")),
}


def slack(q, h, w, t, sign):
    d, s, _ = TEST[q]
    L = w + (Q(q, 4) - h) * t
    return L - sign * Q(q, 6), (L - sign * Q(q, 6)) * (L + 3 * t - sign * d) - s


def search(path):
    import numpy as np
    from scipy.linalg import eigh

    table = data()

    def array(M):
        return np.array([[float(M[i, j]) for j in IDS] for i in IDS])

    N, H, W = map(array, table[1:4])

    def column(t):
        v = eigh(float(t) * H - W, N, subset_by_index=[0, 0])[1][:, 0]
        return [int(x) for x in np.rint(10**9 * v / v[0])]

    ans = []

    def add(left, r):
        z = column((left + r) / 2)
        h, w = bound(z, table)
        if min(
            d
            for q in TEST
            for t in (left, r)
            for s in (-1, 1)
            for d in slack(q, h, w, t, s)
        ) <= 0 or (r == 1 and h > Q(45, 4)):
            need(r - left > Q(1, 65536), "refine")
            add(left, (left + r) / 2)
            add((left + r) / 2, r)
        else:
            ans.append([str(r), z])

    add(Q(0), Q(1))
    with path.open("x") as f:
        json.dump(ans, f, indent=2)
        f.write("\n")


def planes(path, other):
    table = data()
    if other:
        from crosscheck import gram
        from flint import fmpq_mat

        _, _, N, H, W = gram()
    left = Q(0)
    for upper, z in json.loads(path.read_text()):
        r = Q(upper)
        need(
            left < r <= 1 and len(z) == len(IDS) and all(type(t) is int for t in z),
            "interval",
        )
        h, w = bound(z, table)
        if other:
            v = fmpq_mat([z])

            def value(M):
                x = (v * M * v.transpose())[0, 0]
                return Q(int(x.numerator), int(x.denominator))

            need(
                value(N) > 0
                and h * 24 * value(N) == 54 * value(H)
                and w * 24 * value(N) == 54 * value(W),
                "second Gram",
            )
        if r == 1:
            need(h < Q(45, 4), "ray")
        yield left, r, h, w
        left = r
    need(left == 1, "coverage")


def verify(path, other):
    cols = list(planes(path, other))
    print("intervals", len(cols), "plus ray t>=1")
    # Two complementary binary labels of face energy six force
    # the lower coefficient 1/6 in the face-by-face estimate.
    from strip import jump

    a = (0, 0, 1, 1)
    c = (1, 1, 0, 0)
    need(jump(a, c, (0, 1, 0, 1)) == jump(c, a, (0, 1, 0, 1)) == Q(1, 16), "face")
    for q, (d, s, m) in TEST.items():
        x = Q(q, 6)
        need(abs(d) <= Q(q + 12, 6) and s > 0, "strips")
        # The two diagonal entries of the normalized comparison are affine
        # for one fixed trial. The entire interval follows by convexity.
        checks = [
            slack(q, h, w, t, v)
            for left, r, h, w in cols
            for t in (left, r)
            for v in (-1, 1)
        ]
        need(all(j > 0 and k > 0 for j, k in checks), "Loewner")
        y = Q(q, 4) + Q("4.47") - m
        det = (y - x) * (y + 3 - d) - s
        need(det < 0, "spectral obstruction")
        print(
            q,
            "min pivot floor x1e6",
            min(j for j, k in checks) * 10**6 // 1,
            "min det floor x1e9",
            min(k for j, k in checks) * 10**9 // 1,
            "ceiling",
            m,
            "final det",
            det,
        )
    for j, d in enumerate((Q(".002518"), Q(".001403"), Q(".000302"))):
        for n in (71, 89):
            a = TEST[46][2] + d
            b = TEST[45][2] + d
            for t in (5, 6):
                amount = n * decay(t * a, False) + 12 * decay(t * b, False)
                if n == 89 or j == 2 or t == 5:
                    need(amount > Q(".003"), "exceeds", t, n, j)
                print(
                    "j",
                    j,
                    "heads",
                    n + 12,
                    "time",
                    t,
                    "lower floor x1e9",
                    amount * 10**9 // 1,
                )
    from vacuum_bound import PRICE

    for j, price in enumerate(PRICE):
        a, b = (TEST[q][2] + price - Q("4.47") for q in (46, 45))
        for t in (5, 6):
            full = 89 * decay(t * a, False) + 12 * decay(t * b, False)
            need(full > Q(".003"), "exact vacuum", j, t)
            print(
                "j",
                j,
                "exact vacuum heads 101 time",
                t,
                "lower floor x1e9",
                full * 10**9 // 1,
            )
    if other:
        print("PASS independent cube Gram and simultaneous pressure lines")


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "--choose":
        search(Path(sys.argv[2]))
    else:
        verify(HERE / "obstruction.json", sys.argv[1:] == ["--alternate"])
