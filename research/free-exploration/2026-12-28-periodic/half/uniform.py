"""The two-box gap test using the full comparison graph on the short box."""

from fractions import Fraction as Q
from pathlib import Path
import sys
import csv
from functools import cache

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent / j) for j in ("fifth", "recouple", "rotations", "overlap")]
from inputs5 import small  # noqa: E402
from sumgrams import cube, guard  # noqa: E402
from forms import Poly, r, mon  # noqa: E402
from bounds import trial, bilinear  # noqa: E402
from heat import supports, tail  # noqa: E402

ALPHA = ["0", ".045", ".03", ".103", ".125", ".65"]
BETA = ["0", ".002", ".005", "0", ".03", ".076", ".426"]


@cache
def gram():
    return small(), cube()


def polys(small_box, big_box, a, u, b, t):
    """Project out the vacuum on the left; take an ordinary Rayleigh quotient on the right."""
    p, N, H, W = small_box
    k = len(a) - 1
    energy = bilinear(H, a, a) - r * bilinear(W, a, a) + b * bilinear(N, a, a)
    v = a + [Poly(0)]
    y = [Poly(0)] + [v[i] - r * v[i - 1] for i in range(1, k + 2)]
    z = [Poly(0)] + [
        b * v[i] - r * sum(p[j] * v[i + j - 1] for j in range(2, k + 2 - i)) for i in range(1, k + 2)
    ]
    dual = (bilinear(H, y, y) + 2 * bilinear(N, y, z) + bilinear(N, z, z) / 3) / t
    _, g, h, w = big_box
    n = bilinear(g, u, u)
    reward = r * bilinear(w, u, u) - bilinear(h, u, u)
    return [
        (b - Q("4.46") * r * r).drop(2),
        (energy - dual).drop(2 * k + 2),
        n,
        reward.drop(2),
        reward - Q(3, 2) * b * n,
    ]


def compare(R, loss):
    values, box = gram()
    b = Poly(values[0][:13]) + loss * mon(12) * (3 - 2 * r * r / (R * R))
    return polys(values, box, trial(5, ALPHA), trial(6, BETA), b, supports(R)["slope"])


def prove(hull, R, eps):
    u, v, w, x, z = hull
    mins = [min(f.bernstein(R)) for f in (u, v, w, x, z + eps * w)]
    for name, val in zip(("floor", "dual", "norm", "trial", "bias"), mins, strict=True):
        guard(val > 0, (name, R, float(val)))
    return mins


def verify():
    from integer import routes, verify

    paths = routes()
    print("R T floor dual norm trial bias (floors x1e12) delta_ceil_x1e12 gap")
    with (HERE / "table.csv").open() as f:
        for row in csv.DictReader(f):
            R, T, loss, eps, B, g = map(Q, [row[k] for k in ("R", "T", "loss", "eps", "budget", "gap")])
            guard(0 < R <= Q(".64") and min(T, loss, eps, B, g) > 0, "input")
            mins = prove(compare(R, loss), R, eps)
            delta = T * eps + Q(3, 2) * sum(tail(R, T))
            (path,) = [p for p in paths if Q(p["budget"]) == B]
            guard(delta < B and g * T <= Q(path["gap"]), ("cost", R))
            verify(path)
            print(R, T, *(v * 10**12 // 1 for v in mins), -(-delta * 10**12 // 1), g, flush=True)


if __name__ == "__main__":
    verify()
