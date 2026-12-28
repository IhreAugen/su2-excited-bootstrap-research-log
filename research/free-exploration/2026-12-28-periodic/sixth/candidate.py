"""Exact interval tests for the short sixth-order and cubic seventh-order trials."""

from functools import cache
import sys
from short import HERE, reduced

sys.path.insert(0, str(HERE.parent / "kinetic"))
from estimate import comparison, LONG, Q, mon, r, Poly, trial, supports, cube, tensor  # noqa: E402
from margins import cost_bound, pen, choose  # noqa: E402

SHORT = ["0", ".004", ".0116", ".0032", ".0344", ".082", ".414"]


@cache
def data():
    return reduced(), cube(3), tensor(6)


def polys(R, loss, theta=Q(".92")):
    A, B, J = data()
    b = Poly(A[0][:15]) + loss * mon(14) * (3 - 2 * r * r / (R * R))
    test = comparison(A, B, J, trial(6, SHORT), trial(7, LONG), b, R, supports(R)["slope"], theta)
    return [f.drop(i) for f, i in test]


def suggest(R):
    loss = pen(R, polys)
    eps = cost_bound(R, polys(R, loss))
    T, s, g, d = choose(R, eps, 100, 420)
    return R, T, loss, eps, s, g, d


if __name__ == "__main__":
    for x in sys.argv[1:]:
        R, T, y, b, s, g, d = suggest(Q(x))
        print(x, *(str(float(x)) for x in (T, y, b, s)), g, -(-d * 10**12 // 1), flush=True)
