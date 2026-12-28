"""Test an actual polynomial vector on the short torus, retaining the last magnetic term."""

from math import comb
from fractions import Fraction as Q
from functools import cache
import sys
from condense import HERE, need

sys.path.insert(0, str(HERE.parent / "slab"))
from sumgrams import small  # noqa: E402

LOWER = Q("4.482")


@cache
def bernstein(k=5, c=LOWER, R=Q(".67")):
    _, N, H, W = small()
    p = [Q()] * (2 * k + 3)
    for i in range(k + 1):
        for j in range(k + 1):
            p[i + j] -= H[i, j]
            p[i + j + 1] += W[i, j]
            p[i + j + 2] -= c * N[i, j]
    need(p[:2] == [0, 0], "leading coefficients")
    # Divide by r^2. Keep zero terms to the full degree 2 k.
    return [
        sum(v * R**i * comb(j, i) / comb(2 * k, i) for i, v in enumerate(p[2:]))
        for j in range(2 * k + 1)
    ]


def check():
    need(min(bernstein()) > 0, "Rayleigh")
    return LOWER


if __name__ == "__main__":
    print("B_A / r^2 >=", check(), "through 67/100")
    print("j Bernstein coefficient")
    for j, v in enumerate(bernstein()):
        print(j, v)
    print("Rejected choices, endpoint floor times 1e12")
    for k, c in ((3, Q("4.46")), (5, Q("4.483"))):
        t = bernstein(k, c)[-1]
        need(t < 0, "negative control")
        print(k, c, t * 10**12 // 1)
