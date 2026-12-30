"""New rational comparison parameters. Sector ordering inherited from lift_rows."""

import sys
from pathlib import Path
from fractions import Fraction as Q

HERE = Path(__file__).resolve().parent
Z = HERE.parent
V = Z / "vertex"
sys.path.insert(0, str(Z))
from lift_rows import specs, need, DEN, ORIGIN
from strip import COEF, gain

WIDTH = 41
PLAN = [
    (31700, 20, 140),
    (37770, 50, 200),
    *[
        (g, 50, 220)
        for g in [19480, 19735, 20000, 20275, 20565, 20880, 21230, 21650, 22520]
    ],
    (31960, 45, 185),
    (34280, 45, 180),
    *[(g, 50, 180) for g in [34910, 40500, 40750, 41500, 46630]],
]


# Two extra neutral compressions. The original eighteen comparisons keep
# their indexing and are checked by the unmodified replay script.
NEUTRAL = {
    18: ((3, 7), 36020, 50, 200),
    19: ((3, 7, 5), 37100, 50, 200),
}


def deleted(idx):
    return NEUTRAL[idx][0] if idx in NEUTRAL else ()


def job(idx):
    if idx in NEUTRAL:
        _, floor, e, b = NEUTRAL[idx]
        return (0, 0, -1, floor, DEN), e, b
    floor, e, b = PLAN[idx]
    s, c, k, _, r = list(specs(41))[idx]
    return (s, c, k, floor, 71600 if idx == 0 else r), e, b


COUPLING, HEIGHT = Q("1.127"), Q(".10771")


def setup(i, levels):
    return supports(job(i), COUPLING, HEIGHT, i, levels)


def supports(item, lam, height, i, levels, *, width=41, improvements=()):
    (s, c, k, m, rho), e, b = item
    B = 54 * height

    def N(q):
        return (Q(q, 4) + B) / lam

    def P(q):
        return Q(q, 4) + ORIGIN - Q(m, DEN)

    a, h = gain(Q(e, 10000), Q(b, 10000), Q(1, 2))
    theta = Q(e * e, 10000 * b)
    if improvements:
        need(
            len(improvements) == 6 and 2 * theta <= 1 - (1 - Q(e, 10000)) ** 2,
            "curvature coefficient",
        )
    Q0 = width + 1
    Q0 += (Q0 - int(s in (2, 3))) % 2

    def D(q):
        return (
            P(q)
            - N(q)
            + (
                (a + (theta * improvements[(q - Q0) // 2] if improvements else 0))
                * N(q)
                - h * q * COEF[(q - Q0) // 2]
                if q < Q0 + 12
                else -Q(b, 10000) * N(q)
            )
        )

    need(
        min(D(q) for q in range(Q0, Q0 + 13, 2)) > 0 and 10000 * lam > 10000 + b,
        "infinite tail",
        i,
    )
    return P, N, {q: D(q) for q in levels if q % 2 == Q0 % 2}


sys.path.insert(0, str(Z / "vertex"))
