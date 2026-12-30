"""The star/ entrypoints load this explicit parameter table before the
shared multiplet verifier modules. Their own defaults are unchanged."""

import sys
from fractions import Fraction as Q
from pathlib import Path

HERE = Path(__file__).resolve().parent
Z = HERE.parent
sys.path.insert(0, str(Z))
from multiplet.table import supports, specs, need as need, DEN

sys.path.append(str(Z / "multiplet"))

WIDTH = 41
COUPLING, HEIGHT = Q("1.16"), Q(".114095")
PLAN = [
    (37340, 25, 190),
    (46280, 65, 260),
    *[
        (m, 65, 260)
        for m in (23990, 24300, 24620, 24950, 25300, 25680, 26100, 26610, 27660)
    ],
    (39140, 65, 260),
    (42110, 65, 260),
    *[(m, 2, 8) for m in (42350, 49070, 49100, 48610, 54180)],
]

NEUTRAL = {
    18: ((3, 7), 44060, 65, 260),
    19: ((3, 7, 5), 45440, 65, 260),
    20: ((), 38790, 25, 190),
}


def deleted(i):
    return NEUTRAL[i][0] if i in NEUTRAL else ()


def job(i):
    if i in NEUTRAL:
        _, m, e, b = NEUTRAL[i]
        return (0, 0, -1, m, 71600 if i == 20 else DEN), e, b
    m, e, b = PLAN[i]
    s, c, k, _, rho = list(specs(41))[i]
    return (s, c, k, m, 76600 if not i else rho), e, b


def setup(i, levels):
    return supports(job(i), COUPLING, HEIGHT, i, levels)
