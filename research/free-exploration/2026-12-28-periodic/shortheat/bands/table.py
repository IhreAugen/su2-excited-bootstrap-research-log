"""Parameters for the width-44 sector checks. All numbers use the original units."""

from fractions import Fraction as Q
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
Z = HERE.parent
sys.path.insert(0, str(Z))
from multiplet.table import supports, specs, need as need, DEN

sys.path.append(str(Z / "multiplet"))
WIDTH = 44
COUPLING, HEIGHT = Q("1.16"), Q(".114095")
PLAN = {
    1: (56620, 65, 260),
    **{
        i: (m, 65, 260)
        for i, m in enumerate(
            (33990, 34310, 34700, 35160, 35560, 36040, 36590, 37200, 38570), 2
        )
    },
    11: (49700, 65, 260),
    12: (54220, 65, 260),
    13: (47100, 40, 160),
    14: (55170, 40, 160),
    15: (57740, 40, 160),
    16: (67490, 50, 200),
    17: (72770, 50, 200),
    18: (55030, 65, 260),
    19: (56330, 65, 260),
    20: (46700, 25, 190),
}


def deleted(i):
    return {18: (3, 7), 19: (3, 7, 5)}.get(i, ())


def job(i):
    m, e, b = PLAN[i]
    if i >= 18:
        return (0, 0, -1, m, 71600 if i == 20 else DEN), e, b
    s, c, k, _, rho = list(specs(41))[i]
    return (s, c, k, m, rho), e, b


def setup(i, levels):
    return supports(job(i), COUPLING, HEIGHT, i, levels, width=WIDTH)


def jobs(sector):
    return tuple(i for i in PLAN if job(i)[0][0] == sector)
