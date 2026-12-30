"""q<=44, C68 line, six-level gradient correction. All units unchanged."""

from pathlib import Path
import sys
from fractions import Fraction as Q

Z = Path(__file__).resolve().parents[1]
HERE = Z / "bands"
sys.path.insert(0, str(Z))
sys.path.insert(0, str(HERE))
from bands.table import WIDTH, deleted, supports, need, DEN, job as previous
from response.curvature import PROFIT

COUPLING, HEIGHT = Q("1.19"), Q("0.120682")
PLAN = {
    1: (62530, 47, 199),
    **{
        i: (v, 22, 97)
        for i, v in enumerate(
            (36770, 37190, 37620, 38080, 38570, 39100, 39690, 40410, 41940), 2
        )
    },
    11: (54520, 42, 173),
    12: (59930, 48, 174),
    13: (51560, 83, 296),
    14: (60870, 81, 270),
    15: (63920, 87, 262),
    16: (75450, 100, 225),
    17: (81670, 100, 224),
    18: (60620, 47, 199),
    19: (62170, 47, 199),
    20: (50890, 20, 124),
}


def job(i):
    (s, c, k, _, r), _, _ = previous(i)
    m, e, b = PLAN[i]
    return (s, c, k, m, 71100 if i == 20 else r), e, b


def jobs(s):
    return tuple(i for i in PLAN if job(i)[0][0] == s)


def setup(i, levels):
    return supports(
        job(i), COUPLING, HEIGHT, i, levels, width=WIDTH, improvements=PROFIT
    )


__all__ = [
    "WIDTH",
    "Z",
    "HERE",
    "DEN",
    "deleted",
    "need",
    "job",
    "jobs",
    "setup",
    "COUPLING",
    "HEIGHT",
    "PROFIT",
]
