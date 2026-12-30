"""Install only the rigorous lower bounds, not the limited-space ceilings."""

from pathlib import Path
from fractions import Fraction as F
import sys

Z = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Z / "homology"))
from corners import install, h, c, thermal
import lift_bound


def shift():
    c.need(h.SHIFT == c.SHIFT == lift_bound.SHIFT)
    c.need(h.short.cache_info().currsize == 0)
    h.SHIFT = lift_bound.SHIFT = tuple(
        F(x) - F("4.47") for x in ("4.472520401", "4.471404914", "4.470303763")
    )
    c.SHIFT = tuple(F(x, 10**9) for x in (2520401, 1404914, 303763))
    c.need(h.SHIFT == c.SHIFT)
    print("new baselines x1e9", [int(x * 10**9) for x in h.SHIFT])


if __name__ == "__main__":
    install()
    shift()
    thermal["verify"](("7.143", "6.822"), ("9.06", "9.26", "9.52"))
