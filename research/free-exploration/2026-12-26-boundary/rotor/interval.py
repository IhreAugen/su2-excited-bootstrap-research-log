"""Small outward-rounded fixed point intervals. Only nonnegative products."""
from fractions import Fraction as F
from math import isqrt

UNIT = 10**16


class I:
    __slots__ = ("lo","hi")

    def __init__(self, lo, hi):
        if lo > hi:
            raise ArithmeticError("box")
        self.lo, self.hi = lo, hi

    def __add__(self, other):
        return I(self.lo+other.lo,self.hi+other.hi)

    def __sub__(self, other):
        return I(self.lo-other.hi,self.hi-other.lo)

    def __mul__(self, other):
        if min(self.lo,other.lo) < 0:
            raise ArithmeticError("signed product")
        return I(self.lo*other.lo//UNIT,-((-self.hi*other.hi)//UNIT))

    def __truediv__(self, other):
        if self.lo < 0 or other.lo <= 0:
            raise ArithmeticError("division")
        return I(self.lo*UNIT//other.hi,-((-self.hi*UNIT)//other.lo))

    def root(self):
        return I(isqrt(self.lo*UNIT),isqrt(self.hi*UNIT)+1)

    def floor(self):
        return F(self.lo,UNIT)

    def ceil(self):
        return F(self.hi,UNIT)


def box(value, denom=1):
    x = F(value,denom)*UNIT
    return I(x.__floor__(),x.__ceil__())


def span(x, y):
    return I(x.lo,y.hi)


def bound(lo, hi):
    return span(box(lo),box(hi))
