"""Counterexamples for two possible shortcuts, and deliberately corrupted witnesses."""

from fractions import Fraction as Q
from restriction import window, read, limits
from seventh import guard
from check import exponential


def fails(label, fn, *args):
    try:
        fn(*args)
    except (ValueError, ArithmeticError):
        print("rejected", label)
    else:
        raise ValueError(label)


if __name__ == "__main__":
    # At x=1 the tangent at u=1 is not a lower bound out to u=9:
    # exp(-1/9)<1 and (1+8)exp(-1)>3 since exp(1)<3.
    guard(exponential(Q(1, 9))[1] < 9 * exponential(Q(1))[0], "tangent")
    print("tangent invalid at x=1,u=9")
    tag, a, b, *v = read()[0]
    fails("defect 0.01", window, tag, Q(1, 100), Q(a), Q(b), list(map(int, v)))
    fails("dimension", window, tag, Q(".000756"), Q(a), Q(b), list(map(int, v[:-1])))
    fails("below the entropy threshold", limits, tag, Q(".000754"))
    fails("lower cubic obstruction", limits, "B7-C7", Q(".000204"))
