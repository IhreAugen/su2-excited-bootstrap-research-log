"""Parameter failures and a structural floor check; none is an upper bound on the physical gap."""

from sumgrams import small, guard
from bounds import comparison, cap, pedestal
from fractions import Fraction as Q


def report(values):
    # Reproduce the original 2-r^2/R^2 correction at the constant term of the pivot.
    # Only the additive term at order 10 changes that constant.
    R = Q(2, 5)
    v = Q("1.82")
    h = comparison(values, 4, R, v, Q(".000318"))[1]
    leading = h[0] - v
    guard(leading < 0, "failed correction")
    print("2-x^2, R=.4, 1.82, pivot constant floor x1e12", leading * 10**12 // 1)
    for loss, label in [
        ("1.795", "insufficient residual allowance"),
        ("1.95", "too much pressure loss"),
    ]:
        h = comparison(values, 4, R, Q(loss), Q(".000313"))
        idx = 1 if loss == "1.795" else 4
        m = h[idx](R)
        guard(m < 0, label)
        print(label, loss, "at R=.4, eps=.000313, endpoint floor x1e12", m * 10**12 // 1)
    c = cap(Q(".407"), 15, Q(".000391"))
    guard(c > Q(".009"), "threshold")
    print("R=.407 T=15 eps=.000391, budget floor x1e12", c * 10**12 // 1)
    try:
        pedestal(values, 3, Q(".57"))
    except ValueError as error:
        guard(str(error) == "trial energy floor", str(error))
        print("order three does not certify the Rayleigh floor through .57")
        return
    raise ArithmeticError("expected order three failure")


if __name__ == "__main__":
    report(small())
