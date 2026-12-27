"""Rejected first pass and nearby endpoint tradeoff. These test this certificate only."""

from fractions import Fraction as Q
from inputs5 import small
from bounds import comparison, cap
from sumgrams import guard


def test(data):
    for radius, v, e in [
        (".46", "1.06031", ".0002137"),
        (".462", "1.08106", ".0002265"),
        (".465", "1.11352", ".0002474"),
    ]:
        R = Q(radius)
        pivot = comparison(data, 5, R, Q(v), Q(e))[1]
        guard(pivot(R) < 0, ("first estimate", v))
        print("R", radius, "loss", v, "scaled pivot endpoint floor x1e12", pivot(R) * 10**12 // 1)
    R = Q(".466")
    for v, e, idx, name in [("1.12471", ".0002548", 1, "pivot"), ("1.126", ".0002500", 4, "pressure")]:
        endpoint = comparison(data, 5, R, Q(v), Q(e))[idx](R)
        guard(endpoint < 0, ("endpoint", name))
        print("R .466 loss", v, "eps", e, name, "endpoint floor x1e12", endpoint * 10**12 // 1)
    lo, t = min((cap(R, T, Q(".0002548")), T) for T in range(16, 31))
    guard(lo > Q(".009"), "budget")
    print("R .466 eps .0002548 best at T", t, "from 16..30, S bound floor x1e12", lo * 10**12 // 1)


if __name__ == "__main__":
    test(small())
