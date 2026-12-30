"""Independent interval test from actual exponential rescaling.
Use 1/10000 steps far from the change of supporting function if needed.
"""

from flint import arb as A, ctx

ctx.prec = 224


def check(c):
    shift = A(115) / 10**6
    result = []
    turn = A(16) / 9
    for i, (x, y) in enumerate(
        ((A(0), turn), (turn, A(3)), (A(3), A("3.1")), (A("3.1"), A(6)))
    ):
        # Interpret endpoints as exact decimal integers, except the turn at 16/9.
        values = []
        for k in range(10000):
            u = x + (y - x) * k / 10000
            t = x + (y - x) * (k + 1) / 10000
            if i < 2:
                mass = 12 * (-(A(4) if i == 0 else 9 * t / 4)).exp()
            else:
                estimate = (
                    A(".014") if i == 3 else A(".0145") - A(".0045") * (t - A("2.98"))
                )
                mass = (1 + estimate) * (-shift * t).exp() - 1
            w = mass * (-c * (6 - u)).exp()
            if not w > A(".003"):
                raise ArithmeticError((k, u, t, w))
            values.append(int((10**12 * w).floor().unique_fmpz()))
        result.append(min(values))
    return result


if __name__ == "__main__":
    for a in (511533, 514500):
        print("rate x1e6", a, "interval minima floors x1e12", *check(A(a) / 10**6))
