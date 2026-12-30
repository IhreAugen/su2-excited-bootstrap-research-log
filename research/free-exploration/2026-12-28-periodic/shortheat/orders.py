"""Read the archived periodic calculation. No order-nine data are generated.

Usage: python3 -BS orders.py
The final test supplies HYPOTHETICAL pressure / trace bounds.
"""

from fractions import Fraction as Q
from math import factorial, isqrt
from pathlib import Path
import json
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / where) for where in ("eighth", "balance", "seamcost")]
from moments8 import inputs
from barrier import pivots
from route import check_route

P = Q(3, 2)
MAX_S = Q(63, 2000)
PATH = ROOT / "trace60/path775.json"
BINS = 10**11


def ritz_floor(box, degree):
    """Bracket the maximum of W-h on the truncated wave space, in units 1/BINS."""
    _, gram, h, w = box
    ii = range(degree + 1)
    if not (pivots([[gram[i, j] for j in ii] for i in ii])):
        raise ArithmeticError("pivots([[gram[i, j] for j in ii] for i in ii])")

    def is_upper(tick):
        bound = Q(tick, BINS)
        return pivots(
            [[h[i, j] - w[i, j] + bound * gram[i, j] for j in ii] for i in ii]
        )

    lo, hi = 0, 81 * BINS  # constant trial and ||W|| <= number of plaquettes
    if not (not is_upper(lo) and is_upper(hi)):
        raise ArithmeticError("not is_upper(lo) and is_upper(hi)")
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if is_upper(mid):
            hi = mid
        else:
            lo = mid
    return lo


def energy_tables():
    boxes = [inputs(8, j)[0] for j in range(3)]
    cube = inputs(8, 0)[2]
    print(
        "degree, floor(A_k*10^11), floor(B_k*10^11), lower and upper for 1.5*A_k-B_k in 1/(2*10^11)"
    )
    for k in range(4, 9):
        a, b = [ritz_floor(box, k) for box in (boxes[0], cube)]
        print(k, a, b, 3 * a - 2 * (b + 1), 3 * (a + 1) - 2 * b)
    print(
        "formal partial sums at r=1, floor times 10^13, seams 0,1,2. No remainder bound."
    )
    for n in (10, 12, 14, 15, 16, 17):
        values = [P * sum(box[0][: n + 1]) - sum(cube[0][: n + 1]) for box in boxes]
        print(n, *[v * 10**13 // 1 for v in values])


def exp_bounds(x):
    """For x >= 0 use a positive Taylor sum and a geometric bound after term n-1."""
    n = 96
    if not (0 <= x < n + 1):
        raise ArithmeticError("0 <= x < n + 1")
    total = sum(x**j / factorial(j) for j in range(n))
    return total, total + x**n / factorial(n) / (1 - x / (n + 1))


def power_up(y):
    if not (y >= 0):
        raise ArithmeticError("y >= 0")
    scale = 10**32
    return Q(isqrt(y**3 * scale**2 // 1) + 1, scale)


def heat_limits():
    """Implications of retaining particular inequalities at R=1, even if other checks pass."""
    config = json.loads((ROOT / "window52/106.json").read_bytes())
    ref = Q(config["lambda"])
    upper = Q(config["upper"])
    c = Q("4.469")
    rate = Q(3, 4) * (1 - 1 / ref)
    if not (rate == Q(9, 212) and upper == Q(".09459")):
        raise ArithmeticError('rate == Q(9, 212) and upper == Q(".09459")')
    u = Q("45.83699462")
    if not (exp_bounds(u * rate)[1] < 7 < exp_bounds((u + Q("1e-8")) * rate)[0]):
        raise ArithmeticError(
            'exp_bounds(u*rate)[1] < 7 < exp_bounds((u+Q("1e-8"))*rate)[0]'
        )
    if not (MAX_S / u < Q(".000687218")):
        raise ArithmeticError('MAX_S/u < Q(".000687218")')
    print(
        "Nonbacktracking tail. If that rule is retained, u > 45.83699462, d_0 < 0.000687218."
    )

    # A separate finite-layer test. No tail-counting rule is used here.
    data = (ROOT / "trace60/flux60.txt").read_text().splitlines()
    mult = {
        (q, j, f): num for q, j, f, num in (map(int, line.split()) for line in data)
    }
    if not (mult[28, 8, 0] > 0):
        raise ArithmeticError("mult[28, 8, 0] > 0")
    n = mult[60, 20, 0]
    shift_max = 54 * upper / ref - c

    def s(q):
        return (1 - 1 / ref) * Q(q, 4) - shift_max

    if not (0 < s(60) < 1 + s(28)):
        raise ArithmeticError("0 < s(60) < 1+s(28)")
    if not (1 + s(28) + shift_max == Q(74, 53) < Q(7, 5)):
        raise ArithmeticError("1+s(28)+shift_max == Q(74, 53) < Q(7, 5)")
    # M >= (54/4)*(52/2) from the distinct plaquette pair term alone.
    if not (15 + c < 20):
        raise ArithmeticError("15+c < 20")
    coef = n * Q(54, 4) * 26 / (20 * 23) ** 2
    C = 39_000_000
    if not (coef > C):
        raise ArithmeticError("coef > C")
    trial = Q(".0021")
    umax = MAX_S / trial
    exponent = (Q(7, 5) - 110 * trial) * umax
    if not (0 < exponent and exp_bounds(exponent)[1] < P * C):
        raise ArithmeticError("0 < exponent and exp_bounds(exponent)[1] < P*C")
    print(
        "Finite q=60 layer. If that rule and nonnegative pressure caps are retained, d_0 < 0.0021."
    )
    print(
        "q=60 positive multiplicity",
        n,
        "floor coefficient",
        coef // 1,
        "exponent",
        exponent,
    )


def conditional(pos_cap):
    """The inputs here are proposed goals, never inferred from the formal sums."""
    row = json.loads(PATH.read_bytes())
    x, s, gamma, g = [Q(row[k]) for k in ("start", "budget", "ratio", "gap")]
    T = Q(5)
    whole = Q(".020")
    w0, w1, w2 = [exp_bounds(T * Q(e) / P)[1] for e in (".003", ".0012", ".0001")]
    A = (1 + whole) * w0
    D = (1 + pos_cap) * (w0 + 2 * w1 + w2) / 4
    if not (1 <= D <= A <= 2 * D):
        raise ArithmeticError("1 <= D <= A <= 2*D")
    E = 1 + 1 / exp_bounds(x)[1] - power_up(D) - power_up(A - D)
    F = 2 * s - 2 * T * Q(".003") - P * whole**2
    F2 = 2 * gamma * s - 2 * T * Q(".0001") - P * whole**2
    print(
        "Hypothetical U+(5)",
        pos_cap,
        "lower margins E F F2, floor times 10^12",
        *[v * 10**12 // 1 for v in (E, F, F2)],
    )
    return min(E, F, F2) > 0, g / T


if __name__ == "__main__":
    energy_tables()
    heat_limits()
    print("Replaying the dimensionless spatial path only")
    check_route(PATH)
    passed, size = conditional(Q(".003"))
    if not (passed):
        raise ArithmeticError("passed")
    if not (
        not conditional(Q(".004"))[0]
    ):  # a control. This enclosure no longer certifies the test.
        raise ArithmeticError('not conditional(Q(".004"))[0]')
    print(
        "Conditional g/T",
        size,
        "Only a sufficient target. No physical estimate at r=1 was proved.",
    )
