"""Keep a fourth stretch for 3,4,5,6. This strengthens the pressure bound."""

from math import factorial

from costs import COST, Q, SCALE, hi, lo, need
from rates import path

RATIO = Q(1, 110)
CAP = Q(63, 2000)
COST8 = {**COST, "rate9": Q(7, 2000), "free": Q(21, 2000)}


def scalar():
    need(hi(-CAP / RATIO) < lo(CAP) - 1, "absolute rate")
    need(9 * COST8["rate9"] == CAP, "late")
    need(hi(Q(9, 4) * CAP / COST8["free"] - CAP / RATIO) < 27, "Gram")
    print("s/x s T>=9 arbitrary-T", RATIO, CAP, COST8["rate9"], COST8["free"])


def main():
    need(2 * SCALE < factorial(65) * 16**65 and 9 * SCALE < 4 * 3**217, "tails")
    print("step lower_secant upper_rate (x1e9) rounds")
    path([3, 4, 5, 6, 7], False, 11, RATIO)
    path([3, 4, 5, 7], False, 9, RATIO)
    path([3, 4, 6, 7], False, 8, RATIO)
    path([3, 4, 7], False, 6, RATIO)
    scalar()


if __name__ == "__main__":
    main()
