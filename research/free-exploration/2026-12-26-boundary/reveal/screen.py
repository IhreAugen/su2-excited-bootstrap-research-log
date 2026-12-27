"""Rational bounds for SCREEN and DISTANT. Run even with Python -O."""
from fractions import Fraction as F
from math import factorial


def check(name, relation):
    if not relation:
        raise ArithmeticError(name)
    print("verified", name)


def exp_lower(x):
    if x < 0:
        raise ValueError("positive argument required")
    return sum(x**j / factorial(j) for j in range(41))


def decay(x, upper):
    # For 0 < x <= 1 the odd and even truncations bracket exp(-x).
    if not 0 < x <= 1:
        raise ValueError("alternating range")
    return sum((-x)**j / factorial(j) for j in range(15 if upper else 14))


def angular():
    pi = F(314, 100)  # lower bound
    sqrt_pi_low = F(177, 100)
    sqrt3_up = F(1733, 1000)
    sqrt8_up = F(2829, 1000)
    check("square brackets", sqrt_pi_low**2 < pi and
          sqrt3_up**2 > 3 and sqrt8_up**2 > 8)
    tail = 1 / (3 * pi * exp_lower(3 * pi**2 / 4))
    check("Gaussian tail < 1/6000", tail < F(1, 6000))
    j0 = 1 - decay(F(1, 3), True)
    a, b = decay(F(1, 12), True), decay(F(3, 4), False)
    check("quoted alternating bounds", j0 > F('0.283') and
          a < F('0.9202') and b > F('0.472'))
    j = sqrt_pi_low * j0 / (4 * sqrt3_up)
    ratio = (a - b) / (2 * j0)
    check("infinite integrals", j > F('0.07') and ratio < F('0.792'))
    check("conditional |W|", (ratio*j + tail) / (j-tail) < F(4, 5))
    check("single cap", F(1, 5)**3 / (3*(j-tail)) < F(1, 24))
    j2 = (sqrt_pi_low * (1-decay(F(1, 8), True)) / (4*sqrt8_up)
          - 1 / (8*pi*exp_lower(2*pi**2)))
    check("replica cap", j2 > F(1, 64) and F(1, 8)**3/(3*j2) < F(1, 24))
    check("shared path Hessian", max(8+F(4+2*j, 3)+F(j*j, 4)
                                      for j in range(5)) == 16)
    check("upper trial quotient", 1 / F('0.11086518') < F('9.021'))
    # sqrt(2) in (1.4,1.415), coth t decreases
    e = exp_lower(4*F(7, 5))
    check("two-sided bridge at distance two", F('5.66')*(e+1)/(e-1) < 6)


def counting():
    # log(3/2) >= 2/5 by midpoint, log(64)<5, log(23)<4.
    check("animal budget", exp_lower(F(5)) > 64 and exp_lower(F(4)) > 23 and
          F(2, 5)-F(1+5+4, 64) > F(1, 8))
    u = F(161, 200)
    check("rectangle randomization", F(81, 100) - F(1, 400) >= u+F(1, 400))
    # One parent link for each non-root face in a periodic grid.
    total = 0
    for size in range(6, 42):
        faces = [(x, y) for x in range(size) for y in range(size)]
        links = {}
        for x, y in faces:
            edges = [(0,x,y), (0,x,(y+1)%size),
                     (1,x,y), (1,(x+1)%size,y)]
            links[x,y] = set(edges)
        seen = set()
        for x, y in reversed(faces[1:]):
            parent = (x, y-1) if y else (x-1, y)
            detector = links[x,y] & links[parent]
            if len(detector) != 1 or not detector.isdisjoint(seen):
                raise ArithmeticError("detector used by a previous face")
            seen.update(links[x,y])
            total += 1
    print("distinct unread detector checks", total)


if __name__ == '__main__':
    angular()
    counting()
