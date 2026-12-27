"""Finite controls for the observation inequalities. Not a measurement of the SU(2) gap."""

from fractions import Fraction as Q
from itertools import product
from math import ceil, isqrt, prod, log10
from lattice import guard

spins = (-1, 1)


def binary(step, noise):
    """A reversible binary chain with time step R/2. The two letters read times 1 and 7."""
    prob = {}
    for x in product(spins, repeat=9):
        p = prod((1 + step * i * j) / 2 for i, j in zip(x, x[1:])) / 2
        for y, w in product(spins, repeat=2):
            mass = p * (1 + noise * x[1] * y) * (1 + noise * x[7] * w) / 4
            obs = (x[0], x[2], y, w)
            prob[obs] = prob.get(obs, 0) + mass
    guard(sum(prob.values()) == 1, "normalization")

    def average(f):
        return sum(f(*key) * value for key, value in prob.items())

    z = average(lambda a, b, y, w: a * b)
    rho = abs(average(lambda a, b, y, w: y * w))
    power = gamma = 0
    for c in spins:
        py = average(lambda a, b, y, w: int(y == c))
        left = average(lambda a, b, y, w: a * (y == c)) / py
        right = average(lambda a, b, y, w: b * (y == c)) / py
        lr = average(lambda a, b, y, w: a * b * (y == c)) / py
        guard(left == right and py == Q(1, 2), "symmetry")
        gamma = max(gamma, abs(lr - left * right) / (1 - left * left))
        power += py * right * right
    guard(z == step**2 and z == power + gamma * (1 - power), "conditioning")
    guard(rho == z * z * (z - gamma) / (1 - gamma), "sharpness")
    print("binary z", z, "noise correlation", noise, "gamma", gamma, "a", power, "rho", rho)


def log_bounds(n):
    """Bound log(n) via log 2 and the atanh series on [1,2]."""

    def partial(t):
        y = (t - 1) / (t + 1)
        s = Q()
        for j in range(80):
            s += 2 * y ** (2 * j + 1) / (2 * j + 1)
        return s, s + 2 * y**161 / (161 * (1 - y * y))

    m = n.bit_length() - 1
    u, v = partial(Q(2))
    x, y = partial(Q(n, 2**m))
    return m * u + x, m * v + y


def plans(L):
    n = 3 * L**3
    gamma = Q(1, 100 * L)
    B = 4096 * 2**67
    xi = Q(1, 4 * 2**67)
    old = Q(1, 4096 * B)
    candidates = {2 * ceil(1 + v / (xi * old)) for v in log_bounds(2400 * B * n * L)}
    guard(len(candidates) == 1, "old mesh log interval")
    count = candidates.pop()
    print("original b=1 steps", count, "R (display) %.10e" % float(old * count))
    tau = Q(1, 128)
    diameter = tau / 128
    osc = 16 * diameter / tau + 8 * tau
    q = Q(1, 8)
    guard(osc / 2 <= q and 2 * q < 1, "row comparison")
    contraction = 12 * tau * (1 + 4 / (1 - 2 * q))
    limiting = 2 / (1 - contraction)
    guard(limiting < 5, "sweep")
    steps = 2 * (1 + (500 * n * L - 1).bit_length())
    guard(5 * n * Q(1, 2 ** (steps // 2 - 1)) <= gamma, "midpoint union")
    print("all visible oscillation", osc, "q", q, "contraction", contraction, "limsup", limiting)
    print("all visible steps", steps, "reads per link", steps - 1, "R", steps * tau)
    # A cell is in a geodesic ball of that diameter. Haar volume <= 2*d^3/(3*pi).
    least = ceil(9 / (2 * diameter**3))
    guard(least >= 10**13, "alphabet lower bound")
    print("alphabet > 10^13, positive words >", "10^" + str(13 * n * (steps - 1)))
    K = isqrt(4096 * n - 1) + 1
    theta = Q(8 * 64 * n, K * K)
    guard(theta <= Q(1, 8), "single slice perturbation")
    print("one snapshot K", K, "alphabet", 8 * K**3, "variance coefficient", Q(128, K * K))
    print("snapshot log10 word count (display)", "%.4f" % (n * log10(8 * K**3)))


if __name__ == "__main__":
    for a in (Q(1, 2), Q(4, 5)):
        for c in (Q(0), Q(2, 3), Q(1)):
            binary(a, c)
    plans(6)
