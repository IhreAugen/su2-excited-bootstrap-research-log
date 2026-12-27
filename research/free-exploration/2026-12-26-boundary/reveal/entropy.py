"""Finite audit of sequential domination with non-nested conditioning.

All arithmetic is rational. KL itself is not rational. We test a stronger
quadratic inequality at the two Jensen steps, the conditional variation
bound, and compare every pair of monotone tables by an explicit coupling.
"""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product


def require(value):
    if not value:
        raise ArithmeticError("finite entropy check")


def psi2(x, p):
    return max(0, x-p)**2 / (p*(1-p))


def trial(f):
    # Last bit is an unreported common selector. Conditional probabilities
    # of the four observations use distinct bits, with interacting inputs.
    states = list(product(range(2), repeat=5))
    raw = {x: (4**(4-sum(x[:4])) * (1 + (2*x[0]+x[1]+3*x[2]*x[3]+x[4]) % 4))
           for x in states}
    total = sum(raw.values())
    q = {x: F(v, total) for x, v in raw.items()}
    mass = sum(q[x]*f(x)**2 for x in states)
    nu = {x: q[x]*f(x)**2 / mass for x in states}
    read = {x: tuple(x[j]*(1 if j == 0 else (x[j-1] ^ x[4]))
                     for j in range(4)) for x in states}
    p = F(1, 2)
    variance = F(0)
    fine = F(0)
    coarse = F(0)
    a = {}
    for i in range(4):
        groups, history = defaultdict(list), defaultdict(list)
        for x in states:
            groups[x[:i]+x[i+1:]].append(x)  # omit only the current bit
            history[read[x][:i]].append(x)
        for rows in groups.values():
            require(len({read[x][:i] for x in rows}) == 1)
            b0 = sum(q[x] for x in rows)
            b1 = sum(nu[x] for x in rows)
            require(sum(q[x]*read[x][i] for x in rows) <= p*b0)
            if b1 == 0:
                continue
            v = sum(q[x]*f(x)**2 for x in rows)-sum(q[x]*f(x) for x in rows)**2/b0
            tv = sum(abs(nu[x]/b1-q[x]/b0) for x in rows)/2
            b = sum(nu[x]*read[x][i] for x in rows)/b1
            require(max(0, b-p) <= tv and b1*mass*tv**2 <= v)
            variance += v
            fine += b1*psi2(b, p)
        for past, rows in history.items():
            z = sum(nu[x] for x in rows)
            if z:
                a[past] = sum(nu[x]*read[x][i] for x in rows)/z
                coarse += z*psi2(a[past], p)
    # Build the full joint law of B and Z by independent upgrades of zeros.
    joint = defaultdict(F)
    for x in states:
        if not nu[x]:
            continue
        y = read[x]
        leaves = {(): nu[x]}
        for i in range(4):
            t = a[y[:i]]
            r = F(1) if y[i] else (p-t)/(1-t) if t < p else F(0)
            leaves = {z+(k,): w*(r if k else 1-r)
                      for z,w in leaves.items() for k in range(2)}
        for z, w in leaves.items():
            if w:
                require(all(u <= v for u, v in zip(y,z)))
                joint[y,z] += w
    require(sum(joint.values()) == 1)
    raised = F(0)
    for i in range(4):
        by_output = defaultdict(lambda: [F(0), F(0)])
        for (y,z), w in joint.items():
            by_output[z[:i]][z[i]] += w
        for lo, hi in by_output.values():
            r = hi/(lo+hi)
            require(r >= p)
            raised += (lo+hi)*psi2(r,p)
    require(raised <= coarse <= fine <= variance/(mass*p*(1-p)))
    return raised, coarse, fine, variance/(mass*p*(1-p))


if __name__ == '__main__':
    tests = [lambda x: 1, lambda x: int(sum(x[:4]) == 4),
             lambda x: (1 + 4*x[0]) * (1 + 8*x[2]*x[3]) * (-1)**x[4],
             lambda x: 1 + 19*x[1]*(x[0] ^ x[4]) + 44*x[2] + 77*x[3],
             lambda x: (2 + 8*x[1])*(1 + 12*x[0])*(1+21*x[3])]
    print("raised <= past <= all-but-one <= variance bound (quadratic cost)")
    for f in tests:
        print(*trial(f))
