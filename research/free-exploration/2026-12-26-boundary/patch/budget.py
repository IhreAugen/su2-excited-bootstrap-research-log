"""Rational checks for the energy barriers and the normalized change of measure."""
from fractions import Fraction as Q
from itertools import product


def check(value, msg):
    if not value:
        raise ArithmeticError(msg)


def barrier(c, A, d):
    check(4*c**3 > 9*A*d*d, "gate")
    print("c, gradient, strict lower coefficient", c, A, d)


def branch(x, a):
    return (x*x+a*a)/(2*a) if abs(x) <= a else abs(x)


def mixture():
    a = Q(1, 2)
    # Sweep a cover of both pieces, including the junctions and zero.
    # Work with squared wave functions, not a sign convention at zero.
    for i in range(-120, 121):
        x = Q(i, 36)
        h = branch(x, a)
        p = h+x
        m = h-x
        check(min(p,m)>=0 and p-m==2*x, "density difference")
        check(p*m == (max(a*a-x*x, 0)/(2*a))**2, "overlap")
        if abs(x) <= a:
            check(p == (a+x)**2/(2*a) and m == (a-x)**2/(2*a), "junction")
        else:
            check(max(p,m)==2*abs(x), "outer piece")
    print("pair check 241 arguments, including both junctions")


def antipodal(n, weights):
    """Compare the directed and undirected capacities of every antipodal cut."""
    vertices = range(1 << n)
    mask = len(vertices)-1
    total = sum(weights)
    mass = [Q(w, total) for w in weights]
    check(mass == mass[::-1], "antipodal law")
    smallest = Q(n)
    count = 0
    for half in product([0, 1], repeat=len(vertices)//2):
        sign = half + tuple(1-i for i in reversed(half))
        lhs = sum(mass[i] for i in vertices for d in range(n)
                  if sign[i] != sign[i^(1<<d)])
        rhs = sum(mass[i]+mass[i^(1<<d)] for i in vertices for d in range(n)
                  if i < (i^(1<<d)) and sign[i] != sign[i^(1<<d)])
        check(lhs == rhs and all(sign[i]!=sign[i^mask] for i in vertices), "capacity")
        smallest = min(smallest, rhs)
        count += 1
    check(smallest <= 1, "coordinate upper")
    if len(set(weights)) == 1:
        # Count load under the fixed coordinate order independently.
        load = {}
        for i in vertices:
            v = i
            for d in range(n):
                w = v^(1<<d)
                e = min(v,w), max(v,w)
                load[e] = load.get(e,0)+mass[i]
                v = w
            check(v == i^mask, "path")
        check(all(v == mass[i]+mass[j] for (i,j),v in load.items()), "saturation")
        check(smallest == 1, "uniform cut")
    print("dimension, cuts, least capacity", n, count, smallest)


if __name__ == "__main__":
    mixture()
    barrier(2*Q(".06367")+4*Q(".00828"), Q(5,4), Q(".0383"))
    barrier(Q(".08185266"), 1, Q(".0468")/3)
    m = Q(5, 26)
    drop = m-Q(9, 104)
    check((35*drop-37*m**3)/36>Q(".095"), "tree pressure")
    barrier(Q(".095"), Q(9, 8), Q(".0184"))
    for n in [2, 3, 4]:
        antipodal(n, [1]*(1<<n))
        antipodal(n, [2**abs(2*i.bit_count()-n) for i in range(1<<n)])
