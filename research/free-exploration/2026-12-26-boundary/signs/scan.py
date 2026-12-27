"""Enumerate a correlated binary heat bath and check both sequential formulas."""
from fractions import Fraction as F
from itertools import product

X = list(product((-1, 1), repeat=2))


def check(ok):
    if not ok:
        raise ArithmeticError('sequential comparison')


def verify(c, steps):
    # The two spins have mean zero and correlation c. The initial density
    # tilt plays the role of a fixed posterior, not a sampled outcome.
    prob = {(x, y): (1+c*x*y)/4 for x, y in X}
    f = {(x, y): x+y for x, y in X}
    norm = sum(prob[x]*f[x]**2 for x in X)
    pair = {(x, w): prob[x]*int(x == w) for x, w in product(X, repeat=2)}
    tilt = {(x, y): 1+F(1, 4)*x+F(1, 3)*y+(x*y-c)/8 for x, y in X}

    def profile(p):
        out = {}
        for w in X:
            bit = tuple(-u for u in w)
            plus, minus = [sum(tilt[x]*p[x, z] for x in X) for z in (w, bit)]
            out[w] = ((plus+minus)/2, (plus-minus)/(plus+minus))
        return out

    def q(m):
        return 1-sum(m[w][0]*m[w][1]**2 for w in X)

    start = q(profile(pair))
    paid = F(0)
    for j in range(steps):
        # At step j retain coordinate 1-(j mod 2).
        idx = 1-j % 2
        old = profile(pair)
        weight = {}
        for v, w in product(X, repeat=2):
            weight[v, w] = (prob[w]/sum(prob[x] for x in X if x[idx] == v[idx])
                            if w[idx] == v[idx] else F(0))
        paid += sum(prob[v]*(f[v]-sum(weight[v, w]*f[w] for w in X))**2 for v in X)
        pair = {(x, w): sum(pair[x, v]*weight[v, w] for v in X)
                for x, w in product(X, repeat=2)}
        after = profile(pair)
        gain = sum(old[w][0]*(old[w][1]-after[w][1])**2 for w in X)
        check(q(after)-q(old) == gain and gain >= 0)
    move = sum(p*(f[x]-f[w])**2 for (x, w), p in pair.items())
    check(move/norm == 2-(1+c)*c**(steps-1))
    check(paid/norm == steps*(1-c)/2 and move <= 4*paid)
    return move/paid, q(after)-start


if __name__ == '__main__':
    for corr in [F(0), F(4, 5), F(9999, 10000)]:
        for steps in (1, 2, 4, 16, 64):
            ratio, gain = verify(corr, steps)
            print('c', corr, 'steps', steps, 'ratio and gain floor x 1e6',
                  int(10**6*ratio), int(10**6*gain))
