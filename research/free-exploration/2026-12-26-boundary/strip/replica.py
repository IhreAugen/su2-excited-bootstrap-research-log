"""Two copies of a square. Direct quaternion and Haar integrations, no spin cutoff."""
from fractions import Fraction as R
from itertools import product
from functools import cache
from math import prod, comb


def check(test, data):
    if not test:
        raise ArithmeticError(data)


def multiply(i, j):
    """Signed product of quaternion basis elements, including the unit."""
    if i == 0 or j == 0:
        return 1, i+j
    if i == j:
        return -1, 0
    return (1 if (j-i) % 3 == 1 else -1), 6-i-j


def loop(x, z, u, v):
    """Real part of X U Z^* V^* on basis elements."""
    a, i = multiply(x, u)
    b, j = multiply(i, z)
    return (v == j)*a*b*(1 if z == 0 else -1)


def basis(u, v, y, t):
    return (int(u == v and y == t), int(u == y and v == t), int(u == t and v == y))


D = range(4)


def rung():
    # Check all coefficients after fixing the starting rung frames to identity.
    for i in product(D, repeat=4):
        u, v, y, t = i
        F, A, C = basis(*i)
        def term(x, z):
            return loop(x, z, u, v)*loop(x, z, y, t)
        s = sum(term(x, 0)+term(0, x) for x in D)
        d = sum(term(x, z) for x in D for z in D)
        check((term(0, 0), s, d) == (F, 2*(F+A-C), 4*A), (i, s, d))
    print('rung projections: 256 tensor entries')


@cache
def sphere(word):
    counts = [word.count(i) for i in D]
    if any(c % 2 for c in counts):
        return R()
    return R(prod(prod(range(1, c, 2)) for c in counts), prod(range(4, 4+len(word), 2)))


def haar():
    words = [[i for i in product(D, repeat=4) if basis(*i)[k]] for k in range(3)]

    def inner(a, b, mode):
        # 0: no insertion, 1: W_1 twice, 2: W_1 then projection on
        # constants of (u,v), W_1 again. The other private pair is odd.
        total = R()
        for (u, v, y, t), (i, j, z, x) in product(a, b):
            ext = sphere((y,z))*sphere((t,x))
            if not ext:
                continue
            if mode == 0:
                total += ext*sphere((u,i))*sphere((v,j))
            else:
                for k, l in product(D, repeat=2):
                    if mode == 1:
                        total += ext*sphere((u,i,k,l))*sphere((v,j,k,l))
                    else:
                        total += ext*sphere((u,k))*sphere((v,k))*sphere((i,l))*sphere((j,l))
        return total

    gram = []
    for mode in range(3):
        mat = [[inner(a,b,mode) for b in words] for a in words]
        print('Haar', mode, ' / 1024', [[int(z*1024) for z in row] for row in mat])
        gram.append(mat)
    return gram


def check_norms(gram):
    def norm(M, vec):
        return sum(a*b*M[i][j] for i,a in enumerate(vec) for j,b in enumerate(vec))
    # Both sides are quartics. Compare at five distinct rational points.
    for k in range(5):
        p = R(k, 4)
        vec = (p*(1+p)/2, (1-p**2)/4, -p*(1-p)/2)
        base, rud, sub = [norm(m, vec) for m in gram]
        check(base == (1+3*p**2)**2/256, (p, base))
        check(2*(rud-sub) == (127*p**4+20*p**3+106*p**2-12*p+15)/8192,
              (p, 2*(rud-sub)))
    print('two quartic identities: 5 interpolation nodes each')


def envelope():
    # Difference between squared majorant and the quartic in the text.
    a, b = R(11,250), R(27,200)
    diff = [v-R(t,8192) for v,t in zip((a*a,0,2*a*b,0,b*b), (15,-12,106,20,127))]
    def bernstein(n, j):
        # Transform p=(j+x)/n. Then use x^l=sum C(i,l)/C(4,l) B_i^4.
        power = [sum(diff[k]*comb(k,l)*j**(k-l)/n**k for k in range(l,5)) for l in range(5)]
        return [sum(power[l]*comb(i,l)/comb(4,l) for l in range(i+1)) for i in range(5)]
    n = 8
    m = min(min(bernstein(n,j)) for j in range(n))
    print('squared envelope', n, 'subintervals, least Bernstein coefficient', m)
    check(m > 0, m)


if __name__ == '__main__':
    rung()
    check_norms(haar())
    envelope()
