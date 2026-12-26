"""Exact tests of the three-face reconstruction via derivatives of quaternion words."""
from fractions import Fraction as Q
from itertools import permutations, product
from functools import lru_cache
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'probe'))
from algebra import unit, bar, mul, path, E, check, cross, dot, add, scale, rng


def solve(a, b, c, x, y, z):
    det = dot(a, cross(b, c))
    check(det != 0, 'singular test frame')
    v = add(add(scale(cross(b, c), x), scale(cross(c, a), y)), scale(cross(a, b), z))
    return scale(v, Q(1)/det)


def vertex(seed):
    rng.seed(seed)
    legs = [-3, -2, -1, 1, 2, 3]
    outside, links = {}, {a:unit() for a in legs}
    for a, b in permutations(legs, 2):
        if abs(a) < abs(b):
            outside[a, b] = mul(unit(), unit())
            outside[b, a] = bar(outside[a, b])

    @lru_cache(maxsize=None)
    def word(p, e=0, t=None, f=0, s=None):
        a, b = p
        left, right = links[a], links[b]
        if e:
            if e == a: left = mul(t, left)
            if e == b: right = mul(t, right)
        if f:
            if f == a: left = mul(s, left)
            if f == b: right = mul(s, right)
        return path((left, outside[p], bar(right)))

    @lru_cache(maxsize=None)
    def first(p, i, j):
        return word(p, i, E[j])[0] if i in p else Q(0)

    @lru_cache(maxsize=None)
    def second(p, i, j, k, l):
        if i not in p or k not in p:
            return Q(0)
        if i == k:   # covariant second derivative of a coordinate
            return -word(p)[0] if j == l else Q(0)
        return word(p, i, E[j], k, E[l])[0]

    def pair(p, q):
        return sum(first(p, e, j)*first(q, e, j)
                   for e in p if e in q for j in range(3))

    @lru_cache(maxsize=None)
    def nested(p, q, r):
        # Differentiate the actual contracted gradients, including the
        # derivative hitting q. The bypasses of these three faces are disjoint.
        return sum((second(p,e,j,k,l)*first(q,e,j)
                    + first(p,e,j)*second(q,e,j,k,l))*first(r,k,l)
                   for e in p if e in q for k in r for j, l in product(range(3), repeat=2))

    def H(p, q, r):
        return (nested(p,q,r) + nested(p,r,q) - nested(q,r,p))/2

    cnt = 0
    for perm in permutations((1, 2, 3)):
        for sig in product((1, -1), repeat=3):
            a, b, c = (x*s for x, s in zip(perm, sig))
            p, q, r, q1, r1 = (a,b), (a,c), (b,c), (a,-c), (b,-c)
            w = word(p)[0]
            P, G, T = (word(z)[1:] for z in (p,q,r))
            check((pair(p,q), -pair(p,r), pair(q,r)) ==
                  (dot(P,G), dot(P,T), dot(G,T)), 'shared edge')
            det = w*pair(q,r)-H(p,q,r)
            check(det == dot(cross(P,G),T) and det != 0, 'orientation')
            corrected = solve(P, G, cross(P,G), -pair(p,r), pair(q,r), det)
            check(corrected == T, 'third axis')
            R1 = solve(P, T, add(scale(G,w), cross(G,P)), -pair(p,r1),
                       pair(r,r1), H(p,q,r1))
            G1 = solve(P, G, add(scale(T,w), cross(P,T)), pair(p,q1),
                       pair(q,q1), H(p,q1,r))
            check((R1,G1) == (word(r1)[1:],word(q1)[1:]), 'adjacent frame')
            # True transport for two differently oriented loops at edge a.
            def next_vertex(face):
                return path((outside[face], bar(links[face[1]]), links[a]))[1:]
            for face in (p, q):
                V = next_vertex(face)
                check(mul(links[a],mul((0,)+V,bar(links[a])))[1:] == word(face)[1:],
                      'transport')
            cnt += 1
    return cnt


def moments():
    # Verify the moments-to-roots recurrence with repeated denominator values.
    for n in range(1, 21):
        x = [Q(2*j-13, 31) for j in range(n)]
        s = [Q(n), sum(x)]
        for j in range(1, n):
            G = 4*j*sum((1-t*t)*t**(j-1) for t in x)
            s.append(s[j-1]-G/(4*j))
        a = [Q(1)]
        for l in range(1, n+1):
            a.append(-sum(a[l-j]*s[j] for j in range(1,l+1))/l)
        for t in x:
            check(sum(a[j]*t**(n-j) for j in range(n+1)) == 0, 'Newton identities')
    print('power sums and polynomial roots, sizes 1..20')


if __name__ == '__main__':
    moments()
    for seed in [10113, 2119, 15073, 27205, 94175]:
        print('seed', seed, 'ordered signed frames', vertex(seed), 'exact')
