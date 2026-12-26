"""Check the prefix radial flow, cross frequencies and finite-jet reconstruction."""
from itertools import product
from fractions import Fraction as Q
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'probe'))
from algebra import unit, bar, path, mul, scale, check, dot, I, E, add


def tangent(u, z):
    return path((z, (0,)+u, bar(z)))[1:]


def radial():
    total = 0
    for _ in range(12):
        n = tangent((1, 0, 0), unit())
        N = (0,)+n
        p = add(scale(I, Q(3,5)), scale(N, Q(4,5)))
        q = [unit() for _ in range(3)]
        q.append(mul(bar(path(q)), p))
        pref = [path(q[:j]) for j in range(5)]
        axes = [path((bar(z), N, z)) for z in pref[:4]]
        for j in range(4):
            grad = []
            for t in E:
                g = list(q)
                g[j] = mul(t, g[j])
                grad.append(path(g)[0])
            check(tuple(grad) == scale(axes[j][1:], Q(-4,5)), 'gradient of trace')
        for x, y in [(Q(3,5),Q(4,5)), (Q(15,17), Q(-8,17)),
                     (Q(399,401),Q(40,401)),
                     (Q(-1),Q(0))]:
            check(x*x+y*y == 1, 'unit parameter')
            links = [mul(add(scale(I,x),scale(a,-y)), g) for a,g in zip(axes,q)]
            for j in range(1,5):
                phase = path([add(scale(I,x),scale(N,-y))]*j)
                check(path(links[:j]) == mul(phase,pref[j]), 'prefix flow')
            if x == -1:
                check(all(t==scale(s,-1) for t,s in zip(links,q)), 'face four signs')
            for j, inverse in product(range(4),(False,True)):
                a, b = unit(), unit()
                def scalar(u):
                    return path((a,bar(u) if inverse else u,b))[0]
                check(scalar(links[j]) == x*scalar(q[j])-y*scalar(mul(axes[j],q[j])),
                      'sine and cosine of neighboring face')
                total += 1
    print('mixed orientations', total, 'prefix and single-edge response exact')


def conv(x,y):
    z = [Q(0)]*(len(x)+len(y)-1)
    for i,a in enumerate(x):
        for j,b in enumerate(y):
            z[i+j] += a*b
    return z


def rational(w):
    p, q = [0], [1]
    for j, y in enumerate(w, 1):
        c = (1-y)/(1+y)
        d = [Q(1)] + [Q(0)]*(j-1) + [c]
        a = [Q(0)]*j+[j*c]
        p = [b+c for b,c in zip(conv(p,d),conv(q,a))]
        q = conv(q,d)
    return p,q


def jet(w):
    """Differentiate the autonomous polynomial ODE, using normalized jets."""
    p = [Q(0)]*13
    for i,y in enumerate(w,1):
        g = [y]
        for j in range(12):
            d = conv(g,g)[j]
            g.append(4*i*(int(j==0)-d)/(j+1))
        p = [a+i*b for a,b in zip(p,g)]
    return tuple(p)


def main():
    radial()
    roots = [Q(-4,7),Q(-1,4),Q(0),Q(1,4),Q(4,7)]
    records = {}
    for w in product(roots,repeat=3):
        s = jet(w)
        check(s not in records, 'ambiguous jets')
        records[s] = w
        # Check (6-A)/2 = P(exp(-8u))/Q(exp(-8u)) by exponential coefficients.
        p,q = rational(w)
        def compose(poly):
            from math import factorial
            return [sum(a*(-8*i)**n for i,a in enumerate(poly))/factorial(n)
                    for n in range(13)]
        a = [-x/2 for x in s]
        a[0] += 3
        check(conv(a,compose(q))[:13] == compose(p), 'rational and tangent jets')
    print('triples', len(records), 'all 13 jets vs polynomial ODE including coincidences')


if __name__=='__main__':
    main()
