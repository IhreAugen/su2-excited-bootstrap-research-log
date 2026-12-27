"""Second check. No import from the optimizing or replayed script."""
from fractions import Fraction as F
from collections import defaultdict
from math import comb, factorial
from pathlib import Path


def bernstein(p, a, b, depth=0):
    """Certify p on [a,b] using the three degree-two control values."""
    u, w = p(a), p(b)
    m = (a+b)/2
    v = 2*p(m)-(u+w)/2
    if min(u,v,w) >= 0:
        return 1
    if depth >= 40 or min(u,w,p(m)) < 0:
        raise ArithmeticError("negative control cell or inconclusive")
    return bernstein(p,a,m,depth+1)+bernstein(p,m,b,depth+1)


def supports():
    # Read the first run's output as an untrusted certificate, check the
    # polynomial after clearing denominators; do not use its claimed vertex.
    rows = Path(__file__).with_name("transport.txt").read_text().splitlines()[2:]
    rates = {}
    for row in rows:
        g,t,b,_,z = map(F,row.split())
        if not 0 < b < t or g <= 0:
            raise ValueError(row)
        z /= 10**6
        def margin(x):
            return (4*b*(t-b)*(t*(3*x+2*t*g*(1-x)-17*b-t*z/2)-3)
                    - (t-2*b)**2*(1-x*x))
        cells = bernstein(margin, F(-1), F(1))
        print("gamma",g,"certified",z,"control intervals",cells)
        rates[g] = z
    if rates[1] < F(541,1000) or rates[2] < F(817,1000) or rates[4] < 1:
        raise ArithmeticError("quoted rates")
    # Use only exp(8)>2700, squared comparison without a sqrt(2) enclosure.
    if (sum(F(8**i,factorial(i)) for i in range(21)) <= 2700 or
            288 * 2701**2 >= 289 * 2699**2):
        raise ArithmeticError("Hessian trace via integer test")


def derivative(j, p):
    """Literal (left) multiplication by one imaginary quaternion, extended
    by the product rule to homogeneous polynomials on R^4."""
    d = defaultdict(int)
    actions = ((2,-1,4,-3),(3,-4,-1,2),(4,3,-2,-1))
    for powers, coeff in p.items():
        for src, code in enumerate(actions[j]):
            if not powers[src]:
                continue
            new = list(powers)
            new[src] -= 1
            new[abs(code)-1] += 1
            d[tuple(new)] += (1 if code > 0 else -1)*powers[src]*coeff
    return {key:c for key,c in d.items() if c}


def algebra():
    total = 0
    for k in range(1,33):
        # (x0+i x1)^k times its transforms and their infinitesimal rotations
        # are harmonic; check Laplace eigenvalue after rotating as well.
        for pair in [(0,1),(1,2),(2,3),(3,0)]:
            p = {}
            for n in range(0,k+1,2):
                a=[0]*4
                a[pair[0]],a[pair[1]]=k-n,n
                p[tuple(a)] = comb(k,n)*(-1)**(n//2)
            for q in [p]+[derivative(i,p) for i in range(3)]:
                if not q:
                    continue
                result=defaultdict(int)
                for i in range(3):
                    for term,val in derivative(i,derivative(i,q)).items():
                        result[term]+=val
                for term,val in q.items():
                    result[term]+=k*(k+2)*val
                if any(result.values()):
                    raise ArithmeticError((k,pair))
                total += 1
    print("real quaternion harmonic Casimir checks",total)


if __name__=="__main__":
    supports()
    algebra()
