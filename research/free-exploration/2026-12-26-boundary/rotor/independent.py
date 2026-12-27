"""Check the rotor lines directly at dyadic t, without determinant polynomials."""
from fractions import Fraction as F
from pathlib import Path
from math import factorial, isqrt

HERE = Path(__file__).resolve().parent


def good(t, beta, intercept):
    # For j=0,...,8 use leading pivots instead of integrating out the tail first.
    # The last pivot represents the bound on the complement j>=9.
    x = t*t
    pivot = x+intercept
    for j in range(1,10):
        if pivot <= 0:
            return False
        energy = x if j<9 else -1
        pivot = energy+intercept+beta*j*(j+2)/4-x/pivot
    return pivot > 0


def subdivisions(k, count):
    beta = F(k*100,9114)
    intercept = F(count,100000)
    work = [(F(0),F(1))]
    n, depth = 0, 0
    while work:
        a,b = work.pop()
        margin = (b-a)**2/4
        if good(a,beta,intercept-margin) and good(b,beta,intercept-margin):
            n += 1
            depth = max(depth,(b-a).denominator.bit_length()-1)
            continue
        if b-a <= F(1,2**22):
            raise ArithmeticError(("grid exhausted",k,a,b))
        work.extend([(a,(a+b)/2),((a+b)/2,b)])
    return n,depth


def axis(L):
    # Instead of radical identities, use a cosine polynomial at rounded-down angles.
    # pi > rational shown follows by alternating series in Machin's formula.
    def arc(z,n):
        return sum(F((-1)**j,(2*j+1)*z**(2*j+1)) for j in range(n))
    p = F(3141592653,10**9)
    if not p < 16*arc(5,8)-4*arc(239,3):
        raise ArithmeticError("pi")
    grid = []
    for i in range(L):
        t = 2*p*min(i,L-i)/L
        grid.append(min(F(1),sum((-1)**k*t**(2*k)/factorial(2*k) for k in range(11))))
    mean = sum(isqrt((1-(x+y)/2)*10**20//1) for x in grid for y in grid)
    return F(mean,10**10*L**2)**2


if __name__ == "__main__":
    for L,c in [(6,9114),(24,9178)]:
        lower = axis(L)
        if lower < F(c,10000):
            raise ArithmeticError(L)
        print("L",L,"squared lower x 1e9 floor",lower*10**9//1)
    seen = set()
    counts = []
    for row in (HERE/"supports.txt").read_text().splitlines():
        if row.startswith("line "):
            _, k, d, _ = row.split()
            seen.add(int(k))
            counts.append(subdivisions(int(k),int(d)))
    if seen != set(range(12,115)) or len(counts) != len(seen):
        raise ArithmeticError("support inventory")
    print("dyadic t intervals",sum(n for n,d in counts),"largest depth",max(d for n,d in counts))
