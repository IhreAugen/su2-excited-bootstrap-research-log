"""Exact sparse functions on SU(2)^links; ascending square-root-free Haar convention."""
import sys
if hasattr(sys,'set_int_max_str_digits'):
    sys.set_int_max_str_digits(0)
from fractions import Fraction as F
from functools import lru_cache
from math import factorial
from operator import mul
from functools import reduce

# A basis element is a sorted tuple (link key, four component exponents).
ZERO={}
ONE={():F(1)}
MAX_TERMS=250000
def add(*polys):
    out={}
    for p in polys:
        for m,a in p.items():
            v=out.get(m,0)+a
            if v: out[m]=v
            else: out.pop(m,None)
        if len(out)>MAX_TERMS:
            raise RuntimeError("resource guard: polynomial term count")
    return out

def scale(p,a):
    return {m:v*a for m,v in p.items()} if a else {}

@lru_cache(maxsize=100000)
def reduce_one(e):
    """x0^2 = 1-x1^2-x2^2-x3^2; multinomial expansion in one step."""
    k=e[0]//2
    if not k: return ((e,1),)
    out=[]
    for a in range(k+1):
        for b in range(k+1-a):
            for c in range(k+1-a-b):
                n=a+b+c; coeff=(-1)**n*factorial(k)//(factorial(k-n)*factorial(a)*factorial(b)*factorial(c))
                out.append(((e[0]%2,e[1]+2*a,e[2]+2*b,e[3]+2*c),coeff))
    return tuple(out)

def product_monomials(m,n):
    a=dict(m)
    for site,e in n:
        a[site]=tuple(x+y for x,y in zip(a[site],e)) if site in a else e
    accum={():1}
    for k,h in sorted(a.items()):
        choices=reduce_one(h);nxt={}
        for left,c in accum.items():
            for e,b in choices:
                key=left+((k,e),) if any(e) else left
                nxt[key]=nxt.get(key,0)+c*b
        accum=nxt
    return accum

def times(p,q):
    if len(p)*len(q)>MAX_TERMS*30: raise RuntimeError("resource guard: polynomial multiplication")
    out={}
    for m,a in p.items():
        for n,b in q.items():
            for key,v in product_monomials(m,n).items():
                out[key]=out.get(key,0)+a*b*v
        if len(out)>MAX_TERMS: raise RuntimeError("resource guard: polynomial term count")
    return {m:c for m,c in out.items() if c}

def coordinate(site,b): return {((site,tuple(int(k==b) for k in range(4))),):F(1)}

@lru_cache(maxsize=10000)
def haar_monomial(e):
    if any(a%2 for a in e): return F(0)
    ns=[a//2 for a in e]
    odd=lambda k: reduce(mul,range(1,2*k,2),1)
    return F(reduce(mul,(odd(k) for k in ns),1),2**sum(ns)*factorial(1+sum(ns)))
def haar(p):
    return sum((v*reduce(mul,(haar_monomial(e) for _,e in m),F(1)) for m,v in p.items()), F(0))

def translate(p,delta):
    return {tuple(((x+delta[0],y+delta[1],z+delta[2],a),e) for (x,y,z,a),e in m):v for m,v in p.items()}

# C=-Delta_{unit S3}/4. On homogeneous monomial degree d, one contribution is
# [(d(d+2))*p - Euclidean_laplacian(p)]/4, using |q|^2=1 on restriction.
def electric(p):
    out={}
    for m,v in p.items():
        c=sum(sum(e)*(sum(e)+2) for _,e in m)
        if c: out[m]=out.get(m,0)+v*F(c,4)
        for i,(site,e) in enumerate(m):
            for b,n in enumerate(e):
                if n<2: continue
                h=tuple(x-2*(j==b) for j,x in enumerate(e))
                mono=m[:i]+(((site,h),) if any(h) else ())+m[i+1:]
                out[mono]=out.get(mono,0)-v*F(n*(n-1),4)
    return {m:c for m,c in out.items() if c}

def gamma(p,q):
    return scale(add(times(electric(p),q),times(p,electric(q)),scale(electric(times(p,q)),-1)),F(1,2))

def support(p): return frozenset(site for m in p for site,_ in m)
def move(x,i,n=1): return tuple(v+n*(j==i) for j,v in enumerate(x))
def edges(c):
    x,i,j=c
    return ((x+(i,),1),(move(x,i)+(j,),1),(move(x,j)+(i,),-1),(x+(j,),-1))
def faces_on_edge(site):
    x=site[:3];a=site[3]
    for b in range(3):
        if a!=b:
            i,j=sorted((a,b))
            yield (x,i,j)
            yield (move(x,b,-1),i,j)

def qmul(x,y):
    a,b,c,d=x;e,f,g,h=y
    return (add(times(a,e),scale(times(b,f),-1),scale(times(c,g),-1),scale(times(d,h),-1)),
            add(times(a,f),times(b,e),times(c,h),scale(times(d,g),-1)),
            add(times(a,g),scale(times(b,h),-1),times(c,e),times(d,f)),
            add(times(a,h),times(b,g),scale(times(c,f),-1),times(d,e)))

@lru_cache(maxsize=512)
def plaquette(face):
    q=(ONE,{},{},{})
    for site,sign in edges(face):
        link=tuple(scale(coordinate(site,i),1 if i==0 else sign) for i in range(4))
        q=qmul(q,link)
    return q[0]

class Gaussian:
    """Exact Q(i) for complex contour vertices. Coefficient dictionaries also accept F."""
    __slots__=('re','im')
    def __init__(self,re=0,im=0):
        if isinstance(re,Gaussian):
            self.re,self.im=re.re,re.im
            if im: raise ValueError("Gaussian second argument")
        else: self.re,self.im=F(re),F(im)
    def __bool__(self):return bool(self.re or self.im)
    def __neg__(self):return Gaussian(-self.re,-self.im)
    def __add__(self,b):
        b=Gaussian(b); return Gaussian(self.re+b.re,self.im+b.im)
    __radd__=__add__
    def __sub__(self,b):return self+(-Gaussian(b))
    def __rsub__(self,b):return Gaussian(b)+(-self)
    def __mul__(self,b):
        b=Gaussian(b)
        return Gaussian(self.re*b.re-self.im*b.im,self.re*b.im+self.im*b.re)
    __rmul__=__mul__
    def __truediv__(self,b):
        b=Gaussian(b);d=b.re*b.re+b.im*b.im
        return self*Gaussian(b.re/d,-b.im/d)
    def __rtruediv__(self,b):return Gaussian(b)/self
    def __eq__(self,b):
        try: b=Gaussian(b)
        except (TypeError,ValueError): return False
        return self.re==b.re and self.im==b.im
    def __repr__(self):return f"({self.re},{self.im})"

def spectral_function(p, fn):
    """Newton interpolation on the exact finite set of possible h eigenvalues.
    One monomial, degree m per link, restricts to harmonics m,m-2,... .
    A component quotient cannot increase degrees. Remove impossible cross-monomial
    energies by using union of monomial-wise Cartesian sums."""
    if not p:return {}
    eig4=set()
    for m in p:
        choices={0}
        for site,e in m:
            degree=sum(e)
            choices={left+j*(j+2) for left in choices for j in range(degree,-1,-2)}
        eig4.update(choices)
    x=[F(q,4) for q in sorted(eig4)]
    tab=[fn(e) for e in x]
    if all(v==tab[0] for v in tab):return scale(p,tab[0])
    coeff=[tab[0]]
    for k in range(1,len(x)):
        tab=[(tab[i+1]-tab[i])/(x[i+k]-x[i]) for i in range(len(tab)-1)]
        coeff.append(tab[0])
    out=scale(p,coeff[-1])
    for j in range(len(coeff)-2,-1,-1):
        out=add(electric(out),scale(out,-x[j]),scale(p,coeff[j]))
    return out

def inverse_h(p):return spectral_function(p,lambda e: 1/e if e else F(0))
def inverse_Q(p,z):
    # Callers are gauge invariant. Interpolation may list unphysical energy
    # 11/4 from an individual monomial before Gauss cancellations, even at
    # z=11/4. Every physical complement has h >= 9/2.
    return spectral_function(p,lambda e: 1/(e-z) if e>=F(9,2) else F(0))
