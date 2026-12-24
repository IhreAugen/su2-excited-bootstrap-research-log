"""Four static charges in pure Hamiltonian SU(2), fundamental trace divided by 2.
Exact rational Taylor coefficients. No external packages. Python >= 3.10.
"""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import permutations, product
from math import factorial, prod, isqrt

def require(t,detail):
    if not t: raise ArithmeticError(detail)

def perimeter_data(m,n):
    """Encode plaquette boundary and initial H pairing as bit sets."""
    require(1<=m<=n,"short side must be first")
    h=lambda x,y: 1 << (y*m+x)
    v=lambda x,y: 1 << ((n+1)*m+y*(m+1)+x)
    P=[h(x,y)|h(x,y+1)|v(x,y)|v(x+1,y) for y in range(n) for x in range(m)]
    return P,sum(h(x,0)|h(x,n) for x in range(m)),sum(v(0,y)|v(m,y) for y in range(n))

@lru_cache(None)
def area(m,n):
    """C_{mn} at the *lower* free shell. Exponential in the area mn."""
    P,H,V=perimeter_data(m,n)
    A=m*n; full=(1<<A)-1
    length_mask=[H]*(full+1)
    D=[F(1)]+[F(0)]*full
    for S in range(1,full+1):
        bit=S&(-S)
        length_mask[S]=length_mask[S^bit]^P[bit.bit_length()-1]
        score=F()
        sub=S
        while sub:
            bit=sub&(-sub)
            score+=D[S^bit]
            sub^=bit
        if S!=full:
            dl=length_mask[S].bit_count()-2*m
            require(dl>=2 and dl%2==0,("nonpositive denominator",S))
            score*=F(4,3*dl)
        D[S]=score
    require(length_mask[full]==V,"boundary")
    return D[-1]/(2*4**A)

def explicit_area(m,n):
    P,H,V=perimeter_data(m,n)
    total=F(0)
    for seq in permutations(P):
        E=H; val=F(1)
        for f in seq[:-1]:
            E^=f
            val*=F(4,3*(E.bit_count()-2*m))
        require(E^seq[-1]==V,"order")
        total+=val
    return total/(2*4**(m*n))

# The kernels use s^j exp(-p*s). Exponents and coefficients are exact.
K={F(3,2):F(1,4), F(-1,2):F(3,4), F():F(-1)} # K(s)=sum c exp(a s)
nu={a:c*a*a for a,c in K.items() if a}
g={(3-a,0):c/(4*(3-a)**2) for a,c in K.items()}
def tail(p,k):
    """Coefficients of exp(p*u) integral_u^infinity v^k exp(-p*v) dv."""
    require(p>0,'tail')
    return [F(factorial(k),factorial(j))/p**(k+1-j) for j in range(k+1)]

def H_times(f):
    """Integral kernel H on L2(nu). Split v at u and integrate exactly."""
    out=defaultdict(F)
    for (p,k),val in f.items():
        for a,w in nu.items():
            h=p-a
            require(h>=0,'exponential order')
            # v <= u: e^(-3u) (2+3u-3v) / 108
            for t,j,c in [(k,0,2),(k,1,3),(k+1,0,-3)]:
                q=val*w*c/108
                if h==0:
                    out[3,t+1+j]+=q/(t+1)
                else:
                    coeff=tail(h,t)
                    out[3,j]+=q*coeff[0]
                    for i,d in enumerate(coeff):
                        out[3+h,j+i]-=q*d
            # v >= u: e^(-3v) (2+3v-3u) / 108
            for t,j,c in [(k,0,2),(k+1,0,3),(k,1,-3)]:
                for i,d in enumerate(tail(h+3,t)):
                    out[3+h,j+i]+=val*w*c*d/108
    return {key:val for key,val in out.items() if val}

def inner(f,h):
    return sum(v*w*t*factorial(k+j)/(p+q-a)**(k+j+1)
               for (p,k),v in f.items() for (q,j),w in h.items() for a,t in nu.items())

@lru_cache(None)
def B(n):
    require(n>=2,"n=1 has a degenerate electric shell")
    h=g
    for _ in range(n-2):
        h=H_times(h)
    return inner(g,h)

def B_by_events(n):
    """Second method, ordered insertion times, no integral operator.
    Keep only orderings where adjacent intervals overlap.
    For a given exponential term, a time gap contributes 1/(decay rate).
    An interval may finish only once both its neighbours have started.
    """
    require(n>=2,'n')
    full=(1<<n)-1
    def sum_orders(a):
        @lru_cache(None)
        def decay(active):
            val=F(3*active.bit_count())
            if active&1: val-=a[0]
            if active&(1<<(n-1)): val-=a[n]
            for k in range(n-1):
                if ((active>>k)&3)==3: val-=a[k+1]
            require(val>0,'non-decaying time interval')
            return 1/val
        @lru_cache(None)
        def D(start,stop):
            if stop==full: return F(1)
            active=start^stop
            ways=F(0)
            for k in range(n):
                bit=1<<k
                if not start&bit: ways+=D(start|bit,stop)
                elif (active&bit) and not (((bit<<1)|(bit>>1))&(full^start)):
                    ways+=D(start,stop|bit)
            return ways*decay(active) if start else ways
        return D(0,0)
    return sum(prod(K[x] for x in a)*sum_orders(a) for a in product(K,repeat=n+1))/4**n

def radius(m):
    beta=F(1,2*(4*m+3))
    return F(3,4)*beta*(1-beta)

def limit_ratio_upper():
    # Trace H and trace H^2, the latter is an optional sharper bound
    tr=sum(w/(54*(3-a)) for a,w in nu.items())
    # u>=v, u=v+x, both orderings
    sq=sum(2*w*t/(6-a-b)*(4/(6-a)+12/(6-a)**2+18/(6-a)**3)/108**2
           for a,w in nu.items() for b,t in nu.items())
    require(tr==F(1,126) and 0<sq<tr**2,'trace')
    return tr,sq

def signed_leading(m,n):
    """(power, positive magnitude) for 2V2(m)-V4(m,n), in units of kappa."""
    require(1<=m<=n,"sides")
    if m<n: return 2*n,m*B(n)
    if m==1: return 1,area(1,1)
    return 2*n,n*B(n)+(area(2,2) if n==2 else F(0))

def safe_r(m,n,split=False):
    # The unit square binding has a second-order shift. The other cases skip k+1.
    if split:
        require(m==n,'splitting only defined here for squares')
        k,c=n*n,2*area(n,n)
    else:
        k,c=signed_leading(m,n)
    R=radius(m)
    M=F(3*m,4*m+3)
    if n==1 and not split:
        x=min(F(1,2),c*R/(4*M))
        require(M*x/(1-x)<=c*R/2,"unit square")
        return R*x
    z=min(F(1,4), c*R**k/(4*M))
    den=10**(20+len(str(z.denominator))//2)
    x=F(isqrt(z.numerator*den*den//z.denominator),den)
    require(0<x<=F(1,2) and M*x*x/(1-x)<=c*R**k/2,'sign radius')
    return R*x

def fourth_order():
    """Ordinary electric Hamiltonian perturbation on the 1x2 open strip.
    Source flags a,b record a fundamental electric line on each external edge.
    The second resolvent charge is l=0 or 1 on the common edge.
    """
    c=F(3,4)
    def ends(flag):
        return [(-c,F(1,4)),(2-c,F(3,4))] if flag else [(c,F(1))]
    def mixed(a,b):
        val=F()
        for dx,px in ends(a):
            for dy,py in ends(b):
                A,B=3*c+dx,3*c+dy
                for cas,pj in [(0,F(1,4)),(2,F(3,4))]:
                    E=4*c+dx+dy+cas
                    val+=px*py*pj*(1/A**2/B+1/B**2/A-(1/A+1/B)**2/E)/16
        return val
    co=[mixed(1,1),mixed(1,0),mixed(0,0)]
    require(co[0]-2*co[1]+co[2]==-B(2),"fourth order")
    print("Independent fourth-order strip check, E11 E10 E00:",*[str(x) for x in co])
    require(F(-21,256)+F(4,21)-F(1,12)==F(45,1792),"unit square")
    require(area(2,2)+2*B(2)==F(3792589,317837520),"square 2")

def perron():
    tr,sq=limit_ratio_upper()
    # Rayleigh quotient of H^5 g; trace and Temple inequality.
    lo=B(13)/B(12)
    var=B(14)/B(12)-lo**2
    require(var>=0 and 2*lo>tr,'Temple hypotheses')
    up=lo+var/(2*lo-tr)
    require(F(628734370,10**11)<lo<=up<F(628734372,10**11),'Perron interval')
    print("Perron interval (rounded out): 0.00628734370 < rho < 0.00628734372")

def main():
    print("Cross-checking independent algorithms")
    fourth_order()
    for d in [(1,1),(1,2),(2,2),(2,3),(1,6)]:
        require(area(*d)==explicit_area(*d),d)
    for n in range(2,5):
        require(B(n)==B_by_events(n),('events',n))
    require(area(1,1)==F(1,8),'one plaquette')
    print("Area permutations through 6 cells (selected), time orders for strips n=2,3,4 passed.")
    print("area       C_mn (off-shell at E_H for m<n)          float")
    for m,n in [(1,1),(1,2),(1,3),(1,4),(2,2),(2,3),(2,4),(2,5),(3,3),(3,4),(3,5),(4,4)]:
        val=area(m,n)
        print(f"{m} x {n}    {str(val):>36s}  {float(val):.12g}")
    print("strip n     B_n                    decimal approximation")
    for n in range(2,11):
        print(n,str(B(n)) if n<=5 else " ",f"{float(B(n)):.13g}")
    tr,sq=limit_ratio_upper()
    for n in range(2,9):
        require(0<B(n+1)/B(n)<=B(n+2)/B(n+1) and (B(n+2)/B(n+1))**2<=sq,'moment')
    print("Trace H",tr," Trace H^2",sq)
    perron()
    print("interaction: m n order magnitude (decimal), conservative sign radius (decimal display)")
    for m,n in [(1,1),(1,2),(1,3),(2,2),(2,3),(2,4),(3,3),(3,4),(4,4),(5,5)]:
        k,c=signed_leading(m,n)
        print(m,n,k,f"{float(c):.14g}",f"{float(safe_r(m,n)):.8g}",("split: "+f"{float(safe_r(m,n,True)):.8g}" if m==n and n<=4 else ''))
    print("Exact tests passed. Analytic arguments in the accompanying note are separate.")
if __name__=="__main__":
    main()
