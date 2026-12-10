"""Exact scalar certificates and finite-size implementation of the rank-one dual."""
import json
from fractions import Fraction as F
from math import ceil, comb, factorial, isqrt
from pathlib import Path

OUT = Path(__file__).resolve().parents[1] / "data" / "certificates.json"
C2 = F(71, 420)
INTERVALS = [(5000, 975000, 1), (200, 1270000, 1),
             (100, 1840000, 0), (64, 3820000, 0)]


def root_ceiling(t):
    grid = 10**14
    rad = (1 - 4*t) * grid**2
    return F(grid-isqrt(rad.numerator//rad.denominator), 2*grid)


def majorant_tail(r, d, b, k):
    t = 32*r/3
    full = 3*k + 3*(k-(1-b)*t)*k/(d-k)
    cubic = 3*t + (3+3*b/d)*t**2 + (6+3*(1+b)/d+3*b/d**2)*t**3
    return (full-cubic)/r**4


def interval(den, cap, both):
    r = F(1, den)
    t = 32*r/3
    k = root_ceiling(t)
    d = F(149,450) if both else F(1,3)
    signed = majorant_tail(r, d, F(1,32), k)
    generic = majorant_tail(r, d, F(1), k)
    tau = 3-C2*r**2-cap*r**4
    record = dict(r=r, C=cap, upper_included=bool(both), d=d, k_upper=k,
                  coefficient_bound=signed, generic_coefficient_bound=generic,
                  tau=tau, B_lower=tau-16*r**4, unsigned_B_lower=3*(1-k)-16*r**4)
    if both:
        record["finite_gap_upper"] = 3-C2*r**2+(cap+2)*r**4
    return record


def tail_values(nlinks, r, cutoff):
    n = cutoff+1
    f = 2*(16*r)**n/(factorial(n)*factorial(n+2))
    t = F(1)
    for i in range(1,n+1):
        c = F(i*(i+2),4)
        if c > 4:
            t = min(F(1), 4*r*t/(c-4))
    a0,a1=1-nlinks*f*f,1-nlinks*t*t
    if min(a0,a1)<=0:
        return None
    return (2*r*nlinks*f/a0, (8*nlinks*t*t+2*r*nlinks*t)/a1)


def tail_cut(nlinks,r,tol):
    cutoff=0
    while True:
        eps=tail_values(nlinks,r,cutoff)
        if eps is not None and max(eps)<=tol:
            return cutoff,eps
        cutoff+=1


def plan(L,den):
    r=F(1,den)
    tol=r**4
    edges=3*L**3
    rho=128*r/3
    a=16*r
    p=a/(1-rho)
    m=3
    while edges*p*rho**m>tol:
        m+=1
    size=ceil(edges*p)
    order=6*size+16
    while F(2)**(2*size-order)>tol or F(2)**(2+2*size-2*order)>tol:
        order+=1
    cut,eps=tail_cut(edges,r,tol)
    return dict(L=L,r=r,m=m,K=order,N=max(m*order,cut),N_tail=cut,
                eta=tol,eps0_tail_ceiling=eps[0],eps1_tail_ceiling=eps[1])


def finite_witness(L,den,improved):
    r=F(1,den)
    n=3*L**3
    a=r/3
    s=n*a
    if s>=1 and not improved:
        raise ValueError("This finite witness uses the proof for S<1")
    nu=4*n*a*a
    tau=3-32*r
    if improved:
        # sqrt(M4) <= ceil(sqrt(3 n^2-n))/4.
        sqrt_bound = F(isqrt(3*n*n-n)+1,4)
        zeta = min(F(1), 3**ceil(s)*s*a*a*sqrt_bound/3)
    else:
        zeta=s**3/(3*(1-s))
    c=-nu/2
    ell=-nu
    margin=r**4
    y=tau*(1-zeta)-nu-margin
    sA=2*y-tau
    m2=F(n,4)
    m4=F(3*n*n-n,16)
    norm=1+2*a*a*m2+a**4*m4/4
    U=((3*a*a-2*r*a)*m2+(a**4-r*a**3)*m4)/norm
    cut,eps=tail_cut(n,r,margin)
    N=max(cut,2)
    eps0,eps1=tail_values(n,r,N)
    d0=U-ell+eps0
    low=sA-2*U-eps0-eps1
    high=4-2*d0
    return dict(L=L,r=r,improved=improved,N=N,Lambda=4,tau=tau,c=c,zeta=zeta,delta=margin,
                s_A=sA,ell_A=ell,U=U,epsilon0=eps0,epsilon1=eps1,d0=d0,
                B=min(low,high),low=low,high=high,K=2,trial_norm_squared=norm)


def local_probe(r):
    x=4*r/(3-4*r)
    m=(1-x*x)/4-r*x
    w=x+x*x
    var=m-w*w
    return dict(r=r,m_floor=m,var_floor=var,R=(1-m)/var,
                mass_at_3_01=var-(1-m)/F(301,100),mass_at_4=var-(1-m)/4)


payload=dict(intervals=[interval(*i) for i in INTERVALS],
             plans=[plan(L,den) for den in [200,100,64] for L in [6,7,12]],
             finite=[finite_witness(L,den,False) for L,den in [(6,500),(7,500),(6,280),(7,400)]] + [finite_witness(L,den,True) for L,den in [(6,280),(7,400),(6,200),(7,200),(6,100)]],
             local_probe=local_probe(F(1,200)))
OUT.write_text(json.dumps(payload,default=str,indent=2)+'\n')
for row in payload["finite"]:
    print("finite", row["L"],str(row["r"]),row["N"],
          *(f"{float(row[field]):.11g}" for field in ["s_A","ell_A","U","epsilon0","epsilon1","d0","B"]))
for row in payload["intervals"]:
    print("all L", str(row["r"]),row["C"],float(row["B_lower"]))
for row in payload["plans"][:3]:
    print("plan",row["L"],row["m"],row["K"],row["N"],row["N_tail"])
print("probe",float(payload["local_probe"]["R"]),float(payload["local_probe"]["mass_at_3_01"]))
