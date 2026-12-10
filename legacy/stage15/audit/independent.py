"""Independent finite geometry and majorant checks. Run extended.py first or use supplied JSON."""
from fractions import Fraction as F
from itertools import combinations, product
from collections import Counter, defaultdict
from functools import lru_cache
from math import comb, prod
from pathlib import Path
import json

def check(p,why):
    if not p: raise ValueError(why)

def torus_geometry(L,mode):
    vertices=list(product(range(L),repeat=3))
    def tr(v,i):
        return tuple((x+(j==i))%L for j,x in enumerate(v))
    faces={}
    incidence=defaultdict(list)
    for v in vertices:
        for i,j in combinations(range(3),2):
            ff=frozenset([(v,i),(v,j),(tr(v,j),i),(tr(v,i),j)])
            idx=(v,i,j);faces[idx]=ff
            for e in ff:incidence[e].append(idx)
    def orientation(e):
        v,i=e; w=tr(v,i)
        return (w,v) if mode=='checker' and sum(v)%2 else (v,w)
    def rank(p,q,internal):
        dims={e:2 for e in faces[p]^faces[q]}
        if internal:
            e,=faces[p]&faces[q];dims[e]=3
        local=defaultdict(lambda:[[],[]])
        for e,dim in dims.items():
            tail,head=orientation(e)
            local[tail][0].append(dim);local[head][1].append(dim)
        d=1
        for left,right in local.values():
            # ranks of the singlet/doublet/trivalent tensor matricizations
            if not left or not right:continue
            if len(left)==len(right)==1:check(left==right,'equal bivalent labels')
            low=left if len(left)==1 else right
            check(len(low)==1,'unclassified local tensor')
            d*=low[0]
        return d
    rooted=[]
    for edge in [(u,i) for u in [(0,0,0),(L-1,0,L-1)] for i in range(3)]:
        pairs={tuple(sorted((p,q))) for p in incidence[edge] for f in faces[p] for q in incidence[f] if q!=p}
        dist=Counter((rank(p,q,False),rank(p,q,True)) for p,q in pairs)
        check(dist==({(1,1):42} if mode=='checker' else {(16,16):28,(4,12):14}), 'second vacuum layer')
        rooted.append(str(dist))
    return rooted[0]
def check_row(row):
    r=F(3,100); rs=F(row['source']);tau=F(row['tau']); b=F(49,100)
    def coefficients(t,j):
        # binomial transform of cat_{k-1} (t-11t^2/16)^k.
        v=sum(F(comb(2*i-2,i-1),i)*comb(i,j-i)*(-F(11,16))**(j-i) for i in range((j+1)//2,j+1))
        return t**j*v
    t=32*rs/3; coef=[F(0)]+[coefficients(t,j) for j in range(1,31)]
    check(all(x>0 for x in coef[1:]) and sum(coef)<b,'root partial sums')
    check(t-F(11,16)*t*t<=b*(1-b) and 3*(1-F(12,25))==tau,'barrier and drift')
    F0=F(row['eps0']);F1=F(row['eps1']);eta=F(row['eta'])
    n=3*row['L']**3;q=F(row['ratio']);m=row['m'];J=row['J']
    B=F(3,2)*n*b*b*q**(m+1)
    check(B<=eta and B/q>eta,'smallest sufficient order')
    s=(3*n*b/2).__ceil__();check(J>=6*s+16 and F(2)**(2*s-J)<=eta,'trial')
    check(max(F0,F1)<=eta and row['N']>=J*m,'compression')
    check(F(row['B_all_periods'])==tau-(10+2*tau)*eta and 4-8*eta>=tau,'Ky Fan')
    check(F(row['full_matrix_alternative_floor'])==tau-3*eta,'optimal SDP alternative')
def main():
    root=Path(__file__).resolve().parent; target=json.loads((root/'extended.json').read_text())
    rr=target['original_compiler']
    check_row(rr)
    for key in ('B_all_periods','m','tau','N','source'):
        try:
            bad=dict(rr,**{key:0});check_row(bad)
        except (ValueError,ZeroDivisionError):continue
        raise ArithmeticError('tamper accepted: '+key)
    print(json.dumps(dict(odd_positive=torus_geometry(7,'axis'),even_positive=torus_geometry(6,'axis'),
                          even_checker=torus_geometry(6,'checker'),tamper_rejections=5,
                          all_periods_analytic_lower=rr['B_all_periods'],passed=True),indent=2))
if __name__=='__main__':main()
