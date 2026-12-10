"""Independent low-order checks via differential stencils and Haar projectors.

Shares the plaquette tree and polynomial reduction. Independently builds the
electric matrix, Casimir spectral projections, and spherical moment recurrence. Casimir projections come from the electric labels
actually accessible after at most three Wilson factors, by exact interpolation.
"""
from fractions import Fraction as F
from pathlib import Path
from functools import lru_cache
from itertools import combinations,product
from collections import defaultdict,Counter
from math import prod
import json
from cluster import Cluster,shapes,canon,plus,mult,reduce,edges,require
class Engine:
    def __init__(self,ps):
        obj=Cluster(ps)
        # Local quaternion Lie matrices inferred by multiplying e_i using
        # (a,u)(b,v)=(ab-u.v, av+bu+u cross v); no Krylov or scalar solver.
        self.P=obj.face;self.W=obj.W;self.n=len(self.P)
        self.actions=[]
        for ds in obj.deriv:
            for ax in (1,2,3):
                A=defaultdict(lambda:defaultdict(int));u=ax-1
                for j,l,ri in ds:
                    A[4*j][4*j+ax]-=l+ri
                    A[4*j+ax][4*j]+=l+ri
                    for v in range(3):
                        if u==v:continue
                        b=3-u-v
                        plus(A[4*j+1+b],{4*j+1+v:(1 if (u,v) in ((0,1),(1,2),(2,0)) else -1)},l-ri)
                self.actions.append(A)
        self.h1=lru_cache(None)(self.h1)
    def h1(self,m):
        st=defaultdict(F)
        for A in self.actions:
            for i,old in enumerate(m):
                rem=m[:i]+m[i+1:]
                for a,v in A.get(old,{}).items():
                    for b,w in A.get(a,{}).items():
                        st[tuple(sorted(rem+(b,)))]-=F(v*w,4)
                    for j,o in enumerate(rem):
                        for b,w in A.get(o,{}).items():
                            st[tuple(sorted(rem[:j]+rem[j+1:]+(a,b)))]-=F(v*w,4)
        return reduce(st)
    def h(self,p):
        y={}
        for m,t in p.items():plus(y,self.h1(m),t)
        return y
    def energy_options(self,faces):
        counts=Counter(e for i in faces for e in edges(self.ps[i]))
        e={0}
        for n in counts.values():
            e={s+j*(j+2) for s in e for j in range(n,-1,-2)}
        return sorted(F(s,4) for s in e)
    def resol(self,p,e,spect):
        if not p:return {}
        # Newton interpolation in exact divided differences of (e-h)^dagger.
        coef=[1/(e-v) if v!=e else F(0) for v in spect];base=coef[:1]
        for j in range(1,len(spect)):
            coef=[(coef[i+1]-coef[i])/(spect[i+j]-spect[i]) for i in range(len(coef)-1)]
            base+=coef[:1]
        y={}
        for z,a in reversed(list(zip(spect,base))):
            old=y;y=self.h(old)
            plus(y,old,-z);plus(y,p,a)
        return y
    @staticmethod
    @lru_cache(None)
    def haar(m):
        # Direct recursive integration on the unit sphere (d=4).
        c=Counter(m);val=F(1)
        for j in set(i//4 for i in m):
            b=[c[4*j+s]for s in range(4)]
            if any(x%2 for x in b):return 0
            d=0
            for x in b:
                for p in range(1,x,2):
                    val*=F(p,4+d);d+=2
        return val
    def ip(self,p,q):
        return sum(a*b*self.haar(tuple(sorted(m+n))) for m,a in p.items()for n,b in q.items())
    def layers(self,start):
        e=3 if start is not None else 0
        v={};w={};wv={}
        initial=(start,) if start is not None else ()
        for i in range(self.n):
            one=(i,)+initial;y=self.P[i]
            if initial:y=mult(y,self.P[start]);y={m:2*a for m,a in y.items()}
            y=self.resol(reduce(y),e,self.energy_options(one))
            plus(v,y)
            for j in range(self.n):
                two=(j,)+one;yy=reduce(mult(y,self.P[j]))
                plus(w,yy);plus(wv,self.resol(yy,e,self.energy_options(two)))
        return v,w,wv
    def amplitude(self,ps):
        self.ps=ps;s=[self.layers(i) for i in range(self.n)]
        K=[[self.ip(self.P[i],s[j][1])*2 for j in range(self.n)]for i in range(self.n)]
        T=[[self.ip(s[i][0],s[j][0]) for j in range(self.n)]for i in range(self.n)]
        u,w,r=self.layers(None);vac=self.ip(w,r)-self.ip({():1},w)*self.ip(u,u)
        return sum(self.ip(si[1],sj[2]) for si in s for sj in s)-sum(
            sum(K[i][j] for i in range(self.n))*sum(T[j][k]for k in range(self.n)) for j in range(self.n))-self.n*vac
def main():
    folder=Path(__file__).resolve().parent;known=json.loads((folder/'coeff.json').read_text());wanted={tuple((tuple(x),i,j)for x,i,j in key):F(amp) for key,m,amp,val in known['clusters']};count=0
    for k in shapes():
        got=Engine(k).amplitude(k)
        require(wanted[k]==got,f'new local electric and resolvent operators disagree: {k}: {wanted[k]} != {got}')
        count+=1
    print('independent differential matrices, individual energy-label projection polynomials, and Haar recursion PASS:',count)
if __name__=='__main__':main()
