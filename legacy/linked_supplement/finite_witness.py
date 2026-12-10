#!/usr/bin/env python3
"""Strict exact-arithmetic lower exclusion / upper rank winding verifier.
k-coordinates are turns (e^{2πik}); each torus seam is harmless. Finite
driver controls order, cell budget, point budget and algebra resource guard.
"""
import argparse,itertools,json,sys
from fractions import Fraction as F
from math import factorial
from functools import lru_cache
import quaternion as q
from schur_compile import fast_second,generic_column,ORIENTATIONS
I=q.Gaussian(0,1); zero=q.Gaussian()
def size(z):
    z=q.Gaussian(z);return abs(z.re)+abs(z.im)
def norm(m):
    return max(sum(size(m[i][j]) for i in range(3)) for j in range(3))
def det(a):
    return sum(((-1 if sum(perm[i]>perm[j] for i in range(3) for j in range(i+1,3))%2 else 1)
                *a[0][perm[0]]*a[1][perm[1]]*a[2][perm[2]]
                 for perm in itertools.permutations(range(3))),zero)
def inverse(a):
    d=det(a)
    if not d:return None
    def cof(i,j):
        p,q0=[x for x in range(3) if x!=i];u,v=[y for y in range(3) if y!=j]
        return ((-1)**(i+j))*(a[p][u]*a[q0][v]-a[p][v]*a[q0][u])
    return [[cof(j,i)/d for j in range(3)]for i in range(3)]
def atan_poly(x,n):
    return sum(((-1)**j*x**(2*j+1)/(2*j+1) for j in range(n)),F(0))
@lru_cache(maxsize=128)
def pi_mid(bits):
    # atan alternating error and Machin π/4=4 atan(1/5)−atan(1/239).
    n=2;tol=F(1,2**bits)
    while 20*F(1,5)**(2*n+1)/(2*n+1)>tol:n+=1
    return 16*atan_poly(F(1,5),n)-4*atan_poly(F(1,239),n)
@lru_cache(maxsize=30000)
def phase(w,bits):
    w=F(w+F(1,2))%1-F(1,2)
    if not w:return q.Gaussian(1),F(0)
    theta=2*w*pi_mid(bits+3)
    # Complex exponential along a real axis has derivative magnitude 1 at every order.
    tol=F(1,2**(bits+3));n=1
    while F(4**(n+1),factorial(n+1))>tol:n+=1
    h=q.Gaussian(1);t0=q.Gaussian(1)
    for j in range(1,n+1):
        t0=t0*(I*theta)/j;h+=t0
    return h,2*tol
@lru_cache(maxsize=256)
def symbols(n,re,im):
    z=F(re) if not im else q.Gaussian(re,im)
    return [t[:n+1]for t in fast_second(z)] if n<=2 else [generic_column(n,z,ori) for ori in ORIENTATIONS]

class Witness:
    def __init__(self,r,n,bits=18,maxcells=20000):
        if not 0<r<=F(1,64) or n<0 or bits<1:raise ValueError("parameter range")
        self.r,self.n,self.bits,self.maxcells=r,n,bits,maxcells;self.visited=0
        if r<=F(1,200):
            self.ratio=100*r;self.majorant=1;self.band_floor=F(27,10)
        else:
            self.ratio=63*r;self.majorant=7;self.band_floor=F(11,5)
        self.tail=self.majorant*self.ratio**(n+1)
        self.frequency=2*n+4
        self.zslope=1+10*self.majorant
        self.kslope=8*self.frequency*self.majorant*self.ratio
        if n<=1:
            self.zslope=1;self.kslope=0
        elif n==2:
            # Across the full complex strip, |z/(9/2-z)| <= 1+(9/2)/(11/10)
            # and |13/2-z|>=31/10, hence |c|<.31. The diagonal
            # and 12 neighbors have summed modulus <1. Neighbors have
            # base-vertex shift at most 1 in each coordinate.
            self.zslope=1+10*r**2;self.kslope=8*r**2
    def mat(self,z,ks):
        self.visited+=1
        if self.visited>self.maxcells:raise RuntimeError("cell resource guard; no witness")
        cols=symbols(self.n,z.re,z.im)
        M=[[q.Gaussian() for j in range(3)]for i in range(3)]
        errs=[F(0)]*3
        for j,col in enumerate(cols):
            for l,bl in enumerate(col):
                for (pos,a,b),coef in bl.items():
                    h,e=phase(sum(p*k for p,k in zip(pos,ks)),self.bits)
                    c=coef*self.r**l
                    i=ORIENTATIONS.index((a,b))
                    M[i][j]+=h*c
                    errs[j]+=size(c)*e
        return M,self.tail+max(errs)
    def error(self,m,zrad,krads,phase_and_tail):
        # Conjugated drift S^[n]−(3−z)I has analytic sum-norm <majorant on Re z≤3.4;
        # every used z point has a radius-0.1 disk in that region. Matrix
        # operator 1-norm Cauchy bound gives derivative ≤10*majorant, plus identity.
        return self.zslope*zrad+self.kslope*sum(krads)+phase_and_tail
    def lower(self,upper):
        if not self.band_floor<upper<=F(33,10):raise ValueError("lower u range")
        cells=[[(self.band_floor,upper)]+[(F(0),F(1))]*3]
        while cells:
            box=cells.pop();cen=[(lo+hi)/2 for lo,hi in box];width=[(hi-lo)/2 for lo,hi in box]
            m,e=self.mat(q.Gaussian(cen[0]),cen[1:]);b=self.error(m,width[0],width[1:],e)
            inv=inverse(m)
            if inv is not None and norm(inv)*b<1:continue
            if inv is None or norm(inv)*self.tail>=1:
                raise RuntimeError("insufficient truncation margin; increase order or change u")
            weights=[self.zslope*width[0]]+[self.kslope*w for w in width[1:]]
            j=max(range(4),key=weights.__getitem__);lo,hi=box[j];half=(lo+hi)/2
            for i in [(lo,half),(half,hi)]:cells.append(box[:j]+[i]+box[j+1:])
        return dict(type="lower",u=str(upper),r=str(self.r),order=self.n,cells=self.visited)
    def upper(self,ks,kr,lo,hi,height):
        if not self.band_floor<lo<hi<F(33,10) or min(height,kr)<=0:raise ValueError("contour")
        box=[q.Gaussian(lo,-height),q.Gaussian(hi,-height),q.Gaussian(hi,height),
             q.Gaussian(lo,height),q.Gaussian(lo,-height)]
        contour=[];segments=list(reversed(list(zip(box,box[1:]))))
        while segments:
            a,b=segments.pop()
            ma,ea=self.mat(a,ks);mb,eb=self.mat(b,ks)
            delta=self.error(ma,size(b-a),[kr]*3,max(ea,eb))
            # Hadamard with column l1 norms bounds all determinant differences.
            n0=norm(ma); derr=(n0+delta)**3-n0**3;d=det(ma);e=det(mb)
            if max(abs(d.re),abs(d.im))>derr and size(e-d)<max(abs(d.re),abs(d.im)):
                contour.append(d);continue
            if (n0+self.tail)**3-n0**3>=max(abs(d.re),abs(d.im)):
                raise RuntimeError("insufficient determinant remainder; increase order")
            mid=(a+b)/2;segments.append((mid,b));segments.append((a,mid))
        winding=0
        for a,b in zip(contour,contour[1:]+contour[:1]):
            cross=a.re*b.im-a.im*b.re
            if a.im<=0<b.im and cross>0:winding+=1
            if b.im<=0<a.im and cross<0:winding-=1
        if winding<=0:raise ValueError("no positive winding")
        return dict(type="upper",r=str(self.r),k=list(map(str,ks)),k_radius=str(kr),order=self.n,
                    lo=str(lo),hi=str(hi),height=str(height),segments=len(contour),winding=winding)
def main():
    p=argparse.ArgumentParser()
    p.add_argument('branch',choices=['lower','upper']);p.add_argument('--r',type=F,default=F(1,5000))
    p.add_argument('--n',type=int,default=2);p.add_argument('--lower-u',type=F,default=F(29,10))
    p.add_argument('--kx',type=F,nargs=3,default=[F(0)]*3);p.add_argument('--kr',type=F,default=F(1,10**9))
    p.add_argument('--lo',type=F,default=F(29,10));p.add_argument('--hi',type=F,default=F(31,10))
    p.add_argument('--height',type=F,default=F(1,10));p.add_argument('--bits',type=int,default=18)
    p.add_argument('--cells',type=int,default=20000);p.add_argument('--max-terms',type=int,default=250000)
    a=p.parse_args();q.MAX_TERMS=a.max_terms
    sys.setrecursionlimit(max(sys.getrecursionlimit(),4*a.n+1000))
    w=Witness(a.r,a.n,a.bits,a.cells)
    result=w.lower(a.lower_u) if a.branch=='lower' else w.upper(a.kx,a.kr,a.lo,a.hi,a.height)
    print(json.dumps(result))
if __name__=='__main__':main()
