"""Geometry and probability checks for the annulus argument, with no vacuum data."""
from itertools import product
from fractions import Fraction as Q


def check(x,msg):
    if not x:raise ArithmeticError(msg)


def cover(a):
    points=set()
    grid=range(-a,a+1,2)
    for axis,t,u,v in product(range(3),(-a,a),grid,grid):
        pt=[u,v]
        pt.insert(axis,t)
        points.add(tuple(pt))
    for l in [1,2,3,7,16]:
        covered=set()
        for v in grid:covered.update(range((v-1)*l,(v+1)*l+1))
        check(set(range(-a*l,a*l+1))<=covered,'one-coordinate mesh')
        check(20*l-a*l>=2*l,'outward clearance')
    check(all(max(map(abs,p))==a for p in points),'shell')
    print('scale',a,'count with repeats',6*(a+1)**2,'distinct',len(points))
    return points


def binary(L):
    # Independent 2D check of even degrees -> cut parity independent of cut
    # and nontrivial lifting for every odd sample.
    sites=list(product(range(L),repeat=2))
    n=L*L
    def step(v,j):return tuple((x+(j==i))%L for i,x in enumerate(v))
    edges=[(v,step(v,j),j) for v in sites for j in (0,1)]
    odd=eligible=0
    for i in range(1<<len(edges)):
        support=[e for k,e in enumerate(edges) if i>>k&1]
        parity=0
        for v,w,j in support:parity^=(1<<sites.index(v))^(1<<sites.index(w))
        if parity:continue
        eligible+=1
        p=[[sum(j==d and v[j]==a for v,w,j in support)%2 for a in range(L)] for d in (0,1)]
        check(len(set(p[0]))==len(set(p[1]))==1,'seams')
        if not any(v[0] for v in p):continue
        odd+=1
        lifted={}
        winds=set()
        for v in sites:
            if v in lifted:continue
            lifted[v]=v
            todo=[v]
            while todo:
                z=todo.pop()
                for x,y,j in support:
                    if z not in (x,y):continue
                    dest,sign=(y,1) if z==x else (x,-1)
                    target=tuple(r+sign*(t==j) for t,r in enumerate(lifted[z]))
                    if dest not in lifted:lifted[dest]=target;todo.append(dest)
                    for t in (0,1):
                        if (target[t]-lifted[dest][t])%(2*L):winds.add(t)
        check(all(not v[0] or j in winds for j,v in enumerate(p)),'winding')
    check(eligible==2**(n+1) and 4*odd==3*eligible,'cycle space')
    print('2D lifting test L',L,'even graphs',eligible,'odd graphs',odd)


def main():
    A=cover(10)
    B=cover(17)
    M=(6*11*11)*(6*18*18)
    md=min(max(abs(a-b) for a,b in zip(v,w)) for v in A for w in B)
    check(M==1411344 and md==7,'support separation')
    print('M',M,'center clearance',md,'box clearance',md-4)
    # Only an illustration of the scalar recursion with a declared error.
    b=Q(1,2*M)
    p=b
    for j in range(7):
        eta=b*b/Q(2*100**j)
        p=M*(p*p+eta)
        check(p<b,'small probability')
        print('hypothetical epsilon=b^2/(2*100^j) j',j,'81^3*u_next %.9g'%float(81**3*p))
    binary(3)
    # On an L^3 torus one straight line, with uniform transverse location.
    # Two cubic boxes separated along the line: marginals equal joint, hence
    # order-one covariance for l=L/8 despite the vanishing one-edge density.
    for L in [80,800,8000]:
        r=L//8
        p=Q((2*r+1)**2,L**2)
        print('random straight line L',L,'density',Q(1,L**2),'box covariance %.8f'%float(p-p*p))


if __name__=='__main__':main()
