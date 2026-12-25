#!/usr/bin/env python3
"""Additional geometry, rational-tail and rejection tests. No user files read."""
import itertools as it
from fractions import Fraction as Q
from collections import Counter,defaultdict
import verify as v

def test(ok,why):
    if not ok:raise AssertionError(why)

def geometry(L):
    def step(x,i):
        y=list(x)
        y[i]=(y[i]+1)%L
        return tuple(y)
    plaquettes=[]
    for x in it.product(range(L),repeat=3):
        for i,j in it.combinations(range(3),2):
            plaquettes.append(frozenset([(x,i),(x,j),(step(x,i),j),(step(x,j),i)]))
    edges=Counter(e for p in plaquettes for e in p)
    test(len(edges)==len(plaquettes)==3*L**3 and set(edges.values())=={4},'plaquette density')
    test(len(set(plaquettes))==len(plaquettes),'duplicates')
    adj=defaultdict(list)
    for e in edges:
        x,i=e
        adj[x].append(step(x,i))
        adj[step(x,i)].append(x)
    for x,ns in adj.items():
        common=Counter(z for y in ns for z in adj[y] if z!=x)
        test(max(common.values())==2 and not set(common).intersection(ns),'theta or triangle')
    for p in plaquettes:
        c=Counter(len(p&q) for q in plaquettes)
        test(c[1]==12 and c[4]==1 and c[2]==c[3]==0,'plaquette neighbors')
    print('periodic geometry',L,'edges and faces',len(edges),'degree 12')

def fusion():
    c=lambda n:Q(n*(n+2),4)
    w=lambda n:c(n) if n<2 else Q(2,3)*c(n)
    for i in range(1,33):
        for j in range(i,33):
            rows=[(Q(k+1,(i+1)*(j+1)),(c(i)+c(j)-c(k))/2) for k in range(j-i,j+i+1,2)]
            test(sum(p for p,g in rows)==1,'total spin')
            test(sum(p*g*g for p,g in rows)==c(i)*c(j)/3,'square trace')
            m=sum(p*abs(g) for p,g in rows)
            test(m<=Q(2,3)*w(i)*w(j) and max(abs(g) for p,g in rows)<=Q(4,3)*w(i)*w(j),'spin inequality')
            if i==1:
                test(all(2*p*abs(g)==m for p,g in rows),'half splitting')
    test(4*max(2*Q(1,32),Q(1,18))==Q(1,4),'first return')
    test(Q(1,12)-Q(1,20)+Q(1,12)==Q(7,60),'self energy')
    test(Q(1,12)-Q(1,16)*Q(2,3)-Q(3,16)*Q(2,7)==-Q(1,84),'shared edge')
    print('fusion through j=16, normalization and intermediate channels passed')

def independent_prefix(r,N,nmax):
    # Unweighted direct convolution, without using the closed generating function
    # for the residual. A lower partial sum must not exceed the certified cap.
    a,u,d=v.coefficients(r,N)
    for n in range(N+1,nmax+1):
        a.append(sum(a[i]*a[n-i] for i in range(1,n)))
    W=[Q(0)]*(N+1)
    E=lambda n:(n+1)*(n+3)
    S=Q(0)
    for n in range(N+1,nmax+1):
        W.append(sum(2*a[n-j]*u[j] for j in range(N+1))+
                 sum(u[j]*d[n-j]/3 for j in range(max(0,n-N),N+1)))
        S+=E(n)*((E(n)+3)*W[n]+sum(W[j]*(2*a[n-j]*E(j)+(d[n-j] if n-j<=N else 0))
                                  for j in range(N+1,n)))
    cap=v.moment_budget(r,N)['z']
    test(0<S<cap,'unweighted prefix')
    print(f'N={N}: direct residual orders {N+1}..{nmax} / full bound = {float(S/cap):.6f}')

def must_fail(f,label):
    try:f()
    except ArithmeticError as e:
        print('rejected:',label,'/',e)
    else:raise AssertionError(label+' should fail')

def residual_test():
    # Rank-one effective block mixed with one high state. The leading error
    # returns to P even though the Q component has been canceled exactly.
    # T = [[3,-r],[-r,5]], trial Y=(1, r/2-r^3/8), C=3-r^2/2.
    r=Q(1,16)
    y=r/2-r**3/8
    C=3-r*r/2
    pr=3-r*y-C
    qr=-r+5*y-C*y
    test(pr==r**4/8 and qr==-r**5/16,'order four return')
    # Test exact second action on the same graph, without discarding either block.
    low,high=3-r*y, -r+5*y
    test((3*low-r*high-C*C,-r*low+5*high-y*C*C)==
         ((3+C)*pr-r*qr,-r*pr+(5+C)*qr),'unprojected defect')
    result=v.short_bound(r)
    test(Q('2.9874719507')<=result<Q('2.9874719508'),'short lower with P residual')
    print('order-four P residual detected and full second action verified')

def main():
    for L in [6,7,8]:geometry(L)
    fusion()
    residual_test()
    for r,N in [(Q(1,50),16),(Q(1,16),46),(Q(3,40),90)]:
        independent_prefix(r,N,N+40)
    must_fail(lambda:v.certify(Q(1,16),46,2164),'underbudget')
    must_fail(lambda:v.certify(Q(1,16),20,2170),'order too low')
    must_fail(lambda:v.certify(Q(1,10),46,2170),'outside range')
    test(v.moment_budget(Q(1,16),46,False)['C_min']>2170,'parity ablation')
    # For p(x)<0 on (gamma,beta), three independent negative directions are
    # compatible with an unseen fourth low state if the rank input is removed.
    g=Q(29,10)
    p=lambda x:x*(x*x-g*g)*(x*x-v.BETA**2)
    test(p(Q(1,10))>0 and p(3)<0,'hidden state counterexample')
    print('PASS: negative controls and parity ablation. No claim of formal verification.')
if __name__=='__main__':
    main()
