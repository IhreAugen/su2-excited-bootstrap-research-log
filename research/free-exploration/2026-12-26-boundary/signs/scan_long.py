"""Exact finite checks for LONG: randomized insertion and odd primal/dual."""
from fractions import Fraction as Q
from itertools import permutations, product
from math import factorial


def check(ok):
    if not ok:
        raise ArithmeticError("finite scan or SDP identity")


def mm(a,b):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]


def linear(*terms):
    n=len(terms[0][1])
    return [[sum(s*a[i][j] for s,a in terms) for j in range(n)] for i in range(n)]


def identity(n):
    return [[Q(i==j) for j in range(n)] for i in range(n)]


def nonnegative(a):
    # Rational Schur complements, including null pivots.
    check(a==list(map(list,zip(*a))))
    rank=0
    while a:
        p=a[0][0]
        check(p>=0)
        if p:
            a=[[r[j]-r[0]*a[0][j]/p for j in range(1,len(a))] for r in a[1:]]
            rank+=1
        else:
            check(not any(a[0]))
            a=[r[1:] for r in a[1:]]
    return rank


def sample(weights):
    d=(2*len(weights)).bit_length()-1
    states=list(product((-1,1),repeat=d))
    p=[Q(i,2*sum(weights)) for i in weights+weights[::-1]]
    unit=identity(len(states))
    mass=[[row[j]*p[i] for j in range(len(p))] for i,row in enumerate(unit)]
    kernels=[]
    for i in range(d):
        rows=[]
        for x in states:
            row=[w if x[:i]+x[i+1:]==y[:i]+y[i+1:] else Q(0) for w,y in zip(p,states)]
            rows.append([w/sum(row) for w in row])
        check(mm(rows,rows)==rows)
        kernels.append(rows)
    lap=linear((d,unit),*((-1,k) for k in kernels))
    return unit,mass,kernels,lap,p


def scan(weights):
    unit,mass,kernels,lap,_=sample(weights)
    d=len(kernels)
    check(mm(kernels[0],kernels[1])!=mm(kernels[1],kernels[0]))
    rounds=[]
    for order in permutations(range(d)):
        x=unit
        for j in order+order[::-1]:
            x=mm(x,kernels[j])
        rounds.append((Q(1,factorial(d)),x))
    loss=linear((1,unit),(-1,linear(*rounds)))
    # Congruence by I+lap avoids forming its inverse for D_*.
    a=linear((1,unit),(1,lap))
    b=mm(a,mm(loss,a))
    r=mm(a,lap)
    ranks=[]
    for bound in [linear((9,b),(-1,r)), linear((5,r),(-1,b)),linear((4,lap),(-1,loss))]:
        ranks.append(nonnegative(mm(mass,bound)))
    print("scan",weights,"ranks",ranks)


def odd_pair(rho,n):
    unit,v,k,lap,p=sample([1+rho,1-rho])
    # Aligned pair uses +1,-1 on the two configurations when profitable.
    active=Q(n*(1-rho)<1)
    f=[[active],[Q(0)],[Q(0)],[-active]]
    primal=1-mm(list(zip(*f)),mm(v,mm(linear((1,unit),(-n,lap)),f)))[0][0]
    t=min(1,n*(1-rho))
    prices=[t,Q(1),Q(1),t]
    dual=sum(x*y for x,y in zip(p,prices))
    diag=[[x*prices[i] for x in row] for i,row in enumerate(unit)]
    odd=[[1,0],[0,1],[0,-1],[-1,0]]
    slack=mm(list(zip(*odd)),mm(v,mm(linear((n,lap),(-1,diag)),odd)))
    nonnegative(slack)
    check(primal==dual)
    print("odd primal = dual",rho,n,dual)


if __name__=="__main__":
    for w in [[1,5,2,11],[77,1,2,4],[10,3,8,1]]:
        scan(w)
    for rho in [Q(1,5),Q(9,10),Q(99,100)]:
        for n in [1,3,10]:
            odd_pair(rho,n)
