"""Finite independent checks of the common gauge and the two-window weights."""
from fractions import Fraction as Q
from itertools import product


def check(condition, label):
    if not condition:
        raise ValueError(label)


def matrix():
    # Build the 6-leg projection explicitly, compose with a nontrivial
    # orthogonal rotation, and append the common part of the covariance.
    R=((Q(1,3),Q(2,3),Q(-2,3)),(Q(-2,3),Q(2,3),Q(1,3)),
       (Q(2,3),Q(1,3),Q(2,3)))
    labels=list(product(range(6),range(3)))
    P=[[(int(i==j)-Q(1,6))*R[a][b] for j,b in labels] for i,a in labels]
    for u,(i,a) in enumerate(labels):
        for v,(j,b) in enumerate(labels):
            independent=sum(x*y for x,y in zip(P[u],P[v]))
            check(independent + Q(int(a==b),6) == int(i==j and a==b),'noise')
    print('common rotation reconstruction',len(labels)**2,'entries')


def time_kernel():
    # Nonuniform time separations, with rational Ricci contractions.
    ratios=[Q(0),Q(3,7),Q(99,100),Q(17,23),Q(1,2),Q(1,8),Q(1,3)]
    n=len(ratios)
    for x in product((-2,0,1), repeat=n):
        mat=Q(0)
        for i in range(n):
            prod=Q(1)
            for j in range(i,n):
                if j>i:
                    prod*=ratios[j]
                mat+=(1 if j==i else 2)*x[i]*x[j]*prod
        accum=contribution=Q(0)
        for i in reversed(range(n)):
            accum+=x[i]
            contribution+=accum**2*(1-ratios[i]**2)
            accum*=ratios[i]
        check(mat==contribution,'temporal covariance')
    print('nonuniform martingale kernel checks',3**n)


def moments(q, order):
    # cos(theta) U_n(cos(theta)) = (U_{n-1} + U_{n+1})/2.
    x={0:Q(1)}
    values=[]
    for _ in range(order+1):
        values.append(sum(v*(j+1)*q**(j*(j+2)) for j,v in x.items()))
        y={}
        for j,v in x.items():
            for k in (j-1,j+1):
                if k>=0:
                    y[k]=y.get(k,0)+v/2
        x=y
    return values


def poly(order):
    if order==0:
        return [1]
    last,now=[1],[0,2]
    for _ in range(1,order):
        nxt=[0]+[2*k for k in now]
        for j,k in enumerate(last):
            nxt[j]-=k
        last,now=now,nxt
    return now


def mixed_bound(q,n):
    # Exact residual of the least-squares projection of the constant onto
    # the nontrivial characters. Eliminate from highest degree downward.
    moment=moments(q,2*n)
    table=[]
    for i in range(n+1):
        table.append([sum(x*y*moment[s+t] for s,x in enumerate(poly(i)) if x
                          for t,y in enumerate(poly(j)) if y) for j in range(n+1)])
    basic=1-table[0][1]**2/table[1][1]
    for i in range(1,n+1):
        check(1-table[0][i]**2/table[i][i]>=basic,'one spin')
    check(basic==1-4*q**6/(1+3*q**8),'fundamental')
    for j in range(n,0,-1):
        pivot=table[j][j]
        check(pivot>0,'singular Gram')
        for i in range(j):
            coeff=table[i][j]/pivot
            for k in range(j):
                table[i][k]-=coeff*table[j][k]
    return table[0][0]


if __name__=='__main__':
    matrix()
    time_kernel()
    for q in [Q(1,2),Q(7,8),Q(15,16),Q(31,32)]:
        vals=[mixed_bound(q,n) for n in (1,2,4,8)]
        check(all(x>y>0 for x,y in zip(vals,vals[1:])), 'cancellation')
        print('exp(-s/24)',q,'n_max 1 2 4 8 losses',
              ' '.join('%.10g'%float(x) for x in vals))
