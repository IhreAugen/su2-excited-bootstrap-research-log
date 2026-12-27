"""Rational outward bounds for electric tails, entropy and tube tests."""
from fractions import Fraction as Q
from math import factorial
from itertools import product


def check(ok, message):
    if not ok:
        raise ArithmeticError(message)


def log_interval(x):
    # Evaluate log using binary scaling, then |(u-1)/(u+1)| <= 1/3.
    if x < 1:
        lo,hi=log_interval(1/x)
        return -hi,-lo
    def piece(t):
        z=(t-1)/(t+1)
        value=2*sum(z**(2*k+1)/(2*k+1) for k in range(20))
        return value,value+2*z**41/(41*(1-z*z))
    n=0
    while x>2:
        n+=1
        x/=2
    a,b=piece(Q(2))
    c,d=piece(x)
    return a*n+c,b*n+d


def trigh(x,k):
    check(0<=x<=1 and k in (0,1),'positive series')
    return sum(x**(k+2*n)/factorial(k+2*n) for n in range(10))+2*x**(20+k)/factorial(20+k)


def verify_cost():
    p,q,r=map(Q,('.08185266','.12444','.30931'))
    check(2*(r+2*q-3*p)<Q('.62527'),'finite magnetic')
    check(2*(r-p)+Q(18,100000)<Q('.4551'),'large magnetic')
    check(2*r/3-p+Q(6,100000)<Q('.12442'),'large electric')
    check(3*(Q('.17557')-p)<Q('.28116'),'finite single')
    for i,v in enumerate(('.15976','.21266','.30737'),1):
        check(3*(Q(v)-p)/i<Q('.23373'),'finite any')


def estimate(name,alpha,c,w,k,v,z,d,s,want):
    alpha,c,w,v,z,d,s,want=map(Q,(alpha,c,w,v,z,d,s,want))
    if v<1:
        inc=2 if k==1 else 1
        check(inc*(trigh(k*s,0)-1) < 1-v,'slope')
        if k==2:
            w=(1+w)/2
    cost=4*w/k*(trigh(k*s,1)/k-s)
    lower=2*((v*(alpha*d-c)-z)*s-cost)/(v*alpha)
    check(lower>want,name)
    print(name,'rate floor * 10^8',int(10**8*lower),'used',want)
    return want


def count(b,tube):
    if tube:
        return (1+b)*log_interval(1+b)[1]-b*log_interval(b/4)[0]
    return -(1-b)*log_interval(1-b)[0]-b*log_interval(b/4)[0]


if __name__=='__main__':
    verify_cost()
    a=Q(57,160)
    estimate('arbitrary',a,'.23373',1,4,1,'.01',1,'.115','.0496')
    estimate('two-lane','.25','.12442',1,2,1,'.0001','1/2','.01','.000027')
    for name,m,alpha,c,w,v,z,s,d,bend,epsilon in (
        ('short',1,'.45','.28116','.62527','.896','.01','.32','.156','.025','.0038'),
        ('short-large',1,'.25','.12442','.4551','.896','.01','.32','.2036','.035','.0021'),
        ('turns',2,a,'.23373','.62527','.94','.0102','.17','.0745','.01','.0038'),
        ('turns-large',2,'.25','.12442','.4551','.934','.01025','.18','.1162','.016','.0099')):
        t=estimate(name,alpha,c,w,m,v,z,1,s,d)
        b=Q(bend)
        if m==2:
            check(Q('.01')/(1-b)<=Q(z),'turn pruning energy')
            t*=1-b
        u=count(b,m==1)
        print('entropy ceiling * 10^8',-int((-u*10**8).__floor__()),'excess >=',epsilon)
        check(t-u>Q(epsilon),'entropy')
    # Exhaust the possible changes on an individual face.
    for k in range(1,5):
        changes=sorted({sum(bits) for bits in product((-1,1),repeat=k)})
        check(all(abs(x)<=k and (x-k)%2==0 for x in changes),'degree bandwidth')
        print('touched edges',k,'parity jumps',*changes)
