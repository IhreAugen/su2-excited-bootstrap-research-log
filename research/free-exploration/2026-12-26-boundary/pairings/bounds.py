"""Rational time and size weights in the interval tree estimate."""
from collections import Counter
from math import comb
from fractions import Fraction as Q
from intervals import NODES, expansion, spectrum, require


def one(s):
    return Q(1,4)/(s-Q(3,2))+Q(3,4)/(s+Q(1,2))-1/s


def columns(s,x):
    ans={1:Counter({1:3*x*one(s)})}
    for q in (2,3):
        row=Counter()
        for alternatives in expansion(q+1,s,NODES,True):
            d=min(alternatives)
            require(1<=d<=q,'retained powers')
            row[d]+=comb(3,q)*x**q*alternatives[d]
        ans[q]=row
    return ans


def certificate(B,a,x):
    s=3-3*B-a
    require(s>Q(3,2) and s>B,'integrability')
    ans=columns(s,x)
    bound=sum(ans.values(),Counter())
    print('B',B,'time',a,'node weight',x,'s',s,'root upper',x/(s-B))
    for q,row in ans.items():
        print('children',q,'polynomial coefficients in u^j/j!',*(row[d] for d in (1,2,3)))
    ratios=[]
    for d in (1,2,3):
        r=bound[d]/B**d
        ratios.append(r)
        scale=10**9
        print('degree',d,'ratio',r,'ceiling in 1e-9',-(-scale*r.numerator//r.denominator))
    require(max(ratios)<1,'positive comparison')
    print()


if __name__=='__main__':
    print('signs removed after link cumulant formation')
    for q in (1,2,3):
        print('children',q,'distinct integrated pole lists',len(spectrum(q+1)))
    certificate(Q(3,20),Q(1,5),Q(7,25))
    certificate(Q(3,20),Q(1,4),Q(1,4))
    certificate(Q(17,100),Q(0),Q(2,5))
    # Earlier termwise estimate, with the same two-pole rule even at q=1.
    b=Q(1,5)
    s=3-3*b
    x=Q(1,4)
    alt=columns(s,x)
    alt[1]=Counter()
    for row in expansion(2,s):
        d=min(row)
        alt[1][d]+=3*x*row[d]
    loss=sum(alt.values(),Counter())[1]/b
    print('failed coarse first-column ratio at B=1/5 time=0 x=1/4',loss)
    require(loss>1,'retain failed comparison')
