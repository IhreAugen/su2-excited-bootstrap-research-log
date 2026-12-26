"""Majorize the integrated rooted cumulants by positive polynomials."""
from collections import Counter
from functools import cache
from math import factorial, comb
from fractions import Fraction as Q
from link import traces,NODES,require


@cache
def spectrum(m, nodes=NODES):
    # A pole is (number of children crossing the gap, twice exponent).
    # Interior refers to the parent length constraint.
    coeff=Counter()
    for word,gaps,nums in traces(m,nodes):
        for parent in range(m):
            for degrees,z in nums.items():
                outside=[]
                inside=[]
                for g,j in zip(gaps,degrees):
                    dest=inside if parent in g else outside
                    q=len(g)-(parent in g)
                    dest.extend((q,l) for l in nodes[len(g)][:j+1])
                key=tuple(sorted(inside)),tuple(sorted(outside)),sum(degrees)
                coeff[key]+=abs(z)*factorial(m-1)
    return coeff


def expansion(m,s,nodes=NODES,exact=True):
    """Each term can be bounded by A[d] u^d/d! for any available d."""
    pole=lambda x:s*x[0]-x[1]*Q(1,2) if exact else s*x[0]-.5*x[1]
    @cache
    def outside(rates):
        v=Q(1) if exact else 1.
        for x in rates:
            require(pole(x)>0,'exterior positive rate')
            v/=pole(x)
        return v
    for (inside,out,n),z in spectrum(m,nodes).items():
        rates=sorted(inside,key=pole)
        k=max(2,sum(pole(x)==0 for x in rates))
        require(len(rates)>=k and pole(rates[0])>=0,'interior poles')
        factor=outside(out)*z/(2**(m+n))
        yield {d:factor*outside(tuple(rates[d+1:])) for d in range(k-1,len(rates))}


def budget(B,s,x,exact=True,mode=0,nodes=NODES):
    by_order={}
    terms=Counter()
    for q in (1,2,3):
        row=Counter()
        for available in expansion(q+1,s,nodes,exact):
            if mode==0:
                d=min(available)
            else:
                d=min(available,key=lambda k:available[k]/B**k/(mode if k==1 else 1))
            row[d]+=available[d]*comb(3,q)*x**q
        by_order[q]=row
        terms.update(row)
    return by_order, {d:v/B**d for d,v in terms.items()}


if __name__=='__main__':
    for q in (1,2,3):
        print('terms',q,len(spectrum(q+1)))
    for j in (5,7,8,9,10,11,12,13,14,15,16,18,20,22,25,28,30,35,40):
        B=j/100
        a,b=budget(B,3-3*B,.25,False)
        print(j,' '.join(f'{v:.5f}' for v in b.values()),'--',
              *(f'{float(r[1])/B:.6f}' for r in a.values()),flush=True)
