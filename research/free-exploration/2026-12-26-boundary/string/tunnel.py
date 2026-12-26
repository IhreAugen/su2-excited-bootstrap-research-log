"""Check the leading off-diagonal matrix element by an uncollapsed ribbon."""
from math import comb
from fractions import Fraction as Q
from rows import check
from harmonics import key,multiply,energy,spins,add


def ribbon(L):
    old=tuple(range(1,L+1))
    new=tuple(range(L+1,2*L+1))
    side=tuple(range(2*L+1,3*L+1))
    faces=[(old[j],side[(j+1)%L],-new[j],-side[j]) for j in range(L)]
    full=(1<<L)-1
    ground=energy(key(old))
    state={0:{key(old):Q(1)}}
    for mask in range(1,full+1):
        rhs={}
        left=set(new)|{abs(x) for j,w in enumerate(faces) if not mask>>j&1 for x in w}
        for j,w in enumerate(faces):
            if mask>>j&1:
                for a,x in state[mask^(1<<j)].items():
                    for p,y in multiply(a,w).items():
                        if all(e in left and c<=1 for e,c in spins(p)):
                            add(rhs,{p:x*y})
        check(len(rhs)==1,('routing',mask,rhs))
        if mask==full:
            return rhs[key(new)]
        check(min(energy(p) for p in rhs)>ground,'nonpositive denominator')
        state[mask]={p:x/(energy(p)-ground) for p,x in rhs.items()}


def count(L):
    full=(1<<L)-1
    amplitudes=[Q(1)]
    for mask in range(1,full+1):
        v=sum(amplitudes[mask^(1<<i)] for i in range(L) if mask>>i&1)
        if mask==full:
            return v/4**L
        shifted=((mask<<1)&full)|(mask>>(L-1))
        amplitudes.append(v*Q(4,3*(mask^shifted).bit_count()))


def exact(L):
    return Q(comb(2*L-2,L-1),4**L)*Q(2,3)**(L-1)


if __name__=='__main__':
    for n in range(4,17):
        a=count(n)
        check(a==exact(n),n)
        if n<=10:
            check(a==ribbon(n),n)
        print(n,a,'zero mode per length',float(-4*a/n),'harmonic check',n<=10)
