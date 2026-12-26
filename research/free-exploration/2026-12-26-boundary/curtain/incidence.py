"""Exact finite checks for merging contacts and for optional bridge resummation.

The original cumulant is evaluated by permutations of faces.
The expansion uses set partitions on separate contact labels, even when
two labels belong to the same face. A third pass groups optional edges.
No coefficients or functions are imported from the analytical budgets.
"""
from functools import cache
from itertools import permutations,product


@cache
def partitions(mask):
    if not mask:
        return ((),)
    first=mask&-mask
    rest=mask-first
    out=[]
    s=rest
    while True:
        out.extend(((first+s,)+p) for p in partitions(rest-s))
        if not s:
            return tuple(out)
        s=(s-1)&rest


def law(q,r):
    # A finite integer linear functional on square-free monomials.
    mu=[1]+[((i+11*q)**2+7*q*i+2*i*i*i+31)%23-11 for i in range(1,1<<r)]
    # Recursion at the first contact, splitting off a proper block.
    cumul=[0]
    for mask in range(1,1<<r):
        bit=mask&-mask
        s=mask-bit
        t=mu[mask]
        while s:
            t-=mu[s]*cumul[mask-s]
            s=(s-1)&(mask-bit)
        cumul.append(t)
    return mu,cumul


def direct(n,objects):
    def moment(faces):
        res=1
        for indices,mu,_ in objects:
            contacts=sum(1<<a for a,j in enumerate(indices) if faces>>j&1)
            res*=mu[contacts]
        return res

    # Sort each block internally. The block containing face 0 comes
    # first, so a partition into k blocks occurs exactly (k-1)! times.
    total=0
    for rest in permutations(range(1,n)):
        word=(0,)+rest
        for cuts in range(1<<(n-1)):
            block=1
            val=1
            for i,j in enumerate(rest):
                if cuts>>i&1:
                    val*=-moment(block)
                    block=1<<j
                elif word[i]<j:
                    block|=1<<j
                else:
                    val=0
                    break
            total+=val*moment(block)
    return total


def expand(n,high,pairs):
    def join(roots,i,j):
        x,y=roots[i],roots[j]
        return tuple(x if u==y else u for u in roots)

    N=1<<len(pairs)
    def selected(roots,mask,grouped):
        p=1
        for k,((i,j),mu,_) in enumerate(pairs):
            cut=mu[1]*mu[2]
            chosen=(mask>>k)&1
            if grouped and roots[i]==roots[j]:
                if chosen:
                    return 0
                p*=mu[3]
            elif chosen:
                p*=mu[3]-cut
                roots=join(roots,i,j)
            else:
                p*=cut
        return p if len(set(roots))==1 else 0

    @cache
    def compare(roots):
        s=sum(selected(roots,k,False) for k in range(N))
        t=sum(selected(roots,k,True) for k in range(N))
        if s!=t:
            raise ArithmeticError('optional bridge')
        return s

    total=0
    for pi in product(*(partitions((1<<len(t))-1) for t,_,_ in high)):
        roots=tuple(range(n))
        value=1
        for parts,(sites,_,kappa) in zip(pi,high):
            for mask in parts:
                value*=kappa[mask]
                a=sites[(mask&-mask).bit_length()-1]
                for j,b in enumerate(sites):
                    if mask>>j&1:
                        roots=join(roots,a,b)
        total+=value*compare(roots)
    return total,compare.cache_info().misses


def trial(n,hs,es,salt):
    make=lambda j,sites:(sites,*law(j+salt,len(sites)))
    high=[make(i,s) for i,s in enumerate(hs)]
    low=[make(i+len(hs),t) for i,t in enumerate(es)]
    expected=direct(n,high+low)
    value,cases=expand(n,high,low)
    if value!=expected:
        raise ArithmeticError((n,hs,es,value,expected))
    return cases,int(value!=0)


def main():
    count=merged=nonzero=0
    def run(n,high,pairs,salt):
        nonlocal count,merged,nonzero
        m,k=trial(n,high,pairs,salt)
        count+=1
        merged+=m
        nonzero+=k
    for i,a in enumerate(product(range(3),repeat=3)):
        for j,b in enumerate(product(range(3),repeat=2)):
            run(3,[a],[(0,1),(1,2),(2,0),b],i+j+1)
    for n in (2,3,4,5):
        for j in range(10):
            h=[tuple(range(n))+(0,),((j+2)%n,0,1)]
            e=[(i,(i+1)%n) for i in range(n)]+[(0,1),(1,1)]
            run(n,h,e,37+j)
    if nonzero==0:
        raise ArithmeticError('empty test')
    print('incidence patterns',count,'nonzero',nonzero,'optional forest comparisons',merged)


if __name__=='__main__':
    main()
