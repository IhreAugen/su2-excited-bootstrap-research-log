"""Finite checks of the two half-factors, split patterns and cubic Hessian."""
from itertools import product,combinations


def check(test, label):
    if not test:
        raise ValueError(label)


def times(a,b):
    w,x,y,z=a
    p,q,r,s=b
    return (w*p+x*r,w*q+x*s,y*p+z*r,y*q+z*s)


def trace(ds,ks):
    out=(1,0,0,1)
    for d,k in zip(ds,ks):
        out=times(out,times(d,k))
    return out[0]+out[3]


def axis():
    ds=[(1,0,0,3),(4,0,0,1)]
    ks=[(1,1,1,4),(5,2,2,1)]
    bad=0
    example=None
    for n in (3,4,5,6,7):
        total=0
        for d in product(ds,repeat=n):
            for k in product(ks,repeat=n):
                a=b=1
                z=trace(d,k)
                for i in range(n):
                    a*=trace((d[i],)*n,(k[i],)*n)
                    b*=trace((d[(i+1)%n],)*n,(k[i],)*n)
                check(z**(2*n)<=a*b,'two-sided bound')
                total+=1
                if z**n>a:
                    bad+=1
                    if not example:
                        example=n,list(map(ds.index,d)),list(map(ks.index,k)),z,z**n,a,b
        print('axial length',n,'checked',total)
    print('failed one-sided comparisons',bad,'first',example)
    check(bad>0,'negative control')


def patterns():
    for n in (4,6,8,10):
        comparisons=0
        for w in product((0,1),repeat=n):
            if min(w)==max(w):
                continue
            longest,position=0,None
            for i in range(n):
                length=1
                while w[(i-length)%n]==w[i]:
                    length+=1
                if length>longest:
                    longest,position=length,i+1
            i=position
            prev=[w[(i-j-1)%n] for j in range(n//2)]
            after=[w[(i+j)%n] for j in range(n//2)]
            left=prev[::-1]+prev
            right=after[::-1]+after
            check(sum(left)+sum(right)==2*sum(w),'multiplicity')
            a=min(longest,n//2)
            check(len(set(left[n//2-a:n//2+a]))==1 and 2*a>longest,'longer segment')
            comparisons+=1
        print('slab length',n,'nonconstant patterns',comparisons)


def corners():
    # Carry along a symbolic label of the original basepoint.
    torus=list(product(range(3),repeat=3))
    for start in torus:
        for eps in product((0,1),repeat=3):
            fields={(p,k):(p,k) for p in torus for k in range(3)}
            for j in range(3):
                new={}
                for p,k in fields:
                    q=list(p)
                    q[j]=(start[j]+(eps[j] if k==j else 0))%3
                    new[p,k]=fields[tuple(q),k]
                fields=new
            for (p,k),(q,s) in fields.items():
                check(k==s and all(q[j]==(start[j]+(eps[j] if j==k else 0))%3
                                   for j in range(3)),'corner formula')
    for c in product(range(3),repeat=3):
        for i,j in combinations(range(3),2):
            a=list(c)
            b=list(c)
            a[i]=a[j]
            b[j]=b[i]
            check(all(a.count(k)+b.count(k)==2*c.count(k) for k in range(3)),'absorption')
    print('corner choices',len(torus)*8,'pair averages',3**3*3)


if __name__=='__main__':
    axis()
    patterns()
    corners()
