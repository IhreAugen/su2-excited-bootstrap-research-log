"""Exact checks of noncommutative prefix frames, cross gradients and seam ambiguity."""
from fractions import Fraction as Q
from random import Random
from itertools import product

rng=Random(128041)


def check(q,label):
    if not q:raise ArithmeticError(label)


I=(1,0,0,0)
E=[(0,1,0,0),(0,0,1,0),(0,0,0,1)]


def mul(x,y):
    a,b,c,d=x
    e,f,g,h=y
    return (a*e-b*f-c*g-d*h,a*f+b*e+c*h-d*g,
            a*g+c*e+d*f-b*h,a*h+d*e+b*g-c*f)


def bar(x):return (x[0],-x[1],-x[2],-x[3])
def add(x,y):return tuple(a+b for a,b in zip(x,y))
def scale(x,h):return tuple(a*h for a in x)
def dot(x,y):return sum(a*b for a,b in zip(x,y))


def unit():
    v=[rng.randint(-4,4) for _ in E]
    n=sum(z*z for z in v)
    x=tuple([Q(1-n,1+n)]+[Q(2*z,1+n) for z in v])
    check(dot(x,x)==1,'unit')
    return x


def path(q):
    z=I
    for x in q:z=mul(z,x)
    return z


def derivative(q,j,a):
    return path([*q[:j],mul(a,q[j]),*q[j+1:]])


def check_words():
    for n in (1,2,3,4,6,9,15,18):
        q=[unit() for _ in range(n)]
        data=[]
        for j in range(n):
            xs=[mul(derivative(q,j,a),bar(path(q)))[1:] for a in E]
            data.append(xs)
        for i,t in enumerate(E):
            for j in range(n):
                # Evaluate the one-form from the commutator of the full product
                # on the independent prefix coordinates. Then isolate one prefix.
                short=q[:j+1]
                y=(0,0,0,0)
                for l in range(j+1):
                    for a,weight in zip(E,data[l]):
                        y=add(y,scale(derivative(short,l,a),weight[i]))
                check(y==scale(mul(t,path(short)),j+1),'prefix tensor')
            for target in range(1,n+1):
                # Polynomial in the bracket degree with zero constant.
                coeff=[Q(0),1/Q(target)]
                for k in range(1,n+1):
                    if k==target:continue
                    coeff=[(a-k*b)/(target-k) for a,b in zip([Q(0)]+coeff,coeff+[Q(0)])]
                for j in range(1,n+1):
                    check(sum(c*j**k for k,c in enumerate(coeff))==(j==target),'Vandermonde')
        print('word',n,'all coordinate contractions, prefix powers and interpolation exact')


def pair(x,y,u):
    # Single shared hidden edge, with independent surrounding matrices.
    return mul(mul(x,u),y)


def corner():
    for reverse_a,reverse_b in product([False,True],repeat=2):
        for k in range(8):
            a,b,c,d,u,x,y=(unit() for i in range(7))
            def one(s):return pair(a,b,bar(s) if reverse_a else s)
            def two(s):return pair(c,d,bar(s) if reverse_b else s)
            A,C=one(u),two(u)
            # Extra summands x, y have mutually disjoint hidden supports.
            M=[one(mul(t,u)) for t in E]
            N=[two(mul(t,u)) for t in E]
            K=[[sum(m[i]*n[j] for m,n in zip(M,N)) for j in range(4)]
               for i in range(4)]
            for z,w,mat in [(A,x,K),(C,y,list(zip(*K)))]:
                S=add(z,w)
                for i,j in product(range(4),repeat=2):
                    check(dot(mat[i],mat[j])==(i==j)-z[i]*z[j],'tensor product')
                v=[S[i]-sum(dot(mat[i],mat[j])*S[j] for j in range(4))
                   for i in range(4)]
                check(dot(S,S)>0 and scale(v,2/dot(S,S))==z,'recover individual staple')
    print('32 triples, both positions and all four signs on the common edge exact')


def cross(a,b):
    return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])


def seams():
    for i in range(20):
        a,b,g=unit(),unit(),unit()
        conj=lambda h:mul(g,mul(h,bar(g)))
        x,y=conj(a),conj(b)
        check(cross(a[1:],b[1:])!=(0,0,0),'two directions')
        check(cross(x[1:],y[1:])==conj((0,)+cross(a[1:],b[1:]))[1:],'SO3')
        # Recover neighboring group matrices via their observed transports.
        h=unit()
        k=mul(g,mul(a,bar(h)))
        for sign in [1,-1]:
            check(mul(bar(k),mul(scale(g,sign),a))==scale(h,sign),'same sign')
    print('20 seam frames, two signs and orientation of the third axis exact')


if __name__=='__main__':
    check_words()
    corner()
    seams()
