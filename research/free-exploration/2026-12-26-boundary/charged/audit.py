"""Rational quaternion checks for the charged and causal commutator identities."""
from fractions import Fraction as Q
from itertools import product


def check(v,t):
    if not v:raise ArithmeticError(t)


def mul(q,r):
    a,b,c,d=q
    e,f,g,h=r
    return (a*e-b*f-c*g-d*h,a*f+b*e+c*h-d*g,
            a*g+c*e+d*f-b*h,a*h+d*e+b*g-c*f)


def scale(x,v):
    return tuple(x*a for a in v)


def add(*seq):
    return tuple(sum(row) for row in zip(*seq))


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def eps(i,j,k):
    if len({i,j,k})<3:return 0
    return 1 if (j-i)%3==1 else -1


axes=range(3)
units=[(0,1,0,0),(0,0,1,0),(0,0,0,1)]


def run(T,f,g,R):
    for a,b in product(axes,repeat=2):
        x=add(scale(-int(a==b),f),*(scale(-eps(a,b,c),T(c,f)) for c in axes))
        check(T(a,T(b,f))==x,'Pauli')
        check(dot(f,T(a,R[b]))==-dot(T(a,f),R[b]),'skew')
    action=lambda v:add(*(T(i,v[i]) for i in axes))
    proj=lambda v:[scale(Q(-1,3),T(i,action(v))) for i in axes]
    V=[scale(k,f) for k in g]
    W=[add(*(scale(eps(a,b,c)*g[a],T(c,f)) for a,c in product(axes,repeat=2))) for b in axes]
    sq=lambda v:sum(dot(x,x) for x in v)
    check(proj(proj(R))==proj(R),'TT')
    check(action(W)==scale(-2,action(V)),'TW')
    check(sq(W)==2*sq(V) and sq(proj(V))*3==sq(V),'lengths')
    check([add(v,scale(-3,p)) for v,p in zip(V,proj(V))]==W,'projection')
    p=dot(action(R),action(R))
    c=sum(eps(a,b,j)*dot(T(j,R[a]),R[b]) for a,b,j in product(axes,repeat=3))
    check(p==sq(R)-c,'cross term')


def riccati():
    # Build a synthetic vacuum exp(Phi) using a polynomial of two group coordinates.
    # X_i derivatives insert unit imaginary quaternions. Delta commutes with them.
    # Recover the magnetic potential from that vacuum and compute D h independently.
    axes=range(6)
    q=(Q(1,2),Q(-1,2),Q(1,2),Q(-1,2))
    v=(Q(1,5),Q(2,5),Q(-2,5),Q(4,5))
    from functools import lru_cache
    @lru_cache(None)
    def L(word):
        a,b=q,v
        for i in word:
            if i<3:a=mul(units[i],a)
            else:b=mul(units[i-3],b)
        return mul(a,b)[0]+2*mul(b,a)[2]
    @lru_cache(None)
    def phi(word):
        return L(word)+sum(L(tuple(x for x,s in zip(word,mask) if s))*
                           L(tuple(x for x,s in zip(word,mask) if not s))
                           for mask in product(range(2),repeat=len(word)))/3
    def D(w):
        return -sum(phi((j,j)+w)+2*phi((j,))*phi((j,)+w) for j in axes)/4
    def potential(w):
        d=Q(0)
        for i in axes:
            d+=phi(w+(i,i))
            for mask in product(range(2),repeat=len(w)):
                u=tuple(x for x,k in zip(w,mask) if k)
                v=tuple(x for x,k in zip(w,mask) if not k)
                d+=phi(u+(i,))*phi(v+(i,))
        return -d/4
    for i in axes:
        check(D((i,))==potential((i,)),'force')
        for j in axes:
            s=sum(phi((k,i))*phi((k,j)) for k in axes)
            check(D((j,i))==potential((j,i))+s/2,'Riccati order')
    print('two noncommuting links, exact force columns 6 Riccati entries 36')


def main():
    T=[lambda i,x:mul(x,units[i]),lambda i,x:scale(-1,mul(units[i],x))]
    for t in T:
        for j in range(25):
            def vector(n):return tuple(Q((11*i+j*n)%17-7,1+j%5) for i in range(4))
            run(t,vector(3),vector(5)[1:],[vector(n) for n in [7,11,13]])
    print('Pauli, projection and commutator checks: left and right actions, 50 rational inputs')
    riccati()


if __name__=='__main__':
    main()
