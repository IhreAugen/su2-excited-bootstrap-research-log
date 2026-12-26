"""Direct quaternion and Fourier checks independent of the derivative formulas."""
from fractions import Fraction as Q
from math import sin,cos,pi,prod
from itertools import product,combinations
import sys


def require(v,t):
    if not v:raise ArithmeticError(t)


E=[tuple(int(i==j) for i in range(4)) for j in range(4)]
U=E[1:]


def mul(x,y):
    a,b,c,d=x
    e,f,g,h=y
    return a*e-b*f-c*g-d*h,a*f+b*e+c*h-d*g,a*g+c*e+d*f-b*h,a*h+d*e+b*g-c*f


def conj(x):
    a,b,c,d=x
    return a,-b,-c,-d


def minus(x):
    return tuple(-a for a in x)


def unit(y):
    d=1+sum(i*i for i in y)
    return tuple(Q(i,d) for i in [2-d]+[2*t for t in y])


def word(q):
    a,b,c,d=q
    return mul(mul(a,b),conj(mul(d,c)))[0]


def insert(q,k,v):
    t=list(q)
    t[k]=mul(v,q[k])
    return t


def test(q):
    w=word(q)
    for e in range(4):
        g=[word(insert(q,e,x)) for x in U]
        h=[[word(insert(insert(q,e,x),e,y)) for y in U] for x in U]
        # E_x E_y uses y*x*q. Verify the scalar contracted bracket in SCORE.
        tr=sum(h[i][j]*h[j][i] for i,j in product(range(3),repeat=2))
        br=Q()
        for i,j in product(range(3),repeat=2):
            # [E_j,E_i] y_j with y_j=E_j f.
            first=word(insert(insert(insert(q,e,U[j]),e,U[i]),e,U[j]))
            second=word(insert(insert(insert(q,e,U[i]),e,U[j]),e,U[j]))
            br+=g[i]*(first-second)
        require(br==4*(1-w*w) and tr+br==3*w*w+2*(1-w*w),'frame cost')
    for i,j in combinations(range(4),2):
        tot=Q()
        grad=Q()
        for a,b in product(U,repeat=2):
            y=insert(insert(q,i,a),j,b)
            tot+=word(y)**2
            for k in range(4):
                for c in U:
                    if k in (i,j):
                        # Ambient tangent basis parallel to first order along exp(t c) q_k.
                        d=a if k==i else b
                        z=insert(q,j if k==i else i,b if k==i else a)
                        z[k]=minus(q[k]) if c==d else (0,)*4
                    else:
                        z=insert(y,k,c)
                    grad+=word(z)**2
        require(tot==2+w*w and grad==20-8*w*w,'mixed two-form')
    a,b,c,d=q
    # Neighboring face with opposite orientation along the shared link a.
    x,y,z=map(conj,(d,b,c))
    u=lambda t:word([t,b,c,d])
    v=lambda t:word([t,x,y,z])
    cut=sum(u(mul(k,a))*v(mul(k,a)) for k in U)+u(a)*v(a)
    glued=mul(mul(b,conj(mul(d,c))),mul(mul(z,y),conj(x)))[0]
    require(cut==glued,'glued rectangle')


def geometry(L):
    axes=range(3)
    def move(x,d):
        return tuple((a+(i==d))%L for i,a in enumerate(x))
    faces={}
    for x in product(range(L),repeat=3):
        for a,b in combinations(axes,2):
            faces[x,a,b]={(x,a),(x,b),(move(x,a),b),(move(x,b),a)}
    inc={}
    for f,p in faces.items():
        for v in p:inc.setdefault(v,set()).add(f)
    p=faces[(0,0,0),0,1]
    xplane={v for v in inc if v[0][2]==0 and v[1]!=2}
    for A,base in [(p,7),(xplane,10)]:
        require(all(sum(len(faces[w]&A) for w in inc[v])==base for v in A),'score C')
    for A,c in [(p,2),(xplane,2),(set(inc),4)]:
        for j in A:
            block=set.union(*(faces[w] for w in inc[j] if faces[w]<=A))-{j}
            for i in block:
                require(len(inc[i]&inc[j])==1,'pair')
                require(sum(len(faces[w]&block)-1 for w in inc[i])<=c,'offdiag')
    print('torus incidence checked',L,len(faces))


def reflection():
    # Diagnostic only, compare actual finite geometric sums to the bound.
    count=0
    for L in range(6,35):
        for i in range(1,L):
            t=2*pi*i/L
            c=cos(t)
            bound=0 if c<=0 else c if c*c<=.5 else .5/abs(sin(t))
            for x in range(101):
                u=x/100
                value=sum(u**(j-1)*cos(t*j) for j in range(1,L))
                require(value<=bound+1.e-10,'geometric series')
                count+=1
    print('Fourier diagnostic',count)


def kernel():
    # Discrete OU inverses sum-of-squares identity and finite examples.
    # Rational sampling for t, exp(-t) represented by rational constants.
    for n in [2,3,7,15]:
        for r in [Q(1,9),Q(9,10),Q(51,52)]:
            for i,j in product(range(n),repeat=2):
                z=(1 if i in (0,n-1) else 1+r*r)*r**abs(i-j)
                z-=sum(r**(1+abs(t-j)) for t in [i+1,i-1] if 0<=t<n)
                require(z==(1-r*r)*(i==j),'precision')
    print('exact discrete kernel inverse checks 12')


def main():
    seq=[[unit(((2*i+4*j)%11-5,(i*i+j)%5-2,i-3*j)) for j in range(4)] for i in range(22)]
    seq+=[[E[0]]*4,[E[0],E[1],E[0],E[0]]]
    for q in seq:test(q)
    print('rational quaternion inputs',len(seq),'mixed blocks',6*len(seq))
    for L in [6,7,8,9,10]:geometry(L)
    kernel()
    reflection()


if __name__=='__main__':
    main()
