"""Free-ended long words, via three one-rotor energy tests and the Haar resolvent."""
from fractions import Fraction as Q
from loops import kappa,norm,fisher,check,up,sqrt_up

FIRST=Q('.7462')
SECOND=Q('.6194')
TRACE=Q('1.443')


def dual(name,t,M,cut=20):
    # -Delta - t V + t M - I/4 >= 0, on invariant functions.
    c=t*M-fisher()/4
    p=None
    for j in range(cut+1):
        if name=='coordinate':
            a=j*(j+2)+c
            b2=t*t/4
        elif name=='rotation':
            a=4*j*(j+1)+c
            b2=t*t*Q(j*j,4*j*j-1)
        elif name=='character':
            a=4*j*(j+1)+c-(t if j else 0)
            b2=t*t
        else:raise ValueError(name)
        # The last coordinate is the norm of the entire j>=cut tail.
        if j==cut:a-=t*(2 if name=='character' else 1)
        p=a-(b2/p if j else 0)
        check(p>0,'Jacobi pivot '+name)
        if j in (2,cut):print(name,'index',j,'pivot >=',-up(-p))


def norm2(v):
    return sqrt_up(sum(x*x for x in v),16)


def inverse(v,e,c,a):
    # (c Id - a J)^(-1) times a vector given up to l2 error e.
    # Solve on 0..N; use the exact residual against the infinite system.
    check(c>2*a>0,'inverse')
    diag=[c]
    u=[v[0]]
    for j in range(1,len(v)):
        u.append(v[j]+u[-1]*a/diag[-1])
        diag.append(c-a*a/diag[-1])
    y=[Q(0)]*len(v)
    for j in reversed(range(len(v))):
        y[j]=(u[j]+(a*y[j+1] if j+1<len(v) else 0))/diag[j]
    z=[up(x,16) for x in y]
    err=up((e+abs(a*y[-1]))/(c-2*a)+Q(len(v),10**16),16)
    return z,err


def dot_upper(v,e,w,f):
    return sum(x*y for x,y in zip(v,w))+e*norm2(w)+f*norm2(v)+e*f


def estimate(m,N=28):
    check(m>=8 and N>=3,'cutoff')
    k=kappa(None)
    a=up(2*FIRST**m,16)
    # Products of m rotation averages. Nuclear norm by two HS bounds.
    check(0<TRACE-2*SECOND<SECOND,'singular value budget')
    nn=(2*SECOND**2+(TRACE-2*SECOND)**2)*SECOND**(m-2)
    b=[Q(0),Q(0),sqrt_up(3*nn*SECOND**m,16)]
    for n in range(3,N+1):
        b.append(up((n+1)*norm(n,k,fisher())**m,16))
    tail=up(sqrt_up(k)**m*Q(1,(m-3)*(N+1)**(m-3)),16)
    d=up(3*nn+sum((n+1)*b[n] for n in range(3,N+1))+tail,16)
    r,e=inverse([Q(1)]+[Q(0)]*N,0,Q(1),a)
    y,g=inverse(b,tail,Q(1),a)
    z,h=inverse(y,g,1-d,a)
    terms=[r[0]+e,dot_upper(r,e,y,g),dot_upper(y,g,z,h)]
    U=sum(terms)
    return a,d,terms,sqrt_up(1-1/U,12)


def main():
    dual('coordinate',Q('17.52'),FIRST)
    dual('rotation',Q('14.42'),SECOND)
    dual('character',Q('4.406'),TRACE)
    for m in [8,9,10,12,14,16,18,20,24]:
        a,d,terms,z=estimate(m)
        print('m',m,'a,d <=',up(a),up(d),'U terms <=',*(up(t,10) for t in terms),'HGR <=',up(z))
        check(z<Q(1,4),'loose bound')
    for p in (1,16,256,4096):
        for m in range(8,32):
            z=estimate(m)[-1]
            x=sqrt_up(p*z*z)
            if x<Q(1,4):
                print('p',p,'m',m,'HGR <=',up(x))
                break
        else:raise ArithmeticError('multi')


if __name__=='__main__':
    main()
