"""One real trial for the tree pressure. Rational residuals in the untruncated space."""
from fractions import Fraction as Q
from pathlib import Path
from math import isqrt
import json
import sys
from rotor import basis, metric, action


def need(ok, issue):
    if not ok:
        raise ArithmeticError(issue)


def sqrt_ceiling(x):
    n=10**24
    need(x>=0,x)
    return Q(1+isqrt(x*n*n//1),n)


def dot(x,y):
    return sum(a*y[k]*metric(k) for k,a in x.items() if k in y)


def plus(x,y,c=1):
    for k,a in y.items():
        x[k]=x.get(k,0)+a*c
    return x


def space(n, vector, w, scale):
    keys=list(basis(n,vector))
    mat=dict(zip(keys,action(keys,vector,w)))

    def evaluate(raw,E):
        need(len(raw)==len(keys) and all(type(i) is int for i in raw),'components')
        v={key:Q(value,scale) for key,value in zip(keys,raw) if value}
        r={}
        for key,a in v.items():
            plus(r,mat[key],a)
        plus(r,v,-E)
        return v,sqrt_ceiling(dot(r,r))
    return evaluate


def check(file):
    data=json.loads(Path(file).read_text())
    n=data['n']
    scale=10**data['digits']
    b=Q(data['rate'])
    m=Q(13,20)
    a=Q(3,4)
    M=Q(6,5)
    need(m<=b<=a,b)
    E=Q(data['energy'])
    scalar=space(n,False,3*b,scale)
    f,eps=scalar(data['ground'],E)
    s=dot(f,f)
    need(s>0,s)
    eps*=sqrt_ceiling(1/s)
    # Threshold for the second even eigenvalue, in absolute units.
    cut=M-Q(1,3)
    need(E+eps<cut,E)
    err_f=abs(s-1)+2*eps/(cut-E)
    need(err_f<1,err_f)
    print('cut and frequency',n,3*b)
    print('energy',E,'residual <',ceil_decimal(eps,14),'vector error <',ceil_decimal(err_f,14))
    vector=space(n,True,3*b,scale)
    init=f.copy()  # maps f to x_i f, i=1,...,4
    err=Q()
    weights=[]
    for lam,raw in data['vectors']:
        p=Q(lam)
        need(p>=m,p)
        v,d=vector(raw,E+p)
        err+=d+eps*sqrt_ceiling(dot(v,v))
        plus(init,v,-1)
        weights.append((p,dot(f,v)))
    # X Omega - sum v_i and integrated evolution residual.
    c0=3*err_f+2*sqrt_ceiling(dot(init,init))
    c1=2*err
    print('modes',len(weights),'response envelope constant / linear',
          ceil_decimal(c0,14),ceil_decimal(c1,14))
    residual2=Q()
    # Round each integrated term upward separately.
    unit=10**30
    for p,x in weights+[(b,-1)]:
        for q,y in weights+[(b,-1)]:
            h=x*y/(p+q+2*m)
            residual2-=Q((-unit*h)//1,unit)
    delta=sqrt_ceiling(residual2)+sqrt_ceiling(
        c0*c0/(4*m)+2*c0*c1/(4*m)**2+2*c1*c1/(4*m)**3)
    print('dual residual norm <=',ceil_decimal(delta,12))
    lower=-E-eps-3/(16*b)
    print('pressure lower',floor_decimal(lower,12))
    for T in (Q(10212257,11179350)/3,zero_frequency(m,M,a)):
        need(T<Q(1,3),T)
        upper=-E+eps-3/(16*b)+delta**2/(2*(Q(1,3)-T))
        print('susceptibility bound',T,'pressure upper',ceil_decimal(upper,12))
    return lower,upper


def zero_frequency(m,M,a):
    return 2*((1/(8*m)+Q(3,4)/(2*m+M))/(4*m)-1/(2*m+2*a)**2
              +(1/(4*m)-1/(3*m+a))/M)


def floor_decimal(x,n):
    i=(x*10**n)//1
    return f'{i//10**n}.{i%10**n:0{n}d}'


def ceil_decimal(x,n):
    i=-((-x*10**n)//1)
    return f'{i//10**n}.{i%10**n:0{n}d}'


if __name__=='__main__':
    check(sys.argv[1] if len(sys.argv)>1 else Path(__file__).with_name('single.json'))
