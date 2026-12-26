"""Pure Python rational certification of the two-triangle lower witness.

No SciPy dependency, trial energies or vectors are not trusted. On a
nonzero residual all exterior powers of all three dot products are kept.
"""
import json
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import comb, isqrt
from pathlib import Path
import sys


def check(ok,where):
    if not ok:
        raise ArithmeticError(where)


def sqrt_upper(a):
    k=10**25
    n=isqrt((a.numerator*k*k)//a.denominator)
    y=Q(n+1,k)
    check((y-Q(1,k))**2<=a<=y*y,'root')
    return y


def mult(n,k):
    if k>n or (n-k)%2:
        return 0
    j=(n-k)//2
    return comb(n,j)-(comb(n,j-1) if j else 0)


@cache
def moment(a,b,c):
    if (a-b)%2 or (b-c)%2:
        return Q()
    return sum((Q(mult(a,k)*mult(b,k)*mult(c,k),k+1)
                for k in range(a%2,min(a,b,c)+1,2)),Q())/2**(a+b+c)


def add(poly,key,value):
    if value:
        poly[key] = poly.get(key,0)+value


def decode(v,n,scalar):
    # Dot products indexed by the missing leg (reverse of the file order).
    out={}
    keys=((i,m-a-b,b,a) for m in range(n+1) for a in range(m+1)
          for b in range(m-a+1) for i in ([-1] if scalar else range(3)))
    for k,a in zip(keys,v,strict=True):
        check(type(a) is int,'integer grid')
        add(out,k,a)
    return out


def shifted(p,z,unit):
    # Coefficients of 4*unit*(H-z/unit) p by the dot-product chain rule.
    out={}
    for (i,*x),a in p.items():
        y=a*unit
        diag = -4*z*a+(3*y if i!=-1 else 0)
        for b,m in enumerate(x):
            j=list(x)
            j[b]+=1
            add(out,(i,*j),-4*y)
            if m==0:
                continue
            diag += (6*m+2*m*(m-1))*y
            j[b]-=2
            if i not in (-1,b):
                diag += 2*m*y
                add(out,(3-i-b,*j),-2*m*y)
            if m>=2:
                j[b]-=1
                add(out,(i,*j),-2*m*(m-1)*y)
                j[b]+=1
            for c in range(b):
                if x[c]:
                    diag += 2*m*x[c]*y
                    k=list(j)
                    k[c]-=1
                    k[3-b-c]+=1
                    add(out,(i,*k),-2*m*x[c]*y)
        add(out,(i,*x),diag)
    return {k:v for k,v in out.items() if v}


def inner(p,q):
    # Contract the vector index before Haar integration.
    w={}
    for (i,a,b,c),x in p.items():
        for (j,d,e,f),y in q.items():
            u,v,t=a+d,b+e,c+f
            if i!=j:
                check(min(i,j)>=0,'mismatched rank')
                h=3-i-j
                u+=(h==0)
                v+=(h==1)
                t+=(h==2)
            if (u-v)%2==0 and (v-t)%2==0:
                add(w,(u,v,t),x*y)
    return sum((a*moment(*k) for k,a in w.items()),Q())


def gram(name,coeff,n,base,z,unit,scale):
    sign=[1,1,1] if name=='S' else [1,-1,0]
    f={(i,*x):a*s for (_, *x),a in base.items() for i,s in enumerate(sign) if s}
    vectors=[decode(v,n,False) for v in coeff]
    h=[shifted(p,z,unit) for p in vectors]
    norm=inner(f,f)/scale
    b=[inner(f,x)/scale for x in vectors]
    def sym(X,Y,t):
        return [[inner(x,y)/scale/t for y in Y] for x in X]
    G=sym(vectors,vectors,1)
    K=sym(vectors,h,4*unit)
    L=sym(h,h,16*unit**2)
    k=[inner(f,x)/scale/(4*unit) for x in h]
    check(K==list(map(list,zip(*K))),'kinetic adjoint')
    return norm,b,k,G,K,L,sum(s*s for s in sign)


def solve(a,b):
    # Positive definite Galerkin pivots also check linear independence.
    n=len(b)
    m=[row+[z] for row,z in zip(a,b,strict=True)]
    for i in range(n):
        check(m[i][i]>0,'Galerkin pivot')
        for j in range(i+1,n):
            c=m[j][i]/m[i][i]
            for k in range(i,n+1):
                m[j][k]-=c*m[i][k]
    v=[Q()]*n
    for i in reversed(range(n)):
        v[i]=(m[i][-1]-sum(m[i][j]*v[j] for j in range(i+1,n)))/m[i][i]
    return [Q(round(t*10**18),10**18) for t in v]


def integrals(x,y,delta,error):
    u,b,a,g,h,m,k=x
    U,B,A,G,H,M,K=y
    pairs=list(product(range(len(b)),range(len(B))))
    F=[b[i]*B[j] for i,j in pairs]
    MF=[a[i]*B[j]+b[i]*A[j] for i,j in pairs]
    op=[[h[i][l]*G[j][r]+g[i][l]*H[j][r] for l,r in pairs] for i,j in pairs]
    op2=[[m[i][l]*G[j][r]+2*h[i][l]*H[j][r]+g[i][l]*M[j][r] for l,r in pairs]
         for i,j in pairs]
    v=solve(op,F)
    def dot(a,b):
        return sum(z*t for z,t in zip(a,b,strict=True))
    def quad(W):
        return dot(v,[dot(row,v) for row in W])
    res2=(u*U-2*dot(v,MF)+quad(op2))/(k*K)
    value=(2*dot(v,F)-quad(op))/(k*K)
    check(res2>=0,'squared residual')
    gap=Q(1,2)
    shift=gap-2*delta
    e=k*K*(4*error/gap+2*delta/(gap*shift))
    return value-e,value+res2/shift+e,res2


def outward(a,b,digits=10):
    scale=10**digits
    def fixed(n):
        p,q=divmod(abs(n),scale)
        return ('-' if n<0 else '')+str(p)+'.'+str(q).zfill(digits)
    return '['+fixed((a*scale).__floor__())+', '+fixed((b*scale).__ceil__())+']'


def evaluate(data,include_response=False):
    unit,z=data['unit'],data['z']
    v=decode(data['v'],data['order'],True)
    check(v.get((-1,0,0,0),0)>0,'sign at Haar mean')
    # Ground comparison needs symmetry for v itself. Symmetrize over S3.
    from itertools import permutations
    base={}
    for (i,*x),a in v.items():
        for perm in permutations(x):
            add(base,(i,*perm),a)
    scale=inner(base,base)
    r=shifted(base,z,unit)
    delta=sqrt_upper(inner(r,r)/scale)/(4*unit)
    e=Q(z,unit)
    check((1+Q(3,10))*(Q(1,2)+Q(3,10))>=1,'second level')
    check(e+delta < -Q(3,10) and 2*delta<Q(1,2),'scalar distance')
    error=2*delta/(-Q(3,10)-e)
    print('ground',outward(e-delta,e+delta,12),'delta <=',outward(Q(),delta,15),
          'vacuum l2 <=',outward(Q(),error,15))
    a=gram('S',data['symmetric'],data['degree'],base,z,unit,scale)
    b=gram('A',data['contrast'],data['degree'],base,z,unit,scale)
    check(a[0]/3+b[0]==3,'vector trace')
    row=[]
    for label,x,y in (('SS',a,a),('SA',a,b),('AA',b,b)):
        l,u,r=integrals(x,y,delta,error)
        print(label,outward(l,u),'squared residual',outward(Q(),r,11))
        check(l>0,'positive integral')
        row.append((l,u))
    (s,S),(t,T),(w,W)=row
    lo=(6*s+3*w)/(S+4*T+4*W)
    hi=(6*S+3*W)/(s+4*t+4*w)
    print('six relative paths, frame Rayleigh quotient',outward(lo,hi))
    if include_response:
        return (s/3+w/6,S/3+W/6)
    return lo,hi


if __name__=='__main__':
    fn=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name('triangle.json')
    a,b=evaluate(json.loads(fn.read_text()))
    sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
    from wire_pair import witness
    v=witness(Q(1,2),verbose=False)
    print('free two-star time-mean test',outward(v[2],v[3],14))
    print('product with triangle interval',outward(a*v[2],b*v[3],10))
    check(a*v[2]>1,'separate maxima')
