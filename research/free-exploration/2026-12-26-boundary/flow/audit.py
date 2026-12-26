"""Independent low-order audit with exact fractions, optional Fourier diagnostics."""
import json
import sys
from pathlib import Path
from fractions import Fraction as Q
from check import bounds,require

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from cuts import certificate


def transpose(a):
    return list(zip(*a))


def multiply(a,b):
    return [[sum(x*y for x,y in zip(row,col)) for col in transpose(b)] for row in a]


def trace(a):
    return sum(row[i] for i,row in enumerate(a))


def invert(a):
    n=len(a)
    m=[row[:]+[Q(i==j) for j in range(n)] for i,row in enumerate(a)]
    for i in range(n):
        require(m[i][i]>0,'pivot')
        m[i]=[v/m[i][i] for v in m[i]]
        for j in range(n):
            if i!=j:
                m[j]=[x-m[j][i]*y for x,y in zip(m[j],m[i])]
    return [row[n:] for row in m]


def direct(item,s):
    z=[Q(x,s) for x in item['z']]
    w=[Q(x,s) for x in item['w']]
    n=len(w)
    b=[[Q(0)]*n for _ in z]
    for i,diag in enumerate(item['a']):
        b[i][i]=Q(diag,s)
    for i,row in enumerate(item['flow']):
        for j,f in enumerate(row,i+1):
            b[i][j]=b[j][i]=-Q(f,s)*z[i]/z[j]
    k=[[min(x,y)/max(x,y) for y in z] for x in z]
    u=invert(b)
    bk=multiply(b,k)
    upper=trace(bk)*sum(row[i]*w[i]**2 for i,row in enumerate(u))/sum(w)**2
    norm=max(sum(abs(v)/(w[i]*w[j]) for j,v in enumerate(row))
             for i,row in enumerate(multiply(bk,b)))
    lower=min(row[i]/w[i] for i,row in enumerate(bk))**2/norm
    return lower,upper


def numerical(data):
    import numpy as np
    from scipy.integrate import quad
    print('rho planes infinite-line trace-bound cyclic-bound')
    for r in (Q(1,4),Q(2,5)):
        t=-np.log(float(r))
        for n in (4,8,16,32,64,256,1024,4096,16384):
            a=t/(n-1)
            v=np.sinh(a/2)
            # Use s = asinh(theta / (2 v)) to resolve the peak.
            val,err=quad(lambda s:np.cosh(s)/np.hypot(1,np.sin(v*np.sinh(s))/v),
                          0,np.arcsinh(np.pi/(2*v)))
            low=np.sqrt(2*np.sinh(a))*val/np.pi
            x=t/n
            circ=np.sqrt(np.sinh(x)/2)/np.hypot(np.sinh(x/2),np.sin(np.pi*np.arange(n)/n))
            upper=circ.mean()+np.sqrt((1-float(r))/(2*n))
            require(err<1.e-6 and 0<low<=upper,'quadrature')
            if n<=64:
                item=next(d for d in data['tests'] if Q(d['r'])==r and len(d['z'])==n)
                l,u=map(float,bounds(item,data['scale']))
                require(low**2<=u+1.e-9 and upper**2>=l-1.e-9,'comparison')
                z=np.array(item['z'],dtype=float)
                k=np.minimum.outer(z,z)/np.maximum.outer(z,z)
                w=np.array(item['w'],dtype=float)
                b=np.diag(np.array(item['a'],dtype=float))
                for i,row in enumerate(item['flow']):
                    b[i,i+1:]=b[i+1:,i]=-np.array(row)*z[i]/z[i+1:]
                g=np.linalg.cholesky(k).T
                y=g@b/w
                require(np.linalg.eigvalsh(y.T@y)[-1]<1.00001,'orthogonal')
                trace=np.linalg.svd(g*w,compute_uv=False).sum()/w.sum()
                require(trace**2<=u+1.e-10 and trace**2>=l-1.e-10,'polar')
                q=f'{trace:.9f}'
            else:
                q='-'
            print(r,n,f'{low:.9f}',q,f'{upper:.9f}')


if __name__=='__main__':
    data=json.loads((HERE/'tests.json').read_text())
    n=0
    for case in data['tests']:
        if len(case['z'])<=12:
            s=data['scale']
            require(bounds(case,s)==direct(case,s),'independent trace and Gershgorin')
            n+=1
    print(n,'small certificates recomputed by fraction Gauss-Jordan')
    certificate([Q(1,4)]*3,24)
    certificate([Q(2,5)]*3,96)
    if '--numerical' in sys.argv:
        numerical(data)
