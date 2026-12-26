"""Exploratory coefficient envelope. No truncation error is claimed here."""
import numpy as np
from itertools import product


def index(n):
    return [(i,j,k) for m in range(1,n+1) for i in range(m+1) for j in range(m-i+1)
            for k in [m-i-j]]


def power(a,b,c):
    x,y,z=a+b,a+c,b+c
    return (x*(x+2)+3*y*(y+2)+3*z*(z+2))*.25


def lower(i,j,k):
    return [((i-2,j,k),i*(i-1)),((i,j-2,k),j*(j-1)),((i,j,k-2),1.5*k*(k-1)),
            ((i-1,j-1,k+1),.5*i*j),((i-1,j+1,k-1),1.5*i*k),((i+1,j-1,k-1),1.5*j*k)]


def envelope(n):
    keys=index(n)
    pos={v:i for i,v in enumerate(keys)}
    s=len(keys)
    freq=np.array([power(*v) for v in keys])
    src=np.array([int(k==0 and i+j==1) for i,j,k in keys])
    left=[]
    for col,p in enumerate(keys):
        for v,c in lower(*p):
            if c and v in pos:
                left.append((pos[v],col,c))
    nonlin=[]
    for a,(i,j,k) in enumerate(keys):
        for b,(x,y,z) in enumerate(keys):
            if a>b:
                continue
            p=(i+x,j+y,k+z)
            if sum(p)>n+2:
                continue
            q=1 if a==b else 2
            if p in pos:
                nonlin.append((pos[p],a,b,(power(*p)-freq[a]-freq[b])*q/2))
            for (v,h),(_,l),(_,m) in zip(lower(*p),lower(i,j,k),lower(x,y,z)):
                if h-l-m and v in pos:
                    nonlin.append((pos[v],a,b,(h-l-m)*q/2))
    i,j,c=map(np.array,zip(*left));p,a,b,d=map(np.array,zip(*nonlin))
    val=np.zeros(s)
    for z in range(100):
        ans=(src+np.bincount(i,c*val[j],s)+np.bincount(p,d*val[a]*val[b],s))/freq
        if np.max(abs(ans-val))<1.e-13 or max(ans)>1:break
        val=ans
    print(n,z,max(ans),sum(ans))
    return dict(zip(keys,ans))


def display(d):
    for k in range(1,max(map(sum,d.keys()))+1):
        row=[(p,q) for p,q in d.items() if sum(p)==k]
        if k<=4:print(*[(p,round(float(q),8)) for p,q in row if p[0]>=p[1]])
        print(k,*(round(float(sum(q*a(*p) for p,q in row)),8) for a in
                  (lambda i,j,k:1,lambda i,j,k:i+j,lambda i,j,k:(i+j)**2,
                   lambda i,j,k:(i+j)*(i+k),lambda i,j,k:(i+k)**2+(i+k)*(j+k))))


if __name__=='__main__':
    display(envelope(11))
