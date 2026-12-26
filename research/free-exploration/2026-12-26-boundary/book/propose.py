"""Propose a signed coefficient box for the two incident square faces."""
import sys
import json
import numpy as np
from trial import index,power,lower


def propose(n):
    keys=index(n)
    pos={v:i for i,v in enumerate(keys)}
    size=len(keys)
    energy=np.array([power(*v) for v in keys])
    src=np.array([int(k==0 and i+j==1) for i,j,k in keys])
    left=[]
    for col,p in enumerate(keys):
        for v,c in lower(*p):
            if c and v in pos:
                left.append((pos[v],col,c))
    nonlin=[]
    for a,(i,j,k) in enumerate(keys):
        for b in range(a+1):
            x,y,z=keys[b]
            p=(i+x,j+y,k+z)
            if sum(p)>n+2:
                continue
            m=1 if a==b else 2
            if p in pos:
                nonlin.append((pos[p],a,b,(energy[a]+energy[b]-power(*p))*m/2))
            for (v,h),(_,l),(_,j2) in zip(lower(*p),lower(i,j,k),lower(x,y,z)):
                if h-l-j2 and v in pos:
                    nonlin.append((pos[v],a,b,(h-l-j2)*m/2))
    i,j,c=map(np.array,zip(*left))
    p,a,b,d=map(np.array,zip(*nonlin))
    lo,hi=np.zeros(size),np.zeros(size)
    for step in range(120):
        r=np.array([d*x[a]*y[b] for x in (lo,hi) for y in (lo,hi)])
        l=np.minimum((np.bincount(i,c*lo[j],size)+np.bincount(p,r.min(0),size))/energy,0)
        u=np.maximum((src+np.bincount(i,c*hi[j],size)+np.bincount(p,r.max(0),size))/energy,0)
        if np.max(abs(u-hi)+abs(l-lo))<1.e-16:
            break
        lo,hi=l,u
    scale=10**16
    return dict(n=n,D=scale,rows=[[*k,int(np.floor(l*scale)),int(np.ceil(u*scale))]
                                   for k,l,u in zip(keys,lo,hi)])


if __name__=='__main__':
    with open(sys.argv[2],'x') as f:
        json.dump(propose(int(sys.argv[1])),f,separators=(',',':'))
        f.write('\n')
