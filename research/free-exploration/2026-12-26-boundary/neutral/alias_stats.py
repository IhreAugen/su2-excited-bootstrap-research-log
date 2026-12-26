"""Post-processing. Keep mixed diagonal, take the quieter gridded off diagonal."""
from pathlib import Path
import argparse
import numpy as np
from torus_run import JOBS,HERE,check
from torus_analysis import orient,fmt


def theta(x,design):
    L,r,T,h,burn,N=design
    w,c=x[1:3]
    s=x[6:].reshape((-1,4))
    diagonal=L**2/r*(s[0,2]-w*c)
    grid=T*L**2*(s[:,1]-w*w)
    check(diagonal>0,'positive sampled diagonal')
    mixed=L**2/r*(s[:,2]-w*c)
    grid[0]=diagonal
    return np.r_[diagonal,orient(grid,L),grid[1:],grid[1:]/diagonal,
                 orient(mixed,L)-orient(grid,L)]


def describe(d,name,design):
    L,r,T,h,burn,N=design
    n=len(d)
    S=d.sum(0)
    X=theta(S/n,design)
    loo=np.array([theta((S-row)/(n-1),design) for row in d])
    error=(n-1)/np.sqrt(n)*np.std(loo,axis=0,ddof=1)
    k=2+L//2
    print(name,'L',L,'T',T,'h',h,'records',n*500)
    print('mixed diagonal, orientation',fmt(X[:2],error[:2]))
    print('cross (grid)',fmt(X[2:k],error[2:k]))
    print('ratio (grid / mixed)',fmt(X[k:-1],error[k:-1]))
    print('orientation difference (all-mixed - hybrid)',fmt(X[-1:],error[-1:]))
    print('neighbor',format(X[k],'.7f'),'SE',format(error[k],'.7f'),
          'block sizes 1000 2000 4000',end='')
    for b in [2,4,8]:
        if n%b:continue
        a=n//b
        z=d.reshape(a,b,-1).mean(1)
        ex=np.std([theta((z.sum(0)-v)/(a-1),design)[k] for v in z],ddof=1)
        print(' %.7f'%((a-1)/np.sqrt(a)*ex),end='')
    print()


def run(directory):
    with np.load(directory/'torus_batches.npz',allow_pickle=False) as z:
        d=dict(z)
    print('HYBRID mixed diagonal, gridded cross terms, uncertainty from delete-500 jackknife')
    for key,v in d.items():
        if JOBS[key][1]:describe(v,key,JOBS[key])
    for prefix in ('six','long','eight'):
        a,b=prefix+'0',prefix+'1'
        if a in d and b in d:describe(np.vstack((d[a],d[b])),prefix+' pooled',JOBS[a])


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('directory',nargs='?',type=Path,default=HERE)
    run(p.parse_args().directory)
