"""Independent group-angle quadrature and generalized eigenvalue checks."""
from pathlib import Path
import math
from itertools import product
import numpy as np
from scipy.linalg import eigvalsh
from analyze import TIMES,coeff,CASES,check,jack

HERE=Path(__file__).resolve().parent


def quadrature(t,T,j):
    if t==0:
        return 1.
    angles=np.pi*np.arange(1,97)/97
    w=(2./97)*np.sin(angles)**2
    char=lambda d:np.sin(d*angles)/np.sin(angles)
    heat=lambda x:sum(d*char(d)*math.exp(-x*(d*d-1)/4) for d in range(1,65))
    y=w*heat(t)*heat(T-t)
    return (y@char(j+1))/((j+1)*y.sum())


def direct(raw,L):
    # Work in real time units, without the quadratic formula.
    data=raw.mean(axis=0)[4:].reshape(-1,8)
    v=[]
    for i in (0,4):
        def block(j):
            return data[j,[i,i+1,i+1,i+2]].reshape(2,2)
        for j,t in enumerate(TIMES[1:5],1):
            y=eigvalsh(block(j),block(0))[-1]
            v.append(-math.log(y)/t)
    return np.array(v)


def run():
    errors=[abs(quadrature(t,T,j)-coeff(t,T,j)) for T,t,j in product((12,24),TIMES,(1,2))]
    check(max(errors)<2.e-13,'free heat quadrature')
    print('free thermal coefficients',len(errors),'errors below 2e-13')
    with np.load(HERE/'winding_batches.npz',allow_pickle=False) as h:
        batches=dict(h)
    groups={}
    for key,(L,seed,r,n,dt,burn,length,warm) in CASES.items():
        groups.setdefault((L,n*dt,r),[]).append(key)
    tables=[([name],CASES[name][0]) for name in batches]
    tables.extend((names,L) for (L,T,r),names in groups.items() if len(names)>1)
    for names,L in tables:
        x=np.vstack([batches[k] for k in names])
        mean,err=jack(x,L)
        v=direct(x,L)
        jackvals=np.array([direct(np.delete(x,i,axis=0),L) for i in range(len(x))])
        sd=np.sqrt((len(x)-1)*np.mean((jackvals-jackvals.mean(axis=0))**2,axis=0))
        for ref,y in [(mean,v),(err,sd)]:
            predicted=np.concatenate((ref['optP'],ref['optH']))
            check(np.max(np.abs(predicted-y))<2.e-10,('eigenvalue or jackknife',names))
        print('+'.join(names),len(x),'batches, eight estimates and errors below 2e-10')


if __name__=='__main__':
    run()
