"""Locate candidate pressures, independent rational tests are in lower.py and check.py."""
import sys
from pathlib import Path
import numpy as np
from scipy.linalg import eigh
from scipy.optimize import brentq
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'membrane'))
from star import assemble,basis


if __name__=='__main__':
    mats=[np.asarray(A,float) for A in assemble()]
    for d,tail in ((2,4.5),(3,7),(4,9.5)):
        n=len(basis(d))
        scale=np.diag(mats[1])[:n]**-.5
        K,G,U,V,A,B,C=[M[:n,:n]*np.outer(scale,scale) for M in mats]
        for r in [0,.1,.2,.3,.4,.5,.6,.7,.8,.9]:
            if tail<=4+2*r:continue
            cols=[]
            for x,y in [(1,r),(r,1),(r,r)]:
                J=x*V+y*U
                W=K/4-J/2
                R=x*x*C+x*y*B+y*y*A-J@np.linalg.solve(G,J)
                def val(t):
                    return t+eigh(W-R/(4*(tail+t-4*x-2*y)),G,subset_by_index=[0,0],eigvals_only=True)[0]
                q=brentq(val,0,6)/6
                cols.append(q)
            print(d,r,'pressures',*[f'{v:.9f}' for v in cols],
                  'loss',*[f'{3*(.08185266-v)/i:.7f}' for i,v in enumerate(cols,1)],flush=True)
