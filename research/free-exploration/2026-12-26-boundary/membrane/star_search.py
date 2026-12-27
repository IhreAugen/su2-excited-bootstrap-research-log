"""Floating parameter search. Never used in the exact checks."""
from star import assemble
import numpy as np
from scipy.linalg import eigh
from scipy.optimize import brentq


if __name__=='__main__':
    mats = [np.asarray(A,dtype=float) for A in assemble()]
    d = np.diag(mats[1])**-.5
    K,G,U,V,A,B,C = [M*np.outer(d,d) for M in mats]
    for t in range(125,186,5):
        a=t/100
        M=U+a*V
        W=K/4-M/2
        R=A+a*B+a*a*C-M@np.linalg.solve(G,M)
        def least(q):
            return q+eigh(W-R/(4*(9.5+q-4*a-2)),G,subset_by_index=[0,0],eigvals_only=True)[0]
        q=brentq(least,max(0,4*a+2-9.5+1.e-6),6*a)/6
        print(t,round(q,8),round(3*(q-.08185266)/(2*(a-1)),8),flush=True)
