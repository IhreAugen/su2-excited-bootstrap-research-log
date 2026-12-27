"""Independent numerical choice of the electric slope; no certificate."""
import argparse
import numpy as np
from scipy.linalg import eigh
from scipy.optimize import brentq
from tilted import build, free_floor


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fine',action='store_true')
    args=parser.parse_args()
    K1,K2,G,V,S = [np.array(A,dtype=float) for A in build()]
    norm = np.diag(G)**-.5
    K1,K2,G,V,S = [A*np.outer(norm,norm) for A in (K1,K2,G,V,S)]
    R = S - V@np.linalg.solve(G,V)
    for u in (1,2,3):
        rates=[.47,.475,.48,.485,.49] if args.fine else [k/40 for k in range(6,31)]
        for b in rates:
            d = float(free_floor(u,b))
            W = (b*K1+K2 if u==1 else K1+b*K2 if u==2 else b*(K1+K2))/4-V/2
            def f(x):
                return x+eigh(W-R/(4*(d-6+x)),G,subset_by_index=[0,0],eigvals_only=True)[0]
            q = brentq(f,max(0,6-d+1e-5),6)/6
            cost = 3*(q-.08185266)/u
            print(u,b,d,round(q,7),round(cost/(.75*(1-b)),7))
