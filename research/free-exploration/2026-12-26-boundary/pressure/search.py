"""Find test parameters with floating-point arithmetic. No claims of exclusion."""
import numpy as np
from scipy.linalg import eigh
from scipy.optimize import brentq
from gram import build


if __name__=='__main__':
    G,K,V,S=(np.asarray(m,dtype=float) for m in build(4))
    z=1/np.sqrt(np.diag(G))
    G,K,V,S=[A*np.outer(z,z) for A in (G,K,V,S)]
    R=S-V@np.linalg.solve(G,V)
    for lam in [.5,.75,1.,1.1,1.15,1.2,1.25,1.30,1.35,1.4,1.45,1.5,
                1.55,1.6,1.65,1.7,1.75,1.8,1.9,2]:
        W=K/4-lam/2*V
        raw=-eigh(W,G,subset_by_index=[0,0],eigvals_only=True)[0]
        def difference(x):
            d=9.5+x-6*lam
            return x+eigh(W-lam**2/4*R/d,G,subset_by_index=[0,0],eigvals_only=True)[0]
        t=brentq(difference,max(6*lam-9.5+1.e-6,0),6*lam)
        print(lam,round(raw/6,7),round(t/6,7),
              round((t/6-.0818)/(lam-1),7) if lam>1 else '')
