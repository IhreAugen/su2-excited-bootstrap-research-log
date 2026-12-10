"""Actually evaluate the inherited low-order 3D restricted Ky Fan dual at a new coupling.
Independent checks of the trial Haar moments, low-energy branches, and trace objective.
"""
from pathlib import Path
from fractions import Fraction as F
import json,sys
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'infinite_su2'))
from finite_examples import trial

def require(ok,why):
    if not ok:raise ValueError(why)

def member(L,r):
    w=trial(L,r)
    # X=sum W_p. Haar EX²=n/4. X⁴ has n scalar fourth moments 1/8,
    # and six assignments per pair of distinct faces with E W_p²W_q²=1/16.
    # No other nonzero patterns through degree 5 by center parity.
    n=3*L**3
    a=r/3
    x2=F(n,4);x4=F(n,8)+6*F(n*(n-1),2*16)
    norm=1+2*a*a*x2+a**4*x4/4
    # <X^p Gamma(X,X)> = 3 <X^(p+2)>/(p+1).
    energy=(3*a*a*x2+a**4*x4-r*(2*a*x2+a**3*x4))/norm
    require(energy==w['U'] and norm==w['trial_norm_squared'],'independent normalized trial')
    require(w['s_A']==2*w['y']-w['u'] and w['d0']==energy-w['ell_A']+w['epsilon0'],'dual identities')
    tau=3-32*r
    require(w['u']==(tau if 1-2*w['zeta']>=0 else 0),'linear objective must attain the right endpoint')
    require(w['B_L']==min(w['s_A']-2*energy-w['epsilon0']-w['epsilon1'],4-2*w['d0']),'two branches')
    return w

if __name__=='__main__':
    print(json.dumps([member(6,F(1,2500)),member(6,F(1,1800))],default=str,indent=2))
