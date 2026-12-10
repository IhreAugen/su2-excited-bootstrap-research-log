"""Write sparse rational Gram and Hamiltonian and explicit rank-one full Ky Fan dual."""
from fractions import Fraction as Q
import json
from pathlib import Path
from su2_exact import assemble,torus

def save():
    e,f=torus(2,2); r=Q(1,200); G,H,b=assemble(e,f,1,r)
    y=Q(3932129,2621440); z=Q(4915201,3276800); n=len(G)
    raw=[Q(1)]+[-H[i][0]/3 for i in range(1,n)]
    def sparse(a):
        return [[i,j,str(x)] for i,row in enumerate(a) for j,x in enumerate(row) if x]
    d=dict(d=2,L=2,N=1,r=str(r),edges=e,faces=f,dimension=n,G=sparse(G),H=sparse(H),
           coordinates='ordered labels, tensor products of local rational RREF nullspace free-column coordinates as in su2_exact.py',
           basis_labels=[list(ns) for ns,v in b],phi_raw=[(i,str(x)) for i,x in enumerate(raw) if x],
           dual_y=str(y),dual_z=str(z),s_A=str(2*y-z),ell_A=str(y-z),U=str(-Q(3,360001)),Lambda='3/2')
    Path(__file__).with_name('torus_2d_L2_certificate.json').write_text(json.dumps(d,ensure_ascii=False,separators=(',',':'))+'\n')
if __name__=='__main__':
    save()
