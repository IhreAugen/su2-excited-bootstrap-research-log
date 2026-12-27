"""Independent star matrices using intrinsic gradients and top harmonics."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations_with_replacement
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'membrane'))
from star_check import group,E,ADJ,top,moment,energy,witness,verify


def audit(lost,q):
    bonds=[e for e in ADJ if (e[0]<2)==(lost==1)]
    verify(len(bonds)==4*(3-lost),'orientation')
    basis=[w for k in range(4) for w in combinations_with_replacement(E,k) if w==group(w)[0]]
    ids={r:i for i,u in enumerate(basis) for r in group(u)}
    n=len(basis)
    C=[]
    for u in basis:
        col=defaultdict(Q)
        for b in bonds:
            z=tuple(sorted(u+(b,)))
            if len(z)<=3:col[ids[z]]+=1
            else:
                harmonic=top(z)
                verify(harmonic.pop(z)==1,'top term')
                for w,a in harmonic.items():
                    col[ids[w]]-=a
        C.append([(i,y) for i,y in col.items() if y])
    G,M,N,A=[[[Q()]*n for _ in range(n)] for _ in range(4)]
    for i,u in enumerate(basis):
        for j,v in enumerate(basis[:i+1]):
            p,t=(u,group(v)) if len(group(u))>=len(group(v)) else (v,group(u))
            row=[tuple(sorted(p+r)) for r in t]
            c=sum(moment(w) for w in row)
            s=sum(moment(tuple(sorted(w+(b,)))) for w in row for b in bonds)
            h=sum(moment(tuple(sorted(w+(b,d)))) for w in row for b in bonds for d in bonds)
            a=sum(energy(p,r) for r in t)
            for Z,val in zip([G,M,N,A],[c,s,h,a]):
                Z[i][j]=Z[j][i]=Q(val,len(t))
    den=Q(14-len(bonds),2)+6*q
    test=[[None]*n for _ in range(n)]
    for j,col in enumerate(C):
        for i in range(n):
            verify(sum(G[i][l]*y for l,y in col)==M[i][j],'projected basis')
            leakage=N[i][j]-sum(M[i][l]*y for l,y in col)
            test[i][j]=(A[i][j]-leakage/den)/4+6*q*G[i][j]-M[i][j]/2
    verify(test==list(map(list,zip(*test))),'symmetric')
    print('deleted orientations',lost,'columns',n,'normal equations',n*n,
          'projection entries',sum(map(len,C)),flush=True)
    witness(test)
    return test


if __name__=='__main__':
    results=[audit(1,Q(60626,10**6)),audit(2,Q(2835,10**5))]
    from lower import forms,matrix,CASES
    data=forms()
    for H,args in zip(results,CASES):
        verify(H==matrix(data,*args),'matrix comparison')
    print('all entries matched',sum(len(H)**2 for H in results))
