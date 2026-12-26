"""Numerical trial vectors. Verification never uses this eigensolver."""
import argparse
import json
import numpy as np
from fractions import Fraction as Q
from rotor import basis, metric, action


def eigendata(nmax, vector, w):
    keys=list(basis(nmax,vector))
    norm=np.sqrt(np.array([metric(index) for index in keys],dtype=float))
    index={k:i for i,k in enumerate(keys)}
    mat=np.zeros((len(keys),len(keys)))
    for j,column in enumerate(action(keys,vector,w)):
        for k,v in column.items():
            if k in index:
                i=index[k]
                mat[i,j]=float(v)*norm[i]/norm[j]
    return keys,norm,np.linalg.eigh(mat)


def trial(n, rate, output=None):
    w=3*rate
    ids,a,(e,v)=eigendata(n,False,w)
    key,b,(l,u)=eigendata(n,True,w)
    ground=dict(zip(ids,v[:,0]))
    x=np.array([ground.get(i,0) for i in key])
    modes=(u.T@x)[:,None]*u.T
    lam=l-e[0]
    weights=modes@x
    mass=np.r_[weights,-1.]
    freq=np.r_[lam,float(rate)]
    error=np.sum(mass[:,None]*mass[None,:]/(freq[:,None]+freq[None,:]+1.30))
    energy=-e[0]-3/(16*float(rate))
    if output:
        digits=35
        def store(values):
            return [round(t*10**digits) for t in values]
        doc={'n':n,'rate':str(rate),'digits':digits,'energy':str(round(float(e[0]),14)),
             'ground':store(v[:,0]/a),
             'vectors':[[str(round(float(s),13)),store(row/b)]
                        for s,row in zip(lam,modes) if np.linalg.norm(row)>1.e-14]}
        with open(output,'w') as stream:
            json.dump(doc,stream,separators=(',',':'))
            stream.write('\n')
    print(str(rate),n,len(ids),len(key),
          *(f'{t:.11f}' for t in (energy,lam[0],weights[0],error,energy+18*error)))


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('file',nargs='?')
    parser.add_argument('--cut',type=int,default=12)
    parser.add_argument('--rate',type=Q)
    args=parser.parse_args()
    print('rate n scalars vectors trial gap weight residual2 preview')
    if args.rate:
        trial(args.cut,args.rate,args.file)
    else:
        for j in range(650,751,5):
            trial(args.cut,Q(j,1000))
