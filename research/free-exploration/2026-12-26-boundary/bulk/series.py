"""Exact large-period bulk pressure and axis-resolved static response.

Examples: python3 -BOS series.py /tmp/output --max 12
No sample chain or reference table enters this calculation.
"""
import argparse
from collections import Counter,defaultdict
from fractions import Fraction as Q
from itertools import permutations
from pathlib import Path

from supports import check,check_rows
from orbits import blocks
from wave import coefficient


def profile(faces):
    centers=[tuple(2*a+int(d in (i,j)) for d,a in enumerate(x)) for x,i,j in faces]
    return Counter(abs(x-y) for c,d in permutations(centers,2) for x,y in zip(c,d))


def generate(path,N):
    path.mkdir(exist_ok=True,parents=True)
    total=defaultdict(Q)
    abs_sum=defaultdict(Q)
    areas=defaultdict(Q)
    kernels=defaultdict(Q)
    allk=defaultdict(Q)
    with (path/'words.csv').open('x') as records, (path/'shapes.csv').open('x') as ledger:
        print('family,n,group,signed_words,coefficient',file=records)
        print('family,n,group,weight,faces',file=ledger)
        for kind,n,items in blocks(N):
            print('family',kind,n,len(items),flush=True)
            subtotal=Q()
            for number,(words,instances) in enumerate(items):
                v=coefficient(words)
                text=' '.join('.'.join(map(str,w)) for w in words)
                print(kind,n,number,text,v,sep=',',file=records,flush=True)
                for faces,scale in instances:
                    check_rows(faces)
                    val=scale*v
                    subtotal+=val
                    abs_sum[n]+=abs(val)
                    total[n]+=val
                    areas[kind,n]+=val
                    for h,multiplicity in profile(faces).items():
                        kernels[kind,n-2,h]+=multiplicity*val/3
                        allk[n-2,h]+=multiplicity*val/3
                    text=' '.join('.'.join(map(str,(*x,i,j))) for x,i,j in faces)
                    print(kind,n,number,scale,text,sep=',',file=ledger)
            print('  sum',kind,n,subtotal,flush=True)
    with (path/'energy.csv').open('x') as energy:
        print('n,kind,P,abs_orbit_sum',file=energy)
        for n in range(2,N+1,2):
            for k,d in sorted(areas):
                if n==d:
                    print(d,k,areas[k,d],'',sep=',',file=energy)
            print(n,'all',total[n],abs_sum[n],sep=',',file=energy)
            check(sum(y for (d,h),y in allk.items() if d==n-2)==n*(n-1)*total[n],'zero frequency')
            print('P',n,total[n],f'{float(total[n]):.14g}',f'{float(abs_sum[n]):.14g}')
    with (path/'axis.csv').open('x') as mode:
        print('n,kind,twice_separation,static',file=mode)
        for k,d,h in sorted(kernels):
            print(d,k,h,kernels[k,d,h],sep=',',file=mode)
        for d,h in sorted(allk):
            print(d,'all',h,allk[d,h],sep=',',file=mode)
            print('C',d,h,f'{float(allk[d,h]):.14g}')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('out',type=Path)
    parser.add_argument('--max',type=int,default=12)
    args=parser.parse_args()
    generate(args.out,args.max)
