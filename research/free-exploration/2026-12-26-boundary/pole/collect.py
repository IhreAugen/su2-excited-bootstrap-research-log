"""Aggregate the computed Laurent coefficients and divide the two principal parts."""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import argparse
import csv
import gzip

BASE=Path(__file__).resolve().parents[1]/'bulk'


def check(x,msg):
    if not x:
        raise ArithmeticError(msg)


def tables(order):
    weights=Counter()
    groups={}
    with (BASE/'shapes.csv').open() as f:
        for row in csv.DictReader(f):
            key=int(row['n']),row['family'],int(row['group'])
            weights[key]+=Q(row['weight'])
    for p in (BASE,BASE/'fourteen'):
        if p!=BASE and order<14:
            continue
        with (p/'words.csv').open() as f:
            for index,row in enumerate(csv.DictReader(f)):
                n=int(row['n'])
                if n>order:
                    continue
                key=n,row['family'],int(row['group'])
                if n==14:
                    tag,label='14-'+row['family'],key[2]
                    weights[key]=Q(row['weight'])
                else:
                    tag,label='through12',index
                check(weights[key]>0,key)
                groups.setdefault(tag,{})[label]=(key,weights[key],Q(row['coefficient']))
    return groups


def run(args):
    order=args.order
    limit=order//2
    terms=Counter()
    individual=[]
    data=tables(order)
    counts=Counter()
    for part,refs in data.items():
        path=args.first if part=='through12' else args.fourteen/(part+'.out')
        visited=set()
        with path.open() as f:
            for line in f:
                i,p,*values=line.split()
                i=int(i)
                key,num,expected=refs[i]
                n=key[0]
                check(i not in visited and Q(p)==expected and len(values)==n//2,(part,i))
                visited.add(i)
                counts[n]+=1
                individual.append((*key,num,*values,*(['']*(limit-len(values)))))
                for j,c in enumerate(values,1):
                    terms[n//2-1,j]+=num*Q(c)
        check(visited==set(refs),part)
    root=args.output
    root.mkdir(exist_ok=True,parents=True)
    with (root/'principal.csv.gz').open('xb') as f,gzip.GzipFile(filename='',mode='wb',fileobj=f,mtime=0) as archive:
        header=['n','family','group','weight']+['pole'+str(j) for j in range(1,limit+1)]
        for row in [header]+sorted(individual):
            archive.write((','.join(map(str,row))+'\n').encode('ascii'))
    A=Counter()
    shift=Counter()
    branch=Counter()
    for i in range(limit):
        A[i]=terms[i,1]
        if not i:
            check(A[0]>0 and terms[i,2]==0,'normalization')
        else:
            shift[i]=-(terms[i,2]+sum(A[j]*shift[i-j] for j in range(1,i)))/A[0]
        branch[i]=shift[i] if i else Q(3)
    # A single light branch forces all higher negative powers.
    last=A.copy()
    for j in range(2,limit+1):
        rhs=Counter()
        for i in range(limit):
            rhs[i]=-sum(shift[k]*last[i-k] for k in range(1,i+1))
            check(rhs[i]==terms[i,j],('pole mismatch',i,j))
        last=rhs
    print('order groups residue gap gap_squared sums_at_1(residue gap gap_squared)')
    av=dv=sv=Q()
    with (root/'scalar.csv').open('x') as f:
        out=csv.writer(f,lineterminator='\n')
        out.writerow(['order','groups','residue','gap','gap_squared','sum_residue','sum_gap','sum_squared'])
        for i in range(limit):
            sq=sum(branch[j]*branch[i-j] for j in range(i+1))
            av+=A[i]
            dv+=branch[i]
            sv+=sq
            row=[2*i,counts[2*i+2],A[i],branch[i],sq,av,dv,sv]
            out.writerow(row)
            print(*row[:2],*(f'{float(x):.15g}' for x in row[2:]))
    print('all',len(individual),'unmarked coefficients matched; higher poles matched through',limit)
    with (root/'sums.csv').open('x') as f:
        out=csv.writer(f,lineterminator='\n')
        out.writerow(['order','pole','coefficient'])
        for i in range(limit):
            for k in range(1,i+2):
                out.writerow([2*i,k,terms[i,k]])


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('first',type=Path)
    parser.add_argument('output',type=Path)
    parser.add_argument('--order',type=int,choices=range(2,15,2),default=12)
    parser.add_argument('--fourteen',type=Path)
    args=parser.parse_args()
    if args.order==14 and not args.fourteen:
        parser.error('need raw fourteenth order groups')
    run(args)
