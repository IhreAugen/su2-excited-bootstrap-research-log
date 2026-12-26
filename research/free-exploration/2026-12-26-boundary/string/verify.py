"""Re-sum persisted rows in a different order, and compare fresh engines if supplied."""
import argparse
import csv
from collections import defaultdict
from fractions import Fraction as Q
from pathlib import Path


def check(x,why):
    if not x:
        raise ArithmeticError(why)


def records(path):
    with Path(path).open() as f:
        yield from csv.DictReader(f)


def run(args):
    mapping={}
    for row in records('../bulk/words.csv'):
        key=(row['n'],row['family'],row['group'])
        check(key not in mapping,key)
        mapping[key]=Q(row['coefficient'])
    groups=defaultdict(list)
    rows={}
    ids={}
    data=records('coefficients.csv')
    for i,(r,s) in enumerate(zip(records('rows.csv'),data,strict=True)):
        check(str(i)==r['id']==s['id'],i)
        key=r['order'],r['family'],r['bulk_group']
        vac=mapping[key]
        pin=Q(s['pinned'])
        w=Q(r['weight'])
        check(w>0,i)
        ids[i]=(r['length'],r['squares'])
        rows[i]=vac,pin
        groups[key[:2]].append((w,vac,pin))
    checked=set()
    val=Q(3,4)
    sums={}
    for r in records('energy.csv'):
        n,h=r['n'],r['family']
        k=(n,h)
        check(k not in checked,k)
        checked.add(k)
        items=groups[k] if h!='all' else [item for (j,m) in groups if n==j for item in groups[j,m]]
        check(items and len(items)==int(r['rows']) and sum(t[0] for t in items)==Q(r['weight']),k)
        positive=sum(x*max(y-z,0) for x,y,z in items)
        negative=sum(x*max(z-y,0) for x,y,z in items)
        check(positive-negative==Q(r['coefficient']) and
              positive+negative==Q(r['abs_contributions']),k)
        if h=='all':
            val+=positive-negative
            check(val==Q(r['partial_at_1']),k)
            sums[int(n)]=positive-negative
        else:
            check(not r['partial_at_1'],k)
    check(set(mapping)=={(r['order'],r['family'],r['bulk_group']) for r in records('rows.csv')},'coverage')
    check(checked==set(groups)|{(n,'all') for n,k in groups},'total rows')
    check(sorted(sums)==list(range(2,13,2)),'orders')
    a=Q(1,16)/Q(3,2)+Q(3,16)/Q(7,2)
    check(rows[0]==(Q(1,12),a) and sums[2]==4*(Q(1,12)-a),'second order')
    print('rows',len(rows),'vacuum groups',len(mapping),'totals',len(checked))
    print('second order',sums[2],'signs',*(int(x>0)-int(x<0) for x in sums.values()))
    print('sum at one',f'{float(val):.15g}')
    for path in args.engine:
        found=set()
        with path.open() as f:
            for line in f:
                i,v=line.split()
                j=int(i)
                check(j not in found and Q(v)==rows[j][1],(path,j))
                found.add(j)
        check(found==set(rows),'short output')
        print(path.name,'all',len(found),'pinned values agree')
    for path in args.journal:
        found=set()
        for r in records(path):
            i=int(r['id'])
            check(i not in found and (r['length'],r['squares'])==ids[i],(path,i))
            check((Q(r['vacuum']),Q(r['row']))==rows[i],(path,i))
            found.add(i)
        print(path.name,len(found),'vacuum and pinned pairs agree')


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    for key in ('engine','journal'):
        parser.add_argument('--'+key,action='append',type=Path,default=[])
    run(parser.parse_args())
