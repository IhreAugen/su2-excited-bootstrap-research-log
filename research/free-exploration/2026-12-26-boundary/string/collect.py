"""Join fresh winding and vacuum coefficients with the geometry weights."""
import argparse
import csv
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path


def values(path,count):
    result={}
    with path.open() as f:
        for line in f:
            i,z=line.split()
            if int(i) in result:
                raise ValueError(('duplicate',i))
            result[int(i)]=Q(z)
    if set(result)!=set(range(count)):
        raise ValueError(('coverage',path,len(result),count))
    return result


def write(path,head,rows):
    with path.open('x') as f:
        table=csv.writer(f,lineterminator='\n')
        table.writerow(head.split())
        table.writerows(rows)


def run(winding,vacuum,dest,rows,bulk):
    with rows.open() as f:
        geometry=list(csv.DictReader(f))
    with bulk.open() as f:
        labels=[(int(x['n']),x['family'],int(x['group'])) for x in csv.DictReader(f)]
    if len(set(labels))!=len(labels):
        raise ValueError('ambiguous vacuum map')
    main=values(winding,len(geometry))
    ref=values(vacuum,len(labels))
    mapping={x:ref[i] for i,x in enumerate(labels)}
    weighted,absolute,count,placements=Counter(),Counter(),Counter(),Counter()
    details=[]
    for i,obj in enumerate(geometry):
        n,key,g=int(obj['order']),obj['family'],int(obj['bulk_group'])
        w=Q(obj['weight'])
        if int(obj['id'])!=i or w<=0 or key=='all':
            raise ValueError(obj)
        pp=mapping[n,key,g]
        delta=w*(pp-main[i])
        details.append((i,main[i]))
        for h in (key,'all'):
            count[n,h]+=1
            placements[n,h]+=w
            weighted[n,h]+=delta
            absolute[n,h]+=abs(delta)
    dest.mkdir(parents=True,exist_ok=True)
    write(dest/'coefficients.csv','id pinned',details)
    summary=[]
    value=Q(3,4)
    print('n family rows weight coefficient abs_contributions partial_at_1')
    for n,h in sorted(count,key=lambda x:(x[0],x[1]=='all',x[1])):
        k=(n,h)
        if h=='all':
            value+=weighted[k]
        a=value if h=='all' else None
        summary.append((n,h,count[k],placements[k],weighted[k],absolute[k],a))
        show=lambda q:f'{float(q):.15g}'
        print(n,h,count[k],placements[k],show(weighted[k]),show(absolute[k]),show(a) if a is not None else '-')
    write(dest/'energy.csv','n family rows weight coefficient abs_contributions partial_at_1',summary)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for x in ('winding','vacuum','dest'):
        parser.add_argument(x,type=Path)
    parser.add_argument('--rows',type=Path,default=Path('rows.csv'))
    parser.add_argument('--bulk',type=Path,default=Path('../bulk/words.csv'))
    a=parser.parse_args()
    run(a.winding,a.vacuum,a.dest,a.rows,a.bulk)
