"""Reconstruct production tables from decimal raw columns, then compare.
No imports from the sampler, primary analysis or repository storage helpers.
"""
from decimal import Decimal as D, localcontext
from gzip import open as gzip_open
from pathlib import Path
import re

ROOT=Path(__file__).resolve().parent
BLOCKS=16
FIELDS=('overlap','chi0','self0','shell1','outside1','chi50','chi100','chi200')
PAIRED=('overlap','chi0','chi100','outside1')
QUARTER=D(1)/4


def check(ok,*why):
    if not ok:
        raise ArithmeticError(why)


def groups():
    for f in sorted((ROOT/'data').glob('*/*.csv.gz')):
        if f.parent.name not in ('trial','previous'):
            yield f.name.split('.')[0],f


def reduce_blocks(xs,m=BLOCKS):
    # Sum by row number rather than slicing the reference program's list.
    k=len(xs)//m
    check(k and k*m==len(xs),'row count')
    b=[D(0)]*m
    for i,x in enumerate(xs):
        b[i//k]+=x
    return [x/k for x in b]


def display(b):
    # Squared standard error (sum of pair differences form).
    m=len(b)
    total=sum(b)
    diff=m*sum(x*x for x in b)-total*total
    check(diff>=0,'negative squared error',diff)
    se=(diff/(m*m*(m-1))).sqrt()
    return f'{total/m:.6f}({se:.6f})'


def read_raw(path):
    # All fields in these raw files are numeric, without quoting or embedded commas.
    values={}
    with gzip_open(path,'rt',encoding='ascii') as src:
        keys=src.readline().strip().split(',')
        pos={k:keys.index(k) for k in FIELDS if k!='outside1'}
        shells=[keys.index(k) for k in keys if re.fullmatch(r'shell\d+',k)]
        for raw in src:
            row=raw.strip().split(',')
            check(len(keys)==len(row),'width')
            j,h=map(int,row[:2])
            point={k:D(row[i]) for k,i in pos.items()}
            point['outside1']=sum(D(row[i]) for i in shells[1:])
            check(abs(point['self0']+point['shell1']+point['outside1']-point['chi0'])<D('1e-8'),
                  'shell identity',j,h)
            xs=values.setdefault(h,[])
            check(j==len(xs)+1,'order',j,h)
            xs.append(point)
    with gzip_open(path.with_name(path.name.replace('.csv.', '.log.')),'rt') as src:
        w=[D(line.split()[4]) for line in src if line.startswith('outer ')]
    check(all(len(v)==len(w) for v in values.values()),'outer rows')
    return values,w


def excess(y,w):
    # Estimate E[chi0] - 1/4 - E[W]^2. Jackknife removes one matched block.
    m=len(w)
    ys=sum(y)
    ws=sum(w)
    full=ys/m-QUARTER-(ws/m)**2
    pseudo=[m*full-(m-1)*((ys-a)/(m-1)-QUARTER-((ws-b)/(m-1))**2)
            for a,b in zip(y,w)]
    jack=sum(pseudo)/m
    se=(sum((v-jack)**2 for v in pseudo)/(m*(m-1))).sqrt()
    return f'{full:.6f}({se:.6f})'


def rebuild():
    table={}
    report=[]
    total=0
    for tag,path in groups():
        values,w=read_raw(path)
        total+=sum(len(xs) for xs in values.values())
        wblocks=reduce_blocks(w)
        table[tag,'W']=[display(wblocks)]
        for h,xs in sorted(values.items()):
            if h:
                table[tag,str(h)]=[display(reduce_blocks([x[k] for x in xs])) for k in FIELDS]
        h=max(values)
        last=values[h]
        prev=values[h//2]
        for key in PAIRED:
            diff=[a[key]-b[key] for a,b in zip(last,prev)]
            table[tag,key]=[display(reduce_blocks(diff))]
        y=reduce_blocks([x['chi0'] for x in last])
        report.append((tag,h,excess(y,wblocks),table[tag,str(h)][4]))
    return table,report,total


def compare(table):
    checked=0
    tags={k[0] for k in table}
    for line in (ROOT/'analysis.txt').read_text().splitlines():
        f=line.split()
        if len(f)<3:
            continue
        if f[1]=='samples':
            key=(f[0],'W')
            target=[f[6]]
        elif f[2]=='last-minus-previous':
            key=(f[0],f[1])
            target=[f[3]]
        elif f[0] in tags and f[1].isdigit():
            key=(f[0],f[1])
            target=f[2:]
        else:
            continue
        observed=table.pop(key)
        check(observed==target,'rounded fields',key,observed,target)
        checked+=len(target)
    check(not table,'uncompared',list(table)[:3])
    return checked


def main():
    with localcontext() as context:
        context.prec=60
        table,report,total=rebuild()
        checks=compare(table)
        print('files',len(report),'depth records',total,'mean and SE pairs checked',checks)
        print('name depth excess(jackknife-SE) outside1(block-SE)')
        for item in report:
            print(*item)


if __name__=='__main__':
    main()
