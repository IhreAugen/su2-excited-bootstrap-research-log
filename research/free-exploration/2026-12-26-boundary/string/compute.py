"""Compute without reading any reference energy or perturbative coefficients."""
import csv
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from pathlib import Path
import argparse
import time
from rows import read,check,encode
from orbits import canonical


def calculate(item):
    method,size,words=item
    if method=='axial':
        from axial import coefficient
    elif method=='moment':
        from moment import coefficient
    else:
        raise ValueError(method)
    return coefficient((),canonical(words)),coefficient(tuple(range(1,size+1)),words)


def run(options):
    entries=[r for r in read(options.input)
             if options.start<=r[1]<=options.order and r[0]%options.parts==options.part]
    done=set()
    if options.resume and options.output.exists():
        with options.output.open() as f:
            table={i:(size,encode(words)) for i,n,kind,g,size,words,weight in entries}
            for x in csv.DictReader(f):
                j=int(x['id'])
                check(j not in done and table[j]==(int(x['length']),x['squares']) and
                      x['method']==options.method,'incompatible entry')
                Q(x['vacuum'])
                Q(x['row'])
                done.add(j)
    start=time.monotonic()
    items=[r for r in entries if r[0] not in done]
    with options.output.open('a' if options.resume else 'x') as data, ProcessPoolExecutor(options.jobs) as pool:
        writer=csv.writer(data,lineterminator='\n')
        if not data.tell():
            writer.writerow('id method length squares vacuum row'.split())
        tasks=[(options.method,size,words) for i,n,kind,g,size,words,weight in items]
        for k,(r,result) in enumerate(zip(items,pool.map(calculate,tasks)),1):
            i,n,kind,g,size,words,weight=r
            writer.writerow([i,options.method,size,encode(words),*result])
            data.flush()
            if k==len(items) or k%100==0 or (kind,n)!=(items[k][2],items[k][1]):
                print(n,kind,i,'count',k,'of',len(items),'seconds',round(time.monotonic()-start,2),flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('method',choices=['axial','moment'])
    parser.add_argument('output',type=Path)
    parser.add_argument('--input',type=Path,default=Path('rows.csv'))
    parser.add_argument('--order',type=int,default=12)
    parser.add_argument('--start',type=int,default=2)
    parser.add_argument('--parts',type=int,default=1)
    parser.add_argument('--part',type=int,default=0)
    parser.add_argument('--jobs',type=int,default=1)
    parser.add_argument('--resume',action='store_true')
    args=parser.parse_args()
    if not 0<=args.part<args.parts:
        parser.error('bad part')
    run(args)
