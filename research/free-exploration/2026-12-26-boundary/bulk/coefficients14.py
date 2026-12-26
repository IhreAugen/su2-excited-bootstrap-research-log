"""Evaluate the algorithms separately, on shape-generated input only.

Each (method, family) has a separate journal. A restart can reuse complete
rows with exactly the same words. Passing a fresh directory disables reuse.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor,as_completed
import csv
from fractions import Fraction
from pathlib import Path
import time


def calculate(method,raw):
    if method=='wave':
        from wave import coefficient
    elif method=='halves':
        from halves import coefficient
    elif method=='marginal':
        from marginal import coefficient
    else:
        raise ValueError(method)
    words=tuple(tuple(map(int,w.split('.'))) for w in raw.split())
    if len(words)!=14:
        raise ValueError(words)
    return coefficient(words)


def family_batch(pool,method,source,out,name,restart):
    with (source/(name+'.in')).open() as f:
        rows=list(csv.DictReader(f))
    path=out/(name+'.'+method)
    complete=set()
    if restart and path.exists():
        with path.open() as f:
            for row in csv.DictReader(f):
                i=int(row['group'])
                Fraction(row.pop('coefficient'))
                if rows[i]!=row or i in complete:
                    raise ValueError((name,i))
                complete.add(i)
    start=time.monotonic()
    print(method,name,'starting',len(rows)-len(complete),'of',len(rows),flush=True)
    with path.open('a' if restart and path.exists() else 'x') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0])+['coefficient'],lineterminator='\n')
        if f.tell()==0:
            writer.writeheader()
        jobs={pool.submit(calculate,method,row['signed_words']):i
              for i,row in enumerate(rows) if i not in complete}
        for future in as_completed(jobs):
            i=jobs[future]
            value=future.result()
            writer.writerow(dict(rows[i],coefficient=value))
            f.flush()
            complete.add(i)
            if len(complete)%25==0 or len(complete)==len(rows):
                print(method,name,'completed',len(complete),'seconds',
                      round(time.monotonic()-start,1),flush=True)


def run():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source',type=Path)
    parser.add_argument('out',type=Path)
    parser.add_argument('method',choices=['wave','halves','marginal'])
    parser.add_argument('families',nargs='*',default=['odd14','bridge12','odd12','odd10','odd6','pairs'])
    parser.add_argument('--jobs',type=int,default=1)
    parser.add_argument('--restart',action='store_true')
    args=parser.parse_args()
    args.out.mkdir(exist_ok=True,parents=True)
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        for name in args.families:
            family_batch(pool,args.method,args.source,args.out,name,args.restart)


if __name__=='__main__':
    run()
