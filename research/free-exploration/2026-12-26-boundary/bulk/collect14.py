"""Combine the geometry and first calculation. Optional exact cross-checks."""
from collections import Counter,defaultdict
import argparse,csv,gzip
from fractions import Fraction as Q
from pathlib import Path
from series import profile
from front import moments
from supports import check

FAMILIES=('odd14','bridge12','odd12','odd10','odd6','pairs')


def gather(source,raw,audit,results):
    results.mkdir(exist_ok=True,parents=True)
    with (results/'words.csv').open('x') as out,(results/'shapes.csv.gz').open('xb') as dest, \
            gzip.GzipFile(filename='',mode='wb',fileobj=dest,mtime=0) as geo:
        print('family,n,group,signed_words,coefficient,shapes,weight,'+
              ','.join('d'+str(i) for i in range(13)),file=out)
        geo.write(b'family,n,group,weight,faces\n')
        for name in FAMILIES:
            with (source/(name+'.in')).open() as f:
                entries=list(csv.DictReader(f))
            with (raw/(name+'.out')).open() as f:
                values=[line.split() for line in f]
            check([int(i) for i,v in values]==list(range(len(entries))),name)
            scale=Counter()
            bins=defaultdict(Counter)
            counts=Counter()
            shape=source/(name+'.shapes')
            with shape.open('rb') as f:
                f.readline()
                geo.write(f.read())
            with shape.open() as f:
                for r in csv.DictReader(f):
                    index=int(r['group'])
                    weight=Q(r['weight'])
                    scale[index]+=weight
                    counts[index]+=1
                    pairs=[tuple(map(int,p.split('.'))) for p in r['faces'].split()]
                    shape=[(p[:3],p[3],p[4]) for p in pairs]
                    for h,num in profile(shape).items():
                        bins[index][h]+=weight*num
            with (audit/(name+'.profile')).open() as f:
                ref=list(csv.reader(f))
            check(len(ref)==len(entries)==len(scale),name)
            for j,r in enumerate(entries):
                check(int(r['group'])==j and r['family']==name and counts[j]>0,j)
                freqs=[bins[j][h] for h in range(13)]
                check([j]+freqs==list(map(int,ref[j])),('profile',name,j))
                check(sum(freqs)==3*14*13*scale[j],'mass')
                print(name,14,j,r['signed_words'],Q(values[j][1]),counts[j],scale[j],*freqs,
                      sep=',',file=out)


def summarize(results):
    energy=Counter()
    norm=Counter()
    axis=Counter()
    weights=Counter()
    counts=Counter()
    shapes=Counter()
    with (results/'words.csv').open() as f:
        for r in csv.DictReader(f):
            x=Q(r['coefficient'])
            w=Q(r['weight'])
            check(int(r['group'])==counts[r['family']],'index')
            for t in (r['family'],'all'):
                energy[t]+=x*w
                norm[t]+=abs(x)*w
                weights[t]+=w
                counts[t]+=1
                shapes[t]+=int(r['shapes'])
                for h in range(13):
                    axis[t,h]+=Q(r['d'+str(h)])*x/3
    print('n kind shapes groups placements pressure absolute')
    for t in (*FAMILIES,'all'):
        check(sum(axis[t,h] for h in range(13))==182*energy[t],t)
        print(14,t,shapes[t],counts[t],weights[t],f'{float(energy[t]):.14g}',f'{float(norm[t]):.14g}')
    v=Q(4,3)*list(moments(6))[6]
    check(axis['all',12]==v and axis['all',11]==4*v,'outer two')
    print('x-axis response, order 12')
    for h in range(13):
        print(h,f"{float(axis['all',h]):.14g}")
    print('front formula exact',v)
    with (results/'energy.csv').open('x') as f,(results/'axis.csv').open('x') as g:
        print('n,kind,P,abs_orbit_sum',file=f)
        print('n,kind,twice_separation,static',file=g)
        for t in (*FAMILIES,'all'):
            print(14,t,energy[t],norm[t],sep=',',file=f)
            for h in range(13):
                print(12,t,h,axis[t,h],sep=',',file=g)
    with (Path(__file__).resolve().parent/'energy.csv').open() as f:
        e={int(r['n']):Q(r['P']) for r in csv.DictReader(f) if r['kind']=='all'}
    e[14]=energy['all']
    print('order 14 polynomial at one, derivatives 0,1,2')
    print(*(f'{float(sum(x*d for x,d in ((c,(1,n,n*(n-1))[j]) for n,c in e.items()))):.14g}'
            for j in range(3)))


def compare(results,journals,method,partial):
    with (results/'words.csv').open() as f:
        data={(r['family'],r['group']):(r['signed_words'],Q(r['coefficient'])) for r in csv.DictReader(f)}
    total=len(data)
    for name in FAMILIES:
        path=journals/(name+'.'+method)
        if not path.exists() and partial:
            continue
        with path.open() as f:
            for r in csv.DictReader(f):
                check(r['family']==name and r['n']=='14','id')
                check((r['signed_words'],Q(r['coefficient']))==data.pop((name,r['group'])),r)
    check(not data or partial,'incomplete comparison')
    print(method,'matched',total-len(data),'of',total)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('results',type=Path)
    p.add_argument('--gather',nargs=3,type=Path,metavar=('GEOMETRY','ROUTE','AUDIT'))
    p.add_argument('--compare',type=Path)
    p.add_argument('--method',default='marginal')
    p.add_argument('--partial',action='store_true')
    args=p.parse_args()
    if args.gather:
        gather(*args.gather,args.results)
        summarize(args.results)
    if args.compare:
        compare(args.results,args.compare,args.method,args.partial)
