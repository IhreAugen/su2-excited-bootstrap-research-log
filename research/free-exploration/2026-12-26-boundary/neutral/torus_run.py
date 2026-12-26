"""Continuous-time Wilson planes on a uniform cubic torus."""
import argparse
from collections import Counter
from gzip import GzipFile
from itertools import product
from pathlib import Path
from subprocess import Popen,PIPE,run
from time import monotonic

HERE=Path(__file__).resolve().parent
# L, r, T, sampling interval, burn-in and rows. No spatial boundary.
JOBS={
    'free6':(6,0,12,.5,500,8000),
    'six0':(6,1,12,.5,2000,32000),
    'six1':(6,1,12,.5,2000,32000),
    'long0':(6,1,24,.5,2000,20000),
    'long1':(6,1,24,.5,2000,20000),
    'eight0':(8,1,12,.5,2000,24000),
    'eight1':(8,1,12,.5,2000,24000),
    'fine6':(6,1,12,.25,2000,24000),
    'free6b':(6,0,12,.5,1000,40000),
}


def check(ok,msg):
    if not ok:raise ArithmeticError(msg)


def faces(L):
    # Order by normal, plane position, tangential pair.
    def step(x,a):
        return tuple((t+(i==a))%L for i,t in enumerate(x))
    ids={(x,a):3*idx+a+1 for idx,x in enumerate(product(range(L),repeat=3))
         for a in range(3)}
    for k in range(3):
        a,b=(k+1)%3,(k+2)%3
        for s,u,v in product(range(L),repeat=3):
            x=[0]*3
            x[k],x[a],x[b]=s,u,v
            x=tuple(x)
            yield ids[x,a],ids[step(x,a),b],-ids[step(x,b),a],-ids[x,b]


def geometry(L):
    p=list(faces(L))
    n=3*L**3
    check(len(set(p))==len(p)==n,'face count')
    check(Counter(e for f in p for e in f)==Counter({k:2 for i in range(1,n+1) for k in (i,-i)}),
          'incidence')
    adj=set()
    for face in p:
        def source(e):
            y,a=divmod(abs(e)-1,3)
            q=[y//L**2,y//L%L,y%L]
            if e<0:q[a]=(q[a]+1)%L
            return tuple(q)
        check(all(source(-e)==source(f) for e,f in zip(face,face[1:]+face[:1])),'continuity')
        for i,j in product(map(abs,face),repeat=2):
            if i<j:
                check((i,j) not in adj,'edge pair')
                adj.add((i,j))
    return (f'{n} {n} 0 0\n'+''.join('1 4 '+' '.join(map(str,f))+'\n' for f in p)).encode()


def job(name):
    i=list(JOBS).index(name)
    L,r,T,h,b,n=JOBS[name]
    return [L,711275+i,r,int(T/h),h,b,n,i%2]


def start(root,binary,name):
    path=root/(name+'.csv.gz')
    if path.exists():
        print('kept',name,flush=True)
        return
    args=job(name)
    t=monotonic()
    tmp=path.with_suffix('.partial')
    with (root/(name+'.log')).open('x') as log,tmp.open('xb') as h:
        with GzipFile(filename='',fileobj=h,mode='wb',mtime=0,compresslevel=3) as out:
            p=Popen(['nice','-n','16',str(binary),*map(str,args)],stdin=PIPE,stdout=PIPE,stderr=log)
            p.stdin.write(geometry(args[0]))
            p.stdin.close()
            count=0
            for line in p.stdout:
                out.write(line)
                count+=1
            check(p.wait()==0 and count==args[6],'torus sampler')
    tmp.rename(path)
    print(name,'rows',count,'seconds',round(monotonic()-t,1),flush=True)


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('root',type=Path)
    ap.add_argument('cases',nargs='*')
    opt=ap.parse_args()
    names=opt.cases or list(JOBS)
    path=opt.root.resolve()
    path.mkdir(exist_ok=True,parents=True)
    binary=path/('sampler-'+names[0])
    run(['clang++','-std=c++17','-O3','-Wall','-Wextra',str(HERE/'torus.cpp'),'-o',str(binary)],check=True)
    for name in names:
        start(path,binary,name)
