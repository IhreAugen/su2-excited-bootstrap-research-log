"""Run separate stationary-slice tests. Raw data and logs stay at destination."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import argparse
import gzip
import subprocess
import time
from sample_input import make

HERE=Path(__file__).resolve().parent
# Geometry, strength, grid steps per half, spacing, outer rows,
# full sweeps per row, additional positive sweeps, score profile length.
JOBS={
    'zero':('alternating',0,8,.5,10000,4,16,1.),
    'base0':('alternating',1,8,.5,24000,4,16,1.),
    'base1':('alternating',1,8,.5,24000,4,16,1.),
    'flat0':('flat',1,8,.5,24000,4,16,1.),
    'fine0':('alternating',1,16,.25,16000,6,32,1.),
    'fine1':('alternating',1,16,.25,16000,6,32,1.),
    'finer0':('alternating',1,32,.125,8000,8,64,1.),
    'finer1':('alternating',1,32,.125,8000,8,64,1.),
    'deep0':('alternating',1,32,.25,12000,6,32,1.),
    'support0':('alternating',1,16,.25,16000,6,32,.5),
    'flat1':('flat',1,16,.25,16000,6,32,1.),
    'mix0':('alternating',1,8,.5,6000,8,128,1.),
    'mix1':('alternating',1,16,.25,6000,12,256,1.),
    'mix2':('alternating',1,32,.125,4000,20,512,1.),
    'flatmix':('flat',1,16,.25,6000,12,256,1.),
    'zeromix':('alternating',0,16,.25,4000,12,128,1.)
}


def job(tag):
    profile,r,m,h,n,outer,lag,support=JOBS[tag]
    i=list(JOBS).index(tag)
    return profile,[m,h,r,728310+i,i%2,800,n,outer,lag,support]


def run(name,root,binary):
    start=time.monotonic()
    profile,cmd=job(name)
    inp=make(3,profile,'cycle3').encode()
    raw=root/(name+'.csv.gz')
    if raw.exists():
        print('kept',name,flush=True)
        return
    partial=raw.with_suffix('.partial')
    with (root/(name+'.log')).open('x') as f,partial.open('xb') as h:
        with gzip.GzipFile(filename='',fileobj=h,mode='wb',mtime=0,compresslevel=3) as dest:
            p=subprocess.Popen(['nice','-n','10',str(binary),*map(str,cmd)],stdin=subprocess.PIPE,
                               stdout=subprocess.PIPE,stderr=f)
            p.stdin.write(inp)
            p.stdin.close()
            for j,row in enumerate(p.stdout,1):
                dest.write(row)
            if p.wait() or j!=cmd[6]:
                raise RuntimeError('failed '+name)
    partial.rename(raw)
    print(name,j,'outer rows',round(time.monotonic()-start,2),'seconds',flush=True)


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('root',type=Path)
    ap.add_argument('jobs',nargs='*')
    ap.add_argument('--workers',choices=(1,2),default=2,type=int)
    opt=ap.parse_args()
    path=opt.root.resolve()
    path.mkdir(parents=True,exist_ok=True)
    names=opt.jobs or list(JOBS)
    if len(set(names))!=len(names) or not all(name in JOBS for name in names):
        raise ValueError('jobs')
    binary=path/('sampler-'+names[0])
    subprocess.run(['clang++','-Wall','-Wextra','-O3','-std=c++17',str(HERE/'snapshot.cpp'),
                    '-o',str(binary)],check=True)
    with ThreadPoolExecutor(max_workers=opt.workers) as workers:
        list(workers.map(lambda name:run(name,path,binary),names))
