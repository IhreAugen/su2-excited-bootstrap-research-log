"""Continuous-time response runs, distinct from the Strang grid experiments."""
from pathlib import Path
from time import monotonic
import argparse
import subprocess
import gzip
from event_input import make

HERE=Path(__file__).resolve().parent
# Geometries and half lengths for cofinal tests; anchor step never truncates V.
JOBS={
    'zero':(3,'alternating','cycle3',0,4,.5,16000),
    'main0':(3,'alternating','cycle3',1,4,.5,40000),
    'main1':(3,'alternating','cycle3',1,4,.5,40000),
    'mesh':(3,'alternating','cycle3',1,4,.25,24000),
    'flat':(3,'flat','cycle3',1,4,.5,32000),
    'long':(3,'alternating','cycle3',1,8,.5,32000),
    'weak':(3,'alternating','cycle3',.5,4,.5,24000),
    'large':(4,'alternating','corner',1,4,.5,36000),
    'corner':(3,'alternating','corner',1,4,.5,32000),
}


# The additional samples are kept apart from the original two-chain pool.
# A nearer X plane and variations of the boundary/direction test sensitivity.
EXTRA={
    'near0':(3,'alternating','cycle3',1,4,.5,60000,'flat',1),
    'near1':(3,'alternating','cycle3',1,4,.5,60000,'flat',1),
    'rim':(3,'alternating','all',1,4,.5,50000,'flat',2),
    'field':(3,'alternating','cycle3',1,4,.5,40000,'flux',2),
    'near4':(4,'alternating','corner',1,4,.5,36000,'flat',1),
}


# Periodic indexing is not used in these conditional boxes. Width s is
# assigned to the three odd layers, width 1 to each of the two tests.
THIN={
    's2edge':(2,2,40000),
    's4edge0':(4,4,40000),
    's4edge1':(4,4,40000),
    's4mid0':(4,6,40000),
    's4mid1':(4,6,40000),
}


def job(name):
    if name in THIN:
        s,depth,n=THIN[name]
        i=list(THIN).index(name)
        return (s,depth),[614931+i,1,16,.5,1500,n,i%2,3]
    if name in EXTRA:
        n,profile,probe,r,T,h,rows,bc,depth=EXTRA[name]
        i=list(EXTRA).index(name)
        return (n,profile,probe,bc,depth),[413471+i,r,int(2*T/h),h,1500,rows,i%2,3]
    n,profile,probe,r,T,h,rows=JOBS[name]
    i=list(JOBS).index(name)
    return (n,profile,probe),[941231+i,r,int(2*T/h),h,1500,rows,i%2,3]


def run(root,name,exe):
    start=monotonic()
    path=root/(name+'.csv.gz')
    if path.exists():
        print('kept',name,flush=True)
        return
    target=path.with_suffix('.partial')
    info,args=job(name)
    if name in THIN:
        from thin_input import inputs
        inp,labels=inputs(*info)
    else:
        inp,labels=make(*info)
    with (root/(name+'.log')).open('x') as log,target.open('xb') as data:
        print('columns',*labels,file=log,flush=True)
        with gzip.GzipFile(filename='',fileobj=data,mode='wb',mtime=0,compresslevel=3) as out:
            task=subprocess.Popen(['nice','-n','12',str(exe),*map(str,args)],
                                  stdin=subprocess.PIPE,stdout=subprocess.PIPE,stderr=log)
            task.stdin.write(inp)
            task.stdin.close()
            count=0
            for line in task.stdout:
                out.write(line)
                count+=1
            if task.wait() or count!=args[5]:
                raise RuntimeError('failed '+name)
    target.rename(path)
    print(name,count,'sweeps',round(monotonic()-start,1),'seconds',flush=True)


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('root',type=Path)
    ap.add_argument('cases',nargs='*')
    opt=ap.parse_args()
    root=opt.root.resolve()
    root.mkdir(parents=True,exist_ok=True)
    names=opt.cases or list(JOBS)
    exe=root/('sampler-'+names[0])
    subprocess.run(['clang++','-std=c++17','-Wall','-Wextra','-O3',
                    str(HERE.parent/'paths'/'path_mc.cpp'),'-o',str(exe)],check=True)
    for name in names:
        run(root,name,exe)
