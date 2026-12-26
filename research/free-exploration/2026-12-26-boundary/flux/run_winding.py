"""Independent seeds for the winding-line correlation on the uniform torus."""
from pathlib import Path
import argparse
from subprocess import Popen,PIPE,run
from gzip import GzipFile
from time import monotonic
import sys

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'neutral'))
from torus_run import geometry,check

# L, seed, coupling, grid points, dt, burn-in, retained, Haar start.
CASES={
    'six0':(6,362810,1,96,.125,3000,20000,0),
    'six1':(6,362811,1,96,.125,3000,20000,1),
    'seven0':(7,362812,1,96,.125,3000,16000,0),
    'seven1':(7,362813,1,96,.125,3000,16000,1),
    'eight0':(8,362814,1,96,.125,3000,16000,0),
    'eight1':(8,362815,1,96,.125,3000,16000,1),
    'ten0':(10,362816,1,96,.125,3000,12000,0),
    'ten1':(10,362817,1,96,.125,3000,12000,1),
    'free':(6,362818,0,96,.125,2000,12000,1),
    'long':(6,362819,1,192,.125,4000,16000,0),
}


def generate(root,binary,name):
    current=CASES[name]
    t=monotonic()
    path=root/(name+'.csv.gz')
    if path.exists():
        print('kept',name,flush=True)
        return
    tmp=path.with_suffix('.partial')
    count=0
    with (root/(name+'.log')).open('xb') as log,tmp.open('xb') as h:
        cmd=['nice','-n','18',str(binary)]+list(map(str,current))
        with GzipFile(filename='',fileobj=h,mode='wb',mtime=0,compresslevel=2) as out:
            p=Popen(cmd,stdin=PIPE,stdout=PIPE,stderr=log)
            p.stdin.write(geometry(current[0]))
            p.stdin.close()
            for row in p.stdout:
                out.write(row)
                count+=1
            check(p.wait()==0 and count==current[6],'winding sampler')
    tmp.rename(path)
    print(name,count,'seconds',round(monotonic()-t,1),flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('root',type=Path)
    parser.add_argument('cases',nargs='*')
    args=parser.parse_args()
    root=args.root.resolve()
    root.mkdir(exist_ok=True,parents=True)
    names=args.cases or list(CASES)
    binary=root/('lines-'+names[0])
    run(['clang++','-std=c++17','-O3','-Wall','-Wextra',str(HERE/'winding.cpp'),
           '-o',str(binary)],check=True)
    for k in names:generate(root,binary,k)
