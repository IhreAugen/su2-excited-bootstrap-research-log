"""Continuous-time conditional copies. Rebuild or use an explicitly supplied executable."""
import argparse
from pathlib import Path
from subprocess import Popen,PIPE,run
import sys
import tempfile
import time

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'neutral'))
from torus_run import geometry

# L, seed, r, time, anchor spacing, burn, records, Haar start, stride, h_max,
# number of translated normal layers, number of particles, renew marks.
CASES={}
for L,count in [(6,2304),(8,1536),(10,1152),(12,864),(16,576)]:
    for index,tag in enumerate('ab'):
        CASES[str(L)+tag]=(L,167290+2*L+index,1,8,.5,1200,count,index,6,64,2,8,1)
CASES.update({
    'free6':(6,157201,0,8,.5,500,1152,1,4,32,2,8,1),
    'free12':(12,157203,0,8,.5,500,576,0,4,32,2,8,1),
    'deep6':(6,157205,1,8,.5,1200,1152,1,8,128,2,8,1),
    'deep10':(10,157206,1,8,.5,1200,768,0,8,128,2,8,1),
    'long6':(6,157207,1,16,.5,1200,1152,1,8,64,2,8,1),
    'fine6':(6,157208,1,8,.25,1200,1152,0,8,64,2,8,1),
    'fixed6':(6,157209,1,8,.5,1200,1152,0,8,64,2,8,0),
    'more6':(6,157210,1,8,.5,1200,1152,1,8,32,2,16,1),
})
PILOTS={
    'pilot':(6,8934611,1,8,.5,100,40,0,4,32,2),
    'slow':(6,8934622,1,8,.5,300,50,1,4,256,1),
    'fast0':(6,8934622,1,8,.5,300,50,1,4,8,1,6,0),
    'fast1':(6,8934622,1,8,.5,300,50,1,4,8,1,6,1),
    'long':(6,8934611,1,8,.5,100,40,0,4,64,2,8,1),
    'short':(6,12320,1,8,.5,1,4,1,1,2,1,4,1),
}


def start(program,folder,name):
    args=list((CASES|PILOTS)[name])
    args[3]=int(args[3]/args[4])
    tag=folder/(name+'.csv')
    tmp=folder/(name+'.partial')
    now=time.monotonic()
    print('start',name,*args,flush=True)
    data=geometry(args[0])
    with tmp.open('xb') as out,(folder/(name+'.log')).open('xb') as log:
        p=Popen([str(program),*map(str,args)],stdin=PIPE,stdout=out,stderr=log)
        p.communicate(input=data)
        if p.returncode:raise RuntimeError((name,p.returncode))
    with tmp.open('rb') as f:
        if sum(1 for _ in f)!=1+args[6]*(1+args[9].bit_length()):
            raise ArithmeticError('record count')
    if tag.exists():raise FileExistsError(tag)
    tmp.rename(tag)
    print('completed',name,'wall_seconds',round(time.monotonic()-now,2),flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--compiler',default='clang++')
    parser.add_argument('--program',type=Path)
    parser.add_argument('folder',type=Path)
    parser.add_argument('cases',nargs='+',choices=sorted(CASES|PILOTS))
    args=parser.parse_args()
    args.folder.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory() as tmp:
        if args.program:program=args.program.resolve()
        else:
            program=Path(tmp)/'copies'
            run([args.compiler,'-std=c++17','-O3','-Wall','-Wextra',str(HERE/'copies.cpp'),
                 '-o',str(program)],check=True)
        for case in args.cases:start(program,args.folder,case)


if __name__=='__main__':
    main()
