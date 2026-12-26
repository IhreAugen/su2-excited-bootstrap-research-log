"""Build the path kernels in a temporary directory and run small independent checks."""
import argparse
import hashlib
from pathlib import Path
import subprocess
import sys
import tempfile
from shape import build
from run_corners import corner_labels

HERE=Path(__file__).resolve().parent
TESTS=HERE.parent/'innovations'
sys.path.insert(0,str(TESTS))
sys.path.insert(0,str(HERE.parent/'neutral'))
from event_input import make
from sample_input import make as grid_input
from torus_run import geometry


def invoke(binary,args,data):
    p=subprocess.run([str(binary),*map(str,args)],input=data,capture_output=True)
    if p.returncode:
        raise RuntimeError(p.stderr.decode())
    return p.stdout,p.stderr


def run(folder,opt):
    def compile_file(source,name):
        dest=folder/name
        subprocess.run([opt.compiler,'-std=c++17','-O3','-Wall','-Wextra','-I',str(HERE),
                        str(source),'-o',str(dest)],check=True)
        return dest
    path=compile_file(HERE/'path_mc.cpp','path')
    old=compile_file(opt.previous,'previous') if opt.previous else None
    cases=[(shape,-1,build(shape).encode()) for shape in ('pair','flat-3','flux-3')]
    cases.extend(('flat-3',n,(build('flat-3')+corner_labels('flat-3')).encode()) for n in (0,1,2))
    probe=make(3,'alternating','cycle3')[0]
    cases.append(('conditional',3,probe))
    for i,(label,mode,input_bytes) in enumerate(cases):
        args=[92160+i,1,16,.5,3,12,i%2]+([mode] if mode>=0 else [])
        data,log=invoke(path,args,input_bytes)
        if len(data.splitlines())!=12+int(mode!=3):
            raise ArithmeticError((label,mode))
        if old and (data,log)!=invoke(old,args,input_bytes):
            raise ArithmeticError(('path regression',label,mode))
        print(label,mode,'digest',hashlib.sha256(data+log).hexdigest(),flush=True)
    if old:
        print('all stdout and stderr byte-identical to the supplied earlier source')
    score=compile_file(TESTS/'score_check.cpp','score')
    for data in (probe,make(3,'flat','cycle3')[0],make(4,'alternating','corner')[0]):
        print(invoke(score,[],data)[0].decode().strip())
    grid=compile_file(TESTS/'snapshot.cpp','snapshot')
    print(invoke(grid,[8,.5,1,9103,1,0,-1,1,4,1],grid_input(3,'alternating','cycle3').encode())[0].decode().strip())
    winding=compile_file(HERE.parent/'flux'/'winding.cpp','winding')
    data,log=invoke(winding,[6,95203,1,64,.125,1,2,0],geometry(6))
    if len(data.splitlines())!=2 or b'all circular lags checked' not in log:
        raise ArithmeticError('winding validation')
    print('circular lags and impulses passed')
    if opt.heat:
        subprocess.run([sys.executable,'-BO',str(HERE/'crosscheck.py'),str(path)],check=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--compiler',default='clang++')
    parser.add_argument('--previous',type=Path,help='optional earlier version of path_mc.cpp')
    parser.add_argument('--heat',action='store_true',help='also run crosscheck.py (NumPy, SciPy and mpmath)')
    with tempfile.TemporaryDirectory() as name:
        run(Path(name),parser.parse_args())
