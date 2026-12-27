"""Numerical component audit; mix neither the original marks nor the heat implementation into the reference."""
from pathlib import Path
import argparse
import gzip
import itertools
import subprocess
import sys
import tempfile
import mpmath as mp

HERE=Path(__file__).resolve().parent
mp.mp.dps=100


def kernel(t,u):
    # Short times: full periodic Gaussian derivative, modulo a common factor.
    # At and above t=1/4 use the independently normalized character expansion.
    if t<mp.mpf('.25'):
        if u==0 or u==mp.pi:
            return mp.fsum((1-2*v*v/t)*mp.exp(-v*v/t) for j in range(-8,9)
                           for v in [u+2*j*mp.pi])/mp.cos(u)
        return mp.fsum(v*mp.exp(-v*v/t) for j in range(-8,9)
                       for v in [u+2*j*mp.pi])/mp.sin(u)
    def char(j):
        if not u:return j+1
        if u==mp.pi:return (j+1)*(-1)**j
        return mp.sin((j+1)*u)/mp.sin(u)
    return mp.fsum((j+1)*char(j)*mp.exp(-j*(j+2)*t/4) for j in range(90))


def check_heat(program):
    table=[]
    inputs=[]
    for t,x in itertools.product(('0.0005','0.02','0.1','0.25','0.5','0.99','1','1.00001','2','4','8'),
                                 ('0','1e-8','0.01','1.1','1.54','1.7','2.9','3.14159')):
        dt,u=map(mp.mpf,(t,x))
        odds=mp.log(kernel(dt,u)/kernel(dt,mp.pi-u))/2
        for a in ('0','.125','.5'):
            r=mp.tanh(abs(odds))
            if r==1:
                p=mp.mpf(a) if odds<0 else mp.mpf(1)
            else:
                p=1-(1-r**(1-mp.mpf(a)))/(1+mp.tanh(odds))
            table.append((odds,p))
            inputs.append(' '.join([t,x,a]))
    got=subprocess.run([str(program),'check'],input='\n'.join(inputs)+'\n',text=True,
                       capture_output=True,check=True).stdout.splitlines()
    if len(got)!=len(inputs): raise ArithmeticError('missing cases')
    for key,(j,p),out in zip(inputs,table,got):
        v,w=map(mp.mpf,out.split())
        if abs(v-j)>mp.mpf('1e-9')*(1+abs(j)) or abs(w-p)>mp.mpf('1e-9'):
            raise ArithmeticError((key,out,mp.nstr(j),mp.nstr(p)))
    print("time bias and deletion",len(table),"tolerance 1e-9 scaled / 1e-9 absolute")


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--compiler',default='clang++')
    ap.add_argument('--tiny',action='store_true',help='also require exact local stream agreement')
    args=ap.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        program=Path(tmp)/'graphs'
        subprocess.run([args.compiler,'-O3','-std=c++17','-Wall','-Wextra',
                        str(HERE/'graphs.cpp'),'-o',str(program)],check=True)
        check_heat(program)
        if args.tiny:
            subprocess.run([sys.executable,'-B',str(HERE/'run.py'),'--program',
                            str(program),tmp,'tiny'],check=True)
            for suffix in ['.csv','.log']:
                name='tiny'+suffix
                if (Path(tmp)/name).read_bytes()!=gzip.decompress((HERE/'contact_data'/(name+'.gz')).read_bytes()):
                    raise ArithmeticError((name,"PRNG/compiler or source differs"))
            print("tiny output and log byte-identical")


if __name__=='__main__':
    main()
