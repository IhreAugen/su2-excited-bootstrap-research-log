"""Reference moments by characters and convolution. No sampling kernel import."""
import argparse
from pathlib import Path
import subprocess
import tempfile
import mpmath as mp

mp.mp.dps=85
HERE=Path(__file__).resolve().parent


def bridge(d,a,b):
    # Insert chi_k just after duration a and condition on the total increment.
    def moment(a,b,k):
        def term(j):
            char=mp.sin((j+1)*d)/mp.sin(d) if d else (j+1)
            return (char*mp.exp(-j*(j+2)*b/4)*
                    sum((l+1)*mp.exp(-l*(l+2)*a/4)
                        for l in range(abs(j-k),j+k+1,2)))
        return mp.fsum(term(j) for j in range(100))
    p=moment(a,b,0)
    surv=(p*(a+b)**mp.mpf('1.5')/(2*mp.sqrt(mp.pi))*mp.exp(d*d/(a+b)-(a+b)/4)
          *(mp.sin(d)/d if d else 1))
    return [moment(a,b,1)/(2*p),moment(b,a,1)/(2*p),
            (1+moment(a,b,2)/p)/4,(1+moment(b,a,2)/p)/4,0,0,0,0],surv


def check(data):
    count=0
    worst=0.
    for line in data.splitlines():
        name,*numbers=line.split()
        vals=list(map(mp.mpf,numbers))
        if name=='bridge':
            d,a,b,N,M,*vals=vals
            target,surv=bridge(d,a,b)
            z=abs(M-N/surv)/max(1,mp.sqrt(N*max(0,1-surv))/surv)
            if z>6:raise ArithmeticError(('rejection',d,z))
            print('bridge',float(d),float(a),float(b),'accept',f'{float(N/M):.9g}',
                  'theory',f'{float(surv):.9g}','trial_z',f'{float(z):.4g}')
        elif name=='heat':
            t,*vals=vals
            q=mp.exp(-3*t/4)
            target=[q,(1+3*mp.exp(-2*t))/4,(q+mp.exp(-15*t/4))/2]
        elif name=='cloud':
            k,*vals=vals
            t=mp.mpf('.75')
            q=mp.exp(-3*t/4)
            u,v=mp.mpf('-.6'),mp.mpf('.8')
            c=4+q*u
            target=[(1+q*u)/c,q*v/c,(u+q)/c,v/c,
                    (4*q+u*(1+3*mp.exp(-2*t))/4)/c,0,0]
        else:raise ArithmeticError(name)
        if len(vals)!=2*len(target):raise ArithmeticError('width')
        zlist=[abs(float((x-y)/e)) for x,e,y in zip(vals[::2],vals[1::2],target)]
        print(name,'z',' '.join(f'{z:.4f}' for z in zlist))
        worst=max(worst,max(zlist))
        count+=len(zlist)
    if count!=71 or worst>6:raise ArithmeticError((count,worst))
    print('stationary and bridge checks',count,'max z',f'{worst:.6g}')


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--compiler',default='clang++')
    ap.add_argument('--samples',type=int,default=240000)
    ap.add_argument('--read',type=Path)
    opt=ap.parse_args()
    if opt.read:
        check(opt.read.read_text())
        return
    with tempfile.TemporaryDirectory() as tmp:
        program=Path(tmp)/'validate'
        subprocess.run([opt.compiler,'-std=c++17','-Wall','-Wextra','-O3',
                        str(HERE/'validate.cpp'),'-o',str(program)],check=True)
        check(subprocess.check_output([str(program),str(opt.samples)],text=True))


if __name__=='__main__':
    main()
