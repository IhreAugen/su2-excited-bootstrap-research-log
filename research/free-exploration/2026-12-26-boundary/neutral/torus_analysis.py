"""Plane correlations. Event factorial cumulants and mixed moments avoid grid bias."""
from pathlib import Path
import argparse
import hashlib
import csv
import gzip
import numpy as np
from torus_run import job,JOBS,HERE,check

BATCH=500


def compress(directory,out,names):
    stats={}
    t=['case,seed,rows,length,sha256,birth,death,refresh,rotation']
    for name in names:
        L,seed,r,n,h,burn,N,warm=job(name)
        raw=directory/(name+'.csv.gz')
        log=(directory/(name+'.log')).read_text().splitlines()
        check(f'seed {seed} Haar {warm}' in log[0] and
              f'links {3*L**3} faces {3*L**3} ' in log[0],'parameters')
        check(log[-1].startswith(f'sweep {N+burn} '),'end')
        with gzip.open(raw,'rt') as stream: x=np.loadtxt(stream,delimiter=',')
        check(x.shape==(N,3+6*L+L//2) and np.isfinite(x).all(),'shape')
        check(np.array_equal(x[:,0],np.arange(1,N+1)),'sweep order')
        w=x[:,2:2+3*L].reshape(N,3,L)
        count=x[:,2+3*L:2+6*L].reshape(N,3,L)
        check(np.allclose(count*L*L,np.rint(count*L*L),rtol=0,atol=1.e-9),'integral events')
        check(np.max(np.abs(w))<=1 and np.min(count)>=0,'ranges')
        count=np.rint(count*L*L)/L**2
        M=lambda y:y.mean(axis=(1,2))
        W,C=M(w),M(count)
        # All stored numbers are uncentered averages. Center after resampling.
        data=[x[:,1],W,C,W*W,W*C,C*C]
        corr=lambda a,b,d:M(a*np.roll(b,d,axis=2))
        for d in range(1+L//2):
            data.extend([x[:,2+6*L+d],corr(w,w,d),
                         .5*(corr(w,count,d)+corr(count,w,d)),corr(count,count,d)])
        m=np.column_stack(data)
        check(N%(2*BATCH)==0,'batch size')
        stats[name]=m.reshape(N//BATCH,BATCH,-1).mean(axis=1)
        t.append(','.join(map(str,[name,seed,N,raw.stat().st_size,
                         hashlib.sha256(raw.read_bytes()).hexdigest(),*log[-1].split()[6::2]])))
    out.mkdir(exist_ok=True,parents=True)
    with (out/'torus_batches.npz').open('xb') as h:np.savez_compressed(h,**stats)
    with (out/'torus_chains.csv').open('x') as h:h.write('\n'.join(t)+'\n')


def orient(series,L):
    # The zero spatial frequency sum at fixed orientation includes both signs
    # of the displacement, except d=0 and d=L/2.
    return 2*series.sum()-series[0]-series[-1]*(L%2==0)


def compute(x,design):
    L,r,T,h,burn,N=design
    z,w,c,ww,wc,cc=x[:6]
    y=x[6:].reshape(-1,4)
    eq=L**2*(y[:,0]-w*w)
    grid=T*L**2*(y[:,1]-w*w)
    gx=T*3*L**3*(ww-w*w)
    if not r:
        check(c==0,'no events')
        return np.r_[z,w,gx,eq,grid]
    mixed=L**2/r*(y[:,2]-w*c)
    event=L**2/(T*r**2)*(y[:,3]-c*c)
    event[0]-=c/(T*r**2)
    mx=3*L**3/r*(wc-w*c)
    ex=(3*L**3*(cc-c*c)-c)/(r*r*T)
    check(min(grid[0],eq[0],mixed[0],event[0])>0,'diagnostic diagonal')
    # Mixed column is unbiased in the continuum-time target prior to MC centering.
    direction=np.array([orient(col,L) for col in [grid,mixed,event]])
    cross=(np.array([gx,mx,ex])-direction)/2
    return np.r_[z,w,c/(r*T)-1,w+1-c/(r*T),gx,mx,ex,gx-mx,mx-ex,eq,grid,mixed,event,
                 grid-mixed,mixed-event,eq[1:]/eq[0],grid[1:]/grid[0],mixed[1:]/mixed[0],
                 event[1:]/event[0],direction,cross,direction-cross]


def jack(x,design):
    n=len(x)
    check(n>=4,'few batches')
    total=x.sum(0)
    theta=compute(total/n,design)
    loo=np.array([compute((total-y)/(n-1),design) for y in x])
    se=np.std(loo,axis=0,ddof=1)*(n-1)/np.sqrt(n)
    return theta,se


def fmt(x,y):
    return ' '.join('%.7f(%.7f)'%(a,b) for a,b in zip(x,y))


def show(data,name,design):
    L,r,T,h,burn,N=design
    d=1+L//2
    print(name,'L',L,'T',T,'r',r,'h',h,'rows',len(data)*BATCH)
    v,e=jack(data,design)
    if not r:
        print('second mean global-grid',fmt(v[:3],e[:3]))
        print('equal',fmt(v[3:3+d],e[3:3+d]))
        print('grid',fmt(v[3+d:],e[3+d:]))
        return
    print('second mean mean-from-events difference',fmt(v[:4],e[:4]))
    print('global grid mixed event grid-mixed mixed-event',fmt(v[4:9],e[4:9]))
    i=9
    for tag in ['equal','grid','mixed','event','grid-mixed','mixed-event',
                'rho-equal','rho-grid','rho-mixed','rho-event']:
        j=i+d-int(tag.startswith('rho'))
        print(tag,fmt(v[i:j],e[i:j]))
        i=j
    for tag in ['one-orientation','cross-orientation','anisotropy']:
        print(tag,'grid mixed event',fmt(v[i:i+3],e[i:i+3]))
        i+=3
    check(i==len(v),'layout')
    pick=[1,5,9+2*d,9+8*d-2]
    for n in [2,4,8]:
        if len(data)%n==0 and len(data)>=n*5:
            chunks=data.reshape(-1,n,data.shape[1]).mean(1)
            _,er=jack(chunks,design)
            print(n*BATCH,'SE mean global mixed0 rho1',fmt(v[pick],er[pick]))


def analyze(out):
    with (out/'torus_chains.csv').open() as stream:
        rows=list(csv.DictReader(stream))
    with np.load(out/'torus_batches.npz',allow_pickle=False) as h:
        data=dict(h)
    check([c['case'] for c in rows]==list(data),'archive labels')
    print('All spatial directions pooled. Delete-500 jackknife SE in parentheses.')
    for row in rows:
        name=row['case']
        check(int(row['seed'])==job(name)[1] and int(row['rows'])==len(data[name])*BATCH,'index')
        show(data[name],name,JOBS[name])
    for prefix in ('six','long','eight'):
        a,b=prefix+'0',prefix+'1'
        if a in data and b in data:
            check(JOBS[a]==JOBS[b] and job(a)[1]!=job(b)[1],'pooling')
            show(np.vstack((data[a],data[b])),prefix+' combined',JOBS[a])


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--raw',type=Path)
    ap.add_argument('--out',type=Path,default=HERE)
    ap.add_argument('cases',nargs='*')
    arg=ap.parse_args()
    if arg.raw:compress(arg.raw,arg.out,arg.cases or list(JOBS))
    analyze(arg.out)
