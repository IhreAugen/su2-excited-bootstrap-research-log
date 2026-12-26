"""Uncentered block archive for temporal path observables and independent free case."""
from pathlib import Path
import argparse
import hashlib
import csv
import gzip
import numpy as np
from run_probe import CASES,check,HERE
from moments import rho,local

BATCH=500
S=np.array([1,2,3,4,6,8])*.125
G=np.array([0,1,2,3,4,6,8,12,16])*.125
ETA=np.array([1,12/5,97/25])
MU=np.arange(1,4)*.75
ETA3=np.array([0,2/3,144/97])
LAGS=len(G)


def compress(directory,out):
    data={}
    index=['case,seed,rows,length,sha256,birth,death,refresh,rotation,max_walk_error']
    for name,design in CASES.items():
        L,seed,r,n,h,burn,N,warm=design
        raw=directory/(name+'.csv.gz')
        log=(directory/(name+'.log')).read_text().splitlines()
        check(log[0]==f'links {3*L**3} faces {3*L**3} T {int(n*h)} dt {h} r {r} seed {seed} Haar {warm}',
              'run parameters')
        check(log[-1].startswith(f'sweep {N+burn} '),'end')
        brute=np.array([[float(l.split()[1]),float(l.split()[-1])] for l in log if l.startswith('brute')])
        check(np.array_equal(brute[:,0]*h,S) and brute[:,1].max()<=1.e-11,'paths')
        with gzip.open(raw,'rt') as stream:x=np.loadtxt(stream,delimiter=',')
        check(x.shape==(N,521) and np.isfinite(x).all() and np.max(abs(x[:,1:]))<=1.0000000001,'input')
        check(np.array_equal(x[:,0],np.arange(1,N+1)),'order')
        check(N%BATCH==0,'batch')
        data[name]=x[:,1:].reshape(N//BATCH,BATCH,-1).mean(axis=1)
        index.append(','.join(map(str,[name,seed,N,raw.stat().st_size,
                     hashlib.sha256(raw.read_bytes()).hexdigest(),*log[-1].split()[6::2],brute[:,1].max()])))
    out.mkdir(exist_ok=True,parents=True)
    with (out/'probe_batches.npz').open('xb') as h:np.savez_compressed(h,**data)
    with (out/'probe_chains.csv').open('x') as h:h.write('\n'.join(index)+'\n')


def compute(x,L,r):
    """Use the final axis for the observables, including the leave-one-out rows."""
    N=3*L**3
    w=x[...,0]
    y=x[...,10:].reshape(*x.shape[:-1],len(S),85)
    a=y[...,:76].reshape(*x.shape[:-1],len(S),4,19)
    c=a[...,0]
    # Plane-averaged xyz differs from the local xyz connected function.
    corr=N*(a[...,1:10]-c[...,None]*w[...,None,None,None])
    auto=N*(a[...,10:]-c[...,None]**2)
    signal=y[...,76:]-c[...,3,None]**2
    scale=2/(S[:,None]**2*ETA)
    kest=(c[...,:3]-np.exp(-S[:,None]*MU))*scale
    # A diagnostic using the *vacuum* slope, neglecting finite-circle charges.
    shift=1-S[:,None]*(3*MU-np.arange(1,4)+ETA3)/3
    corrected=(kest[...,0:2,:]+.5*r*S[0:2,None]*w[...,None,None])/shift[0:2]
    vv=N*(x[...,1:10]-w[...,None]**2)
    a=(3*MU-np.arange(1,4)+ETA3)/3+.5
    cm=scale*np.exp(S[:,None]*a)
    delta={}
    for q,values,delay,power in [('mixed',corr,S/2,1),('auto',auto,S,2)]:
        for i,lag in enumerate(delay):
            if lag not in G:continue
            # Subtract the largest available second lag g' with g'+delay <= 1.
            matches=[(j,list(G).index(g+lag)) for j,g in enumerate(G)
                     if 0<g and g+lag<=1 and g+lag in G]
            if not matches:continue
            j,l=matches[-1]
            A=cm[i]**power*(values[...,i,:3,0]-values[...,i,:3,j])
            B=r**power*(vv[...,list(G).index(lag)]-vv[...,l])
            tag='%s s=%g g2=%g'%(q,S[i],G[j])
            delta[tag]=np.concatenate((B[...,None],A,A-B[...,None]),axis=-1)
    return dict(w=w,VV=vv,c=c,k=kest,corrected=corrected,mid0=corr[...,:3,0]*cm,**delta,
                mix=corr,auto=auto,local=signal,
                mix0=corr[...,:3,0]*scale,auto0=auto[...,:3,0]*scale**2)


def jack(data,L,r,group=1):
    m=data.reshape(-1,group,data.shape[1]).mean(axis=1)
    n=len(m)
    check(n>=4,'few batches')
    tot=m.sum(axis=0)
    v=compute(tot/n,L,r)
    loo=compute((tot-m)/(n-1),L,r)
    return v,{k:y.std(axis=0,ddof=1)*(n-1)/np.sqrt(n) for k,y in loo.items()}


def fmt(x,e):
    return ' '.join('%.8f(%.8f)'%(a,b) for a,b in zip(np.ravel(x),np.ravel(e)))


def show(data,label,L,r,T,detail):
    v,e=jack(data,L,r)
    print(label,'L',L,'T',T,'r',r,'rows',BATCH*len(data))
    print('W',fmt(v['w'],e['w']))
    print('VV',fmt(v['VV'],e['VV']))
    for tag in ['c','k','corrected','mix0','mid0','auto0','local']:
        for s,y,z in zip(S,v[tag],e[tag]):
            if detail or s in [.125,.5]:
                print(tag,s,fmt(y,z))
    print('differences: magnetic paths[1:3] residuals[1:3]')
    for tag in v:
        if ' g2=' in tag:print(tag,fmt(v[tag],e[tag]))
    if detail:
        for tag in ['mix','auto']:
            for s,y,z in zip(S,v[tag],e[tag]):
                for kind,row,err in zip(('one','two','three','xyz'),y,z):
                    print(tag,s,kind,fmt(row,err))
    if not r:
        expect=np.array([[rho(s,T)**n for n in (1,2,3,3)] for s in S])
        free_signal=np.array([[local(3,s,g,T) for g in G] for s in S])
        free={'w':0.,'VV':np.array([rho(g,T)**4/4 for g in G]),
              'c':expect,'mix':0.,'local':free_signal}
        for k,y in free.items():
            z=(v[k]-y)/e[k]
            i=np.argmax(abs(z))
            print('free',k,'total',z.size,'max-index',tuple(map(int,np.unravel_index(i,np.shape(z)))),
                  'signed-z %.5f rms-z %.5f'%(z.flat[i],np.sqrt(np.mean(z**2))))
    for group in [1,2,4,8]:
        if len(data)%(2*group)==0 and len(data)>=8*group:
            _,err=jack(data,L,r,group)
            print(group*BATCH,'SE w VV0 k(.125) mix0(.375) xyz(.5,g=0)',
                  ' '.join('%.8g'%x for x in [err['w'],err['VV'][0],*err['k'][0],
                                             *err['mix0'][2],err['local'][3,0]]))


def analyze(out):
    with (out/'probe_chains.csv').open() as handle: rows=list(csv.DictReader(handle))
    with np.load(out/'probe_batches.npz',allow_pickle=False) as handle:data=dict(handle)
    check([r['case'] for r in rows]==list(CASES)==list(data),'archive')
    print('Scales',list(map(float,S)),'gaps',list(map(float,G)),'delete-500 SE')
    print('c/mix/auto order NB1 NB2 NB3 xyz. k and mix0/auto0 use NB1 NB2 NB3.')
    for row in rows:
        name=row['case']
        L,seed,r,n,h,_,N,_=CASES[name]
        check(int(row['seed'])==seed and int(row['rows'])==N==len(data[name])*BATCH,'index')
        show(data[name],name,L,r,n*h,not r)
    a,b=CASES['open0'],CASES['open1']
    check(a[:1]+a[2:-1]==b[:1]+b[2:-1] and a[1]!=b[1],'pool')
    show(np.vstack((data['open0'],data['open1'])),'open combined',a[0],a[2],a[3]*a[4],True)


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--raw',type=Path)
    ap.add_argument('--out',type=Path,default=HERE)
    args=ap.parse_args()
    if args.raw:compress(args.raw,args.out)
    analyze(args.out)
