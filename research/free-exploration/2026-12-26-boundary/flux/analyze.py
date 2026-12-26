"""Archive and analyze Wilson-line correlators on unprojected time circles."""
import argparse
import csv
import gzip
import hashlib
from math import fsum, exp
from pathlib import Path
import numpy as np
from run_winding import HERE, CASES, check

BATCH = 500
D = np.array([0,1,2,3,4,5,6,7,8,10,12,16,20,24,32])
COLS = ('PP','PB','BB','PN','HH','HA','AA','adj')
TIMES = D/8


def compress(root,out,names):
    data = {}
    index = ['case,seed,rows,length,sha256,birth,death,refresh,rotation,walk_error']
    for name in names:
        L,seed,r,n,h,burn,N,warm = CASES[name]
        raw = root/(name+'.csv.gz')
        log = (root/(name+'.log')).read_text().splitlines()
        check(log[0] == f'links {3*L**3} faces {3*L**3} T {int(n*h)} dt {h} r {r} seed {seed} Haar {warm}', 'run parameters')
        check(log[-1].startswith(f'sweep {N+burn} '), 'end')
        sample, = [l.split() for l in log if l.startswith('explicit')]
        check(int(sample[5]) == 3*L*L*(4*L+1) and float(sample[-1]) <= 1.e-12,'walk')
        with gzip.open(raw,'rt') as stream:
            x = np.loadtxt(stream, delimiter=',')
        check(x.shape==(N,5+len(COLS)*len(D)) and np.isfinite(x).all(), 'shape')
        check(np.array_equal(x[:,0],np.arange(1,N+1)), 'order')
        z = x[:,5:].reshape(N,-1,len(COLS))
        check(np.max(abs(x[:,1:5]))<=1.00000001 and
              np.max(abs(z[:,:,[0,1,2,3,7]]))<=1.00000001, 'local bound')
        check(np.max(abs(z[:,:,[4,5,6]])) <= L*L+1.e-8, 'sum bound')
        check(np.max(abs((4*z[:,0,0]-1)/3-x[:,4]))<2.e-12, 'spin one')
        for a,b,c in [(0,1,2),(4,5,6)]:
            check(np.all(z[:,:,a]<=z[:,0:1,a]+1.e-12) and
                  np.all(z[:,:,c]<=z[:,0:1,c]+1.e-12), 'autocorrelation')
            check(np.all(z[:,:,b]**2<=z[:,0:1,a]*z[:,0:1,c]+1.e-12), 'mixed')
        check(N % BATCH == 0,'batch')
        data[name] = x[:,1:].reshape(N//BATCH,BATCH,-1).mean(axis=1)
        index.append(','.join(map(str,[name,seed,N,raw.stat().st_size,
                    hashlib.sha256(raw.read_bytes()).hexdigest(),*log[-1].split()[6::2],sample[-1]])))
    out.mkdir(exist_ok=True,parents=True)
    with (out/'winding_batches.npz').open('xb') as f:
        np.savez_compressed(f,**data)
    with (out/'winding_chains.csv').open('x') as f:
        f.write('\n'.join(index)+'\n')


def coeff(t,T,j,K=24):
    # The SU(2) index is twice the spin. A free thermal circle is not a
    # vacuum two-point function; sum the trace at both arcs.
    C = lambda n:n*(n+2)/4
    Z = fsum((n+1)**2*exp(-T*C(n)) for n in range(K))
    v = fsum((n+1)*(m+1)*exp(-t*C(n)-(T-t)*C(m))
             for m in range(K) for n in range(abs(m-j),m+j+1,2))
    return v/(Z*(j+1))


def free(L,T):
    c = np.array([coeff(t,T,1) for t in TIMES])
    a = np.array([coeff(t,T,2) for t in TIMES])
    p, b = c**L/4,c**(L+2)/(16*L)
    z = np.zeros_like(p)
    return np.stack([p,z,b,z,p,z,b,a**L/9],axis=1)


def matrix_metrics(G,offset):
    # Largest eigenvalue of C(t)v = lambda C(0)v. Only adjacent lags
    # within the first half unit enter the reported slopes.
    p,q,b = (G[...,:5,offset+j] for j in range(3))
    p0,q0,b0 = p[...,:1],q[...,:1],b[...,:1]
    det0 = p0*b0-q0*q0
    check(np.all(det0>0) and np.all(p>0), 'initial block')
    trace = (p*b0+b*p0-2*q*q0)/det0
    det = (p*b-q*q)/det0
    disc = trace*trace-4*det
    check(np.min(disc)>=-1.e-12,'real roots')
    top = (trace+np.sqrt(np.maximum(0.,disc)))/2
    top[...,0] = 1.
    check(np.all(top>0),'positive leading roots')
    return -8*np.diff(np.log(p),axis=-1),-np.log(top[...,1:])/TIMES[1:5]


def compute(x,L):
    G = x[...,4:].reshape(*x.shape[:-1],len(D),len(COLS))
    local,low = matrix_metrics(G,0)
    summed,slow = matrix_metrics(G,4)
    q = G[...,0,0]
    slope = L*(1-q)/4
    return dict(means=x[...,:4],raw=G,initial=np.stack((slope/q,slope/G[...,0,4]),axis=-1),
                logP=local,logH=summed,optP=low,optH=slow,
                neighbor=G[...,:5,3]/G[...,:5,0],
                enhancement=G[...,:5,4]/G[...,:5,0])


def jack(data,L,size=1):
    x = data.reshape(-1,size,data.shape[1]).mean(axis=1)
    m = len(x)
    check(m>=4,'jackknife')
    v = compute(x.mean(axis=0),L)
    deleted = compute((x.sum(axis=0)-x)/(m-1),L)
    return v,{key:val.std(axis=0,ddof=1)*(m-1)/np.sqrt(m) for key,val in deleted.items()}


def fmt(v,e):
    return ' '.join('%.8f(%.8f)'%(x,y) for x,y in zip(np.ravel(v),np.ravel(e)))


def show(label,x,L,T,r,detail):
    v,e = jack(x,L)
    print(label, 'L', L, 'T',T,'r',r,'sweeps',BATCH*len(x))
    for k in ['means','initial','logP','logH','optP','optH','neighbor','enhancement']:
        print(k,fmt(v[k],e[k]))
    if detail:
        print('t',*COLS)
        for t,y,s in zip(TIMES,v['raw'],e['raw']):
            print(t,fmt(y,s))
    if not r:
        test = free(L,T)
        z = (v['raw']-test)/e['raw']
        for j,c in enumerate(COLS):
            i = np.argmax(abs(z[:,j]))
            print('free',c,'signed max z %.6f at t %.3f RMS %.6f'%
                  (z[i,j],TIMES[i],np.sqrt(np.mean(z[:,j]**2))))
    for size in [1,2,4]:
        if len(x)%size==0 and len(x)>=8*size:
            _,err = jack(x,L,size)
            print('SE',BATCH*size,'logP(.25) optH(.25) HH(.5) PN(0)',
                  *(f'{y:.8g}' for y in [err['logP'][1],err['optH'][1],
                                        err['raw'][4,4],err['raw'][0,3]]))
    print()
    return v,e


def analyze(out):
    with (out/'winding_chains.csv').open() as f:
        index = list(csv.DictReader(f))
    with np.load(out/'winding_batches.npz', allow_pickle=False) as h:
        tables = dict(h)
    check(list(tables) == [x['case'] for x in index], 'archive index')
    group = {}
    print('Delete-500 SE. means W P B adj. initial P H. log slopes over successive dt=1/8.')
    print('optP and optH from t=0 to t=.125, .25, .375, .5. No vacuum extrapolation.')
    for row in index:
        name = row['case']
        L,seed,r,n,h,_,N,_ = CASES[name]
        data = tables[name]
        check(int(row['seed']) == seed and int(row['rows']) == N == len(data)*BATCH, 'case')
        group.setdefault((L,n*h,r),[]).append(name)
        show(name,data,L,n*h,r,not r or name=='long')
    for (L,T,r),names in group.items():
        if len(names)!=2:
            continue
        print('combined inputs',*names)
        x,y = [tables[name] for name in names]
        show(f'combined{L}',np.vstack((x,y)),L,T,r,True)
        a,b = jack(x,L)
        c,d = jack(y,L)
        z = (a['raw']-c['raw'])/np.sqrt(b['raw']**2+d['raw']**2)
        i,j = np.unravel_index(np.argmax(abs(z)),z.shape)
        print('between chains, raw max signed z %.6f t %.3f %s'%(z[i,j],TIMES[i],COLS[j]))


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--raw',type=Path)
    parser.add_argument('--out',type=Path,default=HERE)
    parser.add_argument('names',nargs='*')
    args = parser.parse_args()
    if args.raw:
        compress(args.raw,args.out,args.names or list(CASES))
    analyze(args.out)
