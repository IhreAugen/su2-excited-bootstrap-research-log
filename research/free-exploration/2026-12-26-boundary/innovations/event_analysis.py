"""Continuous-time score/energy estimates from archived batches, no Strang grid."""
import argparse
import gzip
import hashlib
from pathlib import Path
import numpy as np
from event_run import job,JOBS
from shape import check

BATCH=500
HERE=Path(__file__).resolve().parent


def observed(a,d):
    n=len(a)
    tri=np.triu_indices(d)
    check(a.shape==(n,11+3*d+len(tri[0])),'event table width')
    check(np.all(np.isfinite(a)) and np.array_equal(a[:,0],np.arange(1,n+1)),'rows')
    scores=a[:,2:11].reshape(n,3,3)
    f=a[:,11:11+3*d].reshape(n,d,3)
    gram=a[:,11+3*d:]
    cross=np.einsum('nai,nbi->nab',scores,f)/3
    equal=np.einsum('nai,nbi->nab',f,f)/3
    score2=np.einsum('nai,nbi->nab',scores,scores)/3
    return np.column_stack([a[:,1],score2[:,*np.triu_indices(3)],cross.reshape(n,-1),
                            gram,equal[:,*tri],scores.reshape(n,-1),f.reshape(n,-1)])


def compress(src,out,keys):
    stat={}
    lines=['name,seed,rows,bytes,sha256,birth,death,refresh,rotation,columns']
    for key in keys:
        fn=src/(key+'.csv.gz')
        info,args=job(key)
        log=(src/(key+'.log')).read_text().splitlines()
        names=log[0].split()[1:]
        check(names[:2]==['f','D'],'first probes')
        check(f'seed {args[0]} ' in log[1] and log[-1].startswith(f'sweep {args[4]+args[5]} '),'end')
        with gzip.open(fn,'rt') as stream:
            raw=np.loadtxt(stream,delimiter=',')
        check(len(raw)==args[5] and len(raw)%(2*BATCH)==0,'length')
        t=observed(raw,len(names))
        stat[key]=t.reshape(len(t)//BATCH,BATCH,-1).mean(1)
        data=log[-1].split()
        lines.append(','.join(map(str,[key,args[0],args[5],fn.stat().st_size,
                           hashlib.sha256(fn.read_bytes()).hexdigest(),*data[6::2],' '.join(names)])))
    out.mkdir(parents=True,exist_ok=True)
    with (out/'event_batches.npz').open('xb') as h:
        np.savez_compressed(h,**stat)
    with (out/'event_chains.csv').open('x') as h:
        h.write('\n'.join(lines)+'\n')


def form(row,d):
    tri=np.triu_indices(d)
    m=len(tri[0])
    i=7+3*d
    def sym(t):
        g=np.zeros((d,d))
        g[tri]=t
        return g+np.triu(g,1).T
    b=row[7:i].reshape(3,d)
    g=sym(row[i:i+m])
    ff=sym(row[i+m:i+2*m])
    return b,g,ff


def solve(row,d,l):
    b,g,_=form(row,d)
    return np.linalg.solve(g[:l,:l],b[:,:l].T).T


def summary(row,d):
    b,g,ff=form(row,d)
    h=np.sqrt(np.diag(g))
    check(np.all(h>0),'zero energy')
    s=np.linalg.eigvalsh(g/np.outer(h,h))[0]
    check(s>1.e-10,'small eigenvalue')
    q=[np.sum(b[:,:l]*solve(row,d,l),axis=1) for l in (1,2,d)]
    return np.r_[row[0],g[0,0],ff[0,0],s,b[:,0],b[:,1],*q,q[2][0]-q[2][1],q[2][0]-q[2][2]]


def held_out(a,b,d):
    """Evaluate 2<score,F>-E(grad F)^2, using a disjoint training chain."""
    v=solve(a.mean(0),d,d)
    scores=np.array([form(x,d)[0] for x in b])
    energies=np.array([form(x,d)[1] for x in b])
    return 2*np.einsum('ai,nai->na',v,scores)-np.einsum('ai,nij,aj->na',v,energies,v)


def jack(a,d):
    n=len(a)
    y=a.sum(0)
    q=summary(y/n,d)
    e=np.std([summary((y-x)/(n-1),d) for x in a],axis=0,ddof=1)*(n-1)/np.sqrt(n)
    return q,e


def display(x,y):
    return ' '.join(f'{v:.6f}({u:.6f})' for v,u in zip(x,y))


def analyze(out):
    import csv
    with (out/'event_chains.csv').open() as h:
        cin={z['name']:z['columns'].split() for z in csv.DictReader(h)}
    print('Score supports 1, 2, full. Standard errors use delete-500 batch jackknife.')
    with np.load(out/'event_batches.npz',allow_pickle=False) as f:
        data=dict(f)
    pairs=[]
    for prefix in ('main','near','s4edge','s4mid'):
        x,y=prefix+'0',prefix+'1'
        if x not in data or y not in data:
            continue
        tag='combined' if prefix=='main' else prefix+'-combined'
        check(cin[x]==cin[y] and job(x)[0]==job(y)[0],'matching design')
        check(job(x)[1][1:6]==job(y)[1][1:6] and job(x)[1][0]!=job(y)[1][0],
              'parameters and distinct seeds')
        cin[tag]=cin[x]
        data[tag]=np.vstack((data[x],data[y]))
        pairs.extend([(x,y),(y,x)])
    for key,table in data.items():
        d=len(cin[key])
        print('\n'+key, *cin[key])
        val,err=jack(table,d)
        for a,b,tag in [(0,4,'events grad11 ff11 eigmin'),(4,7,'score-f'),(7,10,'score-D'),
                        (10,13,'K1'),(13,16,'K2'),(16,19,'Kfull'),(19,21,'paired Kfull differences')]:
            print(tag,display(val[a:b],err[a:b]))
        v,e=jack((table[::2]+table[1::2])/2,d)
        print('Kfull, 1000 batches',display(v[16:19],e[16:19]))
    for x,y in pairs:
        z=held_out(data[x],data[y],len(cin[x]))
        print('train',x,'test',y,'test-only SE',display(np.mean(z,axis=0),
                                           np.std(z,axis=0,ddof=1)/np.sqrt(len(z))))


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--raw',type=Path)
    ap.add_argument('--out',type=Path,default=HERE)
    ap.add_argument('names',nargs='*')
    opt=ap.parse_args()
    if opt.raw:
        compress(opt.raw,opt.out,opt.names or list(JOBS))
    analyze(opt.out)
