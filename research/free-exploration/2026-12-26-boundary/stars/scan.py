"""Small-block exploratory conditional angle and projection-frame scan.

The C++ trajectory sampler is shared with the layer calculation. Only
second moments, not observations from another sample, enter this scan.
"""
from pathlib import Path
import subprocess
import argparse
import numpy as np
from design import shape

HERE = Path(__file__).resolve().parent
GROUPS = ['free','ferro','anti','split','frustrated','stripes','hinge','defect']
BATCH = 1000


def collect(binary,kind,pattern,seed,grid,samples,warm=1):
    r = int(not(kind=='frame' and pattern=='free'))
    cmd = ['nice','-n','12',str(binary.resolve()),str(seed),str(r),str(grid),'0.5','2000',str(samples),str(warm),'1']
    p = subprocess.Popen(cmd,stdin=subprocess.PIPE,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
    p.stdin.write(shape(kind,pattern).encode())
    p.stdin.close()
    header = p.stdout.readline().decode().strip().split(',')
    if not header or header[0]!='sweep' or header[2]!='0_0_equal_w':
        raise ValueError('header')
    data = []
    for pos in range(0,samples,BATCH):
        z = np.loadtxt(p.stdout,delimiter=',',max_rows=BATCH)
        if not np.array_equal(z[:,0],pos+np.arange(1,BATCH+1)):
            raise ValueError('number of samples')
        k = z[:,2:].reshape(BATCH,12,4,4)
        # Separate the scalar and vector sectors of the time means.
        cols = [z[:,1].mean()]
        for i in (0,1):
            a = k[:,:,i,:]
            cols.extend(a[:,:,0].mean(0).ravel())
            cols.extend((a[:,:,0].T@a[:,:,0]/BATCH).ravel())
            cols.extend((np.einsum('ijk,ilk->jl',a[:,:,1:],a[:,:,1:])/(3*BATCH)).ravel())
        data.append(cols)
    p.stdout.close()
    text = p.stderr.read().decode()
    if p.wait():
        raise RuntimeError(text)
    return np.array(data), text.splitlines()[-1]


def stats(row,mode):
    out=[]
    for k in range(2):
        v=row[1:].reshape(2,-1)[k]
        m = v[:12]
        for j,R in enumerate(v[12:].reshape(2,12,12)):
            C = R if j else R-np.outer(m,m)
            D = np.diag(C)
            A = C/np.sqrt(np.outer(D,D))
            out.append(np.linalg.eigvalsh(A)[-1] if mode=='frame' else A[0,1])
    return np.array(out)


def error(arr,mode):
    n = len(arr)
    total=arr.sum(0)
    jack=np.array([stats((total-t)/(n-1),mode) for t in arr])
    v=stats(total/n,mode)
    e=(n-1)*jack.std(0,ddof=1)/np.sqrt(n)
    return ' '.join(f'{a:.6f}({b:.6f})' for a,b in zip(v,e))


if __name__=='__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('work',type=Path)
    ap.add_argument('--samples',type=int,default=24000)
    ap.add_argument('--grid',type=int,default=32)
    ap.add_argument('--replay',action='store_true')
    args = ap.parse_args()
    root = args.work.resolve()
    if not args.replay:
        root.mkdir(exist_ok=False,parents=True)
        subprocess.run(['clang++','-O3','-std=c++17',str(HERE.parent/'paths'/'path_mc.cpp'),
                        '-o',str(root/'mc')],check=True)
    print('equal-Re equal-Im kernel-Re kernel-Im')
    for i,name in enumerate(GROUPS):
        for j,mode in enumerate(['frame','angle']):
            path = root/(name+'_'+mode+'.npz')
            if args.replay:
                entry=np.load(path,allow_pickle=False)
                arr, log=entry['data'],str(entry['log'])
            else:
                seed = 613000+2*i+j
                arr,log = collect(root/'mc',mode,name,seed,args.grid,args.samples)
                np.savez_compressed(path,data=arr,log=log,seed=seed)
            print(name,mode,error(arr,mode),log,flush=True)
