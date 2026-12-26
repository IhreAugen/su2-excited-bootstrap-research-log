"""Additional independent chains, using observables derived from the boundary kernel."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from itertools import product
import argparse
import subprocess
from run_paths import HERE, run_one
from shape import box, check, shift


def corner_labels(geometry):
    bc, width = geometry.split('-')
    w = int(width)
    n, faces, tags, _ = box(w,bc)
    v = list(product(range(5),range(w),range(w)))
    active = sorted({(y, i) for x in v for i in range(3) for y in [x, shift(x,i,-1)]})
    check(len(active)==n, 'edges')
    ids = {e:i+1 for i,e in enumerate(active)}
    rows = []
    for plane in (1,2,3):
        for b,(y,z) in enumerate(product((0,w-1),repeat=2)):
            site = (plane,y,z)
            def directed(i):
                if not site[i]:
                    return -ids[shift(site,i,-1),i]
                return ids[site,i]
            u,t = directed(1),directed(2)
            coeff = [c for j,layer,tag in tags for c,word in [faces[j]]
                     if layer==plane-1 and tag==0 and set(map(abs,word))=={abs(u),abs(t)}]
            check(len(coeff)==1,'corner completion')
            rows.append([plane-1,b,u,t,coeff[0]])
    return ''.join(' '.join(map(str,row))+'\n' for row in rows)


# 0 = periodic, 1 = Haar start/free end, 2 = identity start/free end.
SPECS = {}
for group, shape, mode, r, grid, h, copies, n in [
    ('free0','flat-3',1,0,32,.5,1,20000),
    ('fixed0','flat-3',2,0,32,.5,1,20000),
    ('free','flat-3',1,1,32,.5,4,24000),
    ('fixed','flat-3',2,1,32,.5,4,24000),
    ('twist','flux-3',1,1,32,.5,4,24000),
    ('circle','flat-3',0,1,32,.5,2,20000),
    ('half','flat-3',1,.5,32,.5,2,20000),
    ('quarter','flat-3',1,.25,32,.5,2,20000),
    ('wide','flat-4',1,1,32,.5,2,20000),
    ('long','flat-3',1,1,64,.5,2,20000)]:
    for j in range(copies):
        SPECS[group+'_'+str(j)] = ((shape,310201+len(SPECS),r,grid,h,2000,n,j%2),mode)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('output',type=Path)
    ap.add_argument('jobs',nargs='*')
    ap.add_argument('--workers',type=int,choices=[1,2],default=2)
    ap.add_argument('--compiler',default='clang++')
    args = ap.parse_args()
    root = args.output.resolve()
    root.mkdir(exist_ok=True,parents=True)
    names = args.jobs or list(SPECS)
    check(len(set(names))==len(names) and all(name in SPECS for name in names),'job names')
    subprocess.run([args.compiler,'-std=c++17','-Wall','-Wextra','-O3',str(HERE/'path_mc.cpp'),
                    '-o',str(root/'path_mc')],check=True)
    def launch(name):
        spec,mode = SPECS[name]
        run_one(root,name,spec,corner_labels(spec[0]),(mode,))
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        list(pool.map(launch,names))


if __name__=='__main__':
    main()
